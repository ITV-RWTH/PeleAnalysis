// Parallel backends marked "No" for this tool in the parallel-support table
// (Docs/source/index.rst): it does not compile, crashes or gives wrong
// results with them, so such builds are refused at compile time.
#if defined(AMREX_USE_GPU)
#error \
  "enstrophy does not support GPU builds (see the parallel-support table in Docs/source/index.rst). Build with USE_CUDA, USE_HIP and USE_SYCL set to FALSE."
#endif

#include <algorithm>
#include <string>
#include <iostream>

#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_DataServices.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PhysBCFunct.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_Reduce.H>
#include <AMReX_VisMF.H>
#include <AMReX_MLMG.H>
#include <AMReX_MLPoisson.H>

using namespace amrex;

static void
print_usage(int, char* argv[])
{
  std::cerr
    << "This tool computes the local enstrophy 0.5*|curl(u)|^2 and its volume "
       "integral.\n\n"
    << "Usage:\n"
    << "  " << argv[0] << " infile=FILE [FILE ...] [OPTIONS]\n\n"

    << "Required arguments:\n"
    << "  infile=FILE [FILE ...]  AMReX plotfile(s)\n\n"

    << "Options:\n"
    << "  outfile=FILE            output plotfile, single infile only\n"
    << "                          [DEF: <infile>_enstrophy]\n"
    << "  finestLevel=INT         finest level to use [DEF: finest in file]\n"
    << "  half=1|0                1: 0.5*|omega|^2, 0: |omega|^2 [DEF: 1]\n"
    << "  useMagVort=1|0          use mag_vort if it is in the plotfile "
       "[DEF: 1]\n"
    << "  writeVort=1|0           also write the vorticity components; always\n"
    << "                          uses the velocity gradients [DEF: 0]\n"
    << "  favre=1|0               also compute density-weighted integrals "
       "[DEF: 0]\n"
    << "  is_per=INT INT INT      periodicity [DEF: 0 0 0]\n"
    << "  sym_dir=INT INT INT     symmetry planes [DEF: 0 0 0]\n"
    << "  n_files=INT             max number of plotfile data files\n"
    << "  verbose=1               verbose plotfile reading\n"
    << "  -h, --help              show this help message\n\n"

    << "Visit PeleAnalysis/Src/InputsSamples for examples or refer to "
    << "the documentation.\n";

  std::exit(1);
}

// Marks ghost faces for which no gradient is available on this level
static constexpr Real bogusGrad = 1.0e200;

// Cell-centered derivative in direction dir from the face-centered gradients g.
// Regular cells: average of both faces, i.e. the 2nd-order central difference.
// If a face is unusable (non-periodic domain boundary or covered neighbour):
// 3-point one-sided difference, as PeleLMeX does for mag_vort.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
cellDerivative(
  const IntVect& iv,
  int dir,
  Array4<Real const> const& g,
  Array4<Real const> const& vf,
  bool loIsBoundary,
  bool hiIsBoundary)
{
  const IntVect e = IntVect::TheDimensionVector(dir);
  const bool useLo = !loIsBoundary && vf(iv - e) > 0.0;
  const bool useHi = !hiIsBoundary && vf(iv + e) > 0.0;
  const Real gLo = g(iv);
  const Real gHi = g(iv + e);

  if (useLo && useHi) {
    return 0.5 * (gLo + gHi);
  }
  if (useHi) {
    const Real gNext = g(iv + 2 * e);
    const bool ok = vf(iv + 2 * e) > 0.0 && std::abs(gNext) < 0.5 * bogusGrad;
    return ok ? 1.5 * gHi - 0.5 * gNext : gHi;
  }
  if (useLo) {
    const Real gNext = g(iv - e);
    const bool ok = vf(iv - 2 * e) > 0.0 && std::abs(gNext) < 0.5 * bogusGrad;
    return ok ? 1.5 * gLo - 0.5 * gNext : gLo;
  }
  return 0.0;
}

// Compute omega = curl(u) on all levels, stored in vort (3 components)
void
computeVorticity(
  Vector<MultiFab>& vort,
  AmrData& amrData,
  const Vector<std::string>& velNames,
  const Vector<MultiFab>& volFrac,
  const Vector<Geometry>& geoms,
  const Vector<BoxArray>& grids,
  const Vector<DistributionMapping>& dmap,
  const Vector<int>& is_per,
  const Vector<int>& sym_dir)
{
  const int Nlev = static_cast<int>(vort.size());

  Vector<MultiFab> vel(Nlev);
  Vector<MultiFab> laps(Nlev);
  Vector<Array<MultiFab, AMREX_SPACEDIM>> grad(Nlev);
  for (int lev = 0; lev < Nlev; ++lev) {
    vort[lev].setVal(0.0);
    vel[lev].define(grids[lev], dmap[lev], 1, 1);
    laps[lev].define(grids[lev], dmap[lev], 1, 1);
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      // One ghost face for the one-sided stencils
      grad[lev][idim].define(
        amrex::convert(grids[lev], IntVect::TheDimensionVector(idim)),
        dmap[lev], 1, 1);
    }
  }

  LPInfo info;
  info.setAgglomeration(1);
  info.setConsolidation(1);
  info.setMetricTerm(false);
  info.setMaxCoarseningLevel(0);

  for (int n = 0; n < AMREX_SPACEDIM; ++n) {
    for (int lev = 0; lev < Nlev; ++lev) {
      Print() << "Reading " << velNames[n] << " for level: " << lev
              << std::endl;
      vel[lev].setVal(0.0);
      amrData.FillVar(vel[lev], lev, {velNames[n]}, {0});
      vel[lev].FillBoundary(geoms[lev].periodicity());
    }

    // Get face-centered gradients from MLMG
    MLPoisson poisson({geoms}, {grids}, {dmap}, info);
    poisson.setMaxOrder(4);
    std::array<LinOpBCType, AMREX_SPACEDIM> bc;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      if (is_per[idim] == 1) {
        bc[idim] = LinOpBCType::Periodic;
      } else if (sym_dir[idim] == 1 && idim == n) {
        // Only the wall-normal velocity is odd across a symmetry plane
        bc[idim] = LinOpBCType::reflect_odd;
      } else {
        bc[idim] = LinOpBCType::Neumann;
      }
    }
    poisson.setDomainBC(bc, bc);
    for (int lev = 0; lev < Nlev; ++lev) {
      poisson.setLevelBC(lev, &vel[lev]);
    }

    // Need to apply the operator to ensure CF consistency with composite solve
    MLMG mlmg(poisson);
    mlmg.apply(GetVecOfPtrs(laps), GetVecOfPtrs(vel));
    mlmg.getFluxes(
      GetVecOfArrOfPtrs(grad), GetVecOfPtrs(vel), MLMG::Location::FaceCenter);

    for (int lev = 0; lev < Nlev; ++lev) {
      const Box& domain = geoms[lev].Domain();

      for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
        if (dir == n) {
          continue; // does not contribute to the curl
        }
        MultiFab& g = grad[lev][dir];
        g.mult(-1.0, 0, 1, 0);
        g.setBndry(bogusGrad);
        g.FillBoundary(geoms[lev].periodicity());

        // omega_comp = eps_(comp,dir,n) * d(u_n)/d(x_dir)
        const int comp = 3 - n - dir;
        const Real sign = (n == (dir + 1) % 3) ? 1.0 : -1.0;
        const bool oneSided = is_per[dir] == 0 && sym_dir[dir] == 0;
        const int domLo = domain.smallEnd(dir);
        const int domHi = domain.bigEnd(dir);

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(vort[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
          const Box& bx = mfi.tilebox();
          auto const& w = vort[lev].array(mfi);
          auto const& g_a = g.const_array(mfi);
          auto const& vf = volFrac[lev].const_array(mfi);
          amrex::ParallelFor(
            bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
              const IntVect iv(AMREX_D_DECL(i, j, k));
              if (vf(i, j, k) > 0.0) {
                w(i, j, k, comp) +=
                  sign * cellDerivative(
                           iv, dir, g_a, vf, oneSided && iv[dir] == domLo,
                           oneSided && iv[dir] == domHi);
              }
            });
        }
      }
    }
  }
}

void
processPlotfile(
  const std::string& infile, const std::string& outfile, const ParmParse& pp)
{
  // ---------------------------------------------------------------------
  // Options
  // ---------------------------------------------------------------------
  int half = 1;
  pp.query("half", half);
  int useMagVort = 1;
  pp.query("useMagVort", useMagVort);
  int writeVort = 0;
  pp.query("writeVort", writeVort);
  int favre = 0;
  pp.query("favre", favre);

  Vector<int> is_per(AMREX_SPACEDIM, 0);
  pp.queryarr("is_per", is_per, 0, AMREX_SPACEDIM);
  Vector<int> sym_dir(AMREX_SPACEDIM, 0);
  pp.queryarr("sym_dir", sym_dir, 0, AMREX_SPACEDIM);

  // ---------------------------------------------------------------------
  // Open the plotfile
  // ---------------------------------------------------------------------
  Print() << "\nOpening " << infile << std::endl;
  Amrvis::FileType fileType(Amrvis::NEWPLT);
  DataServices dataServices(infile, fileType);
  if (!dataServices.AmrDataOk()) {
    DataServices::Dispatch(DataServices::ExitRequest, NULL);
  }
  AmrData& amrData = dataServices.AmrDataRef();

  int finestLevel = amrData.FinestLevel();
  pp.query("finestLevel", finestLevel);
  finestLevel = std::min(finestLevel, amrData.FinestLevel());
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
    finestLevel >= 0, "finestLevel must not be negative");
  const int Nlev = finestLevel + 1;

  const std::string magVortName = "mag_vort";
  const std::string volFracName = "volFrac";
  const std::string densityName = "density";
  const Vector<std::string> velNames = {
    "x_velocity", "y_velocity", "z_velocity"};

  const Vector<std::string>& plotVarNames = amrData.PlotVarNames();
  auto hasVar = [&plotVarNames](const std::string& name) {
    return std::find(plotVarNames.begin(), plotVarNames.end(), name) !=
           plotVarNames.end();
  };

  const bool hasVolFrac = hasVar(volFracName);
  // mag_vort has no direction, so the components need the gradient path
  const bool fromMagVort =
    useMagVort != 0 && writeVort == 0 && hasVar(magVortName);
  if (!fromMagVort) {
    for (const auto& name : velNames) {
      if (!hasVar(name)) {
        Abort("Variable " + name + " not found in file " + infile);
      }
    }
  }
  if (favre != 0 && !hasVar(densityName)) {
    Abort("favre=1 but " + densityName + " not found in file " + infile);
  }

  if (fromMagVort) {
    Print() << "Vorticity source: " << magVortName << "\n";
  } else {
    Print() << "Vorticity source: velocity gradients\n"
            << "Periodicity assumed for this case: ";
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      Print() << is_per[idim] << " ";
    }
    Print() << "\n";
  }
  if (hasVolFrac) {
    Print() << "Found " << volFracName << ": weighting cell volumes\n";
  }

  // ---------------------------------------------------------------------
  // Grids and volume fraction (1 everywhere without embedded boundaries)
  // ---------------------------------------------------------------------
  RealBox rb(&(amrData.ProbLo()[0]), &(amrData.ProbHi()[0]));
  const int coord = 0;
  Vector<Geometry> geoms(Nlev);
  Vector<BoxArray> grids(Nlev);
  Vector<DistributionMapping> dmap(Nlev);
  Vector<MultiFab> volFrac(Nlev);
  Vector<IntVect> refRatios(Nlev - 1);
  for (int lev = 0; lev < Nlev - 1; ++lev) {
    refRatios[lev] = IntVect(amrData.RefRatio()[lev]);
  }

  for (int lev = 0; lev < Nlev; ++lev) {
    grids[lev] = amrData.boxArray(lev);
    dmap[lev] = DistributionMapping(grids[lev]);
    geoms[lev] = Geometry(amrData.ProbDomain()[lev], &rb, coord, &(is_per[0]));

    const int nGrowVF = 2; // reach of the one-sided stencils
    volFrac[lev].define(grids[lev], dmap[lev], 1, nGrowVF);
    volFrac[lev].setVal(1.0);
    if (hasVolFrac) {
      amrData.FillVar(volFrac[lev], lev, {volFracName}, {0});
      if (lev > 0) {
        // Ghost cells at coarse-fine boundaries: piecewise constant
        MultiFab fine(grids[lev], dmap[lev], 1, 0);
        MultiFab::Copy(fine, volFrac[lev], 0, 0, 1, 0);
        PhysBCFunctNoOp noBC;
        Vector<BCRec> bcs(1);
        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
          const int type = is_per[idim] ? BCType::int_dir : BCType::foextrap;
          bcs[0].setLo(idim, type);
          bcs[0].setHi(idim, type);
        }
        FillPatchTwoLevels(
          volFrac[lev], 0.0, {&volFrac[lev - 1]}, {0.0}, {&fine}, {0.0}, 0, 0,
          1, geoms[lev - 1], geoms[lev], noBC, 0, noBC, 0, refRatios[lev - 1],
          &pc_interp, bcs, 0);
      } else {
        volFrac[lev].FillBoundary(geoms[lev].periodicity());
      }
    }
  }

  // ---------------------------------------------------------------------
  // Local enstrophy
  // ---------------------------------------------------------------------
  // |omega| (one component) or omega (three components)
  const int nCompVort = fromMagVort ? 1 : 3;
  Vector<MultiFab> vort(Nlev);
  for (int lev = 0; lev < Nlev; ++lev) {
    vort[lev].define(grids[lev], dmap[lev], nCompVort, 0);
    if (fromMagVort) {
      Print() << "Reading " << magVortName << " for level: " << lev
              << std::endl;
      amrData.FillVar(vort[lev], lev, {magVortName}, {0});
    }
  }
  if (!fromMagVort) {
    computeVorticity(
      vort, amrData, velNames, volFrac, geoms, grids, dmap, is_per, sym_dir);
  }

  const int nCompOut = 1 + (writeVort != 0 ? 3 : 0);
  const Real factor = (half != 0) ? 0.5 : 1.0;
  Vector<MultiFab> state(Nlev);
  for (int lev = 0; lev < Nlev; ++lev) {
    state[lev].define(grids[lev], dmap[lev], nCompOut, 0);
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(state[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      auto const& ens = state[lev].array(mfi);
      auto const& w = vort[lev].const_array(mfi);
      auto const& vf = volFrac[lev].const_array(mfi);
      amrex::ParallelFor(
        bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          Real wSq = 0.0;
          if (vf(i, j, k) > 0.0) {
            for (int n = 0; n < nCompVort; ++n) {
              wSq += w(i, j, k, n) * w(i, j, k, n);
            }
          }
          ens(i, j, k) = factor * wSq;
        });
    }
    if (writeVort != 0) {
      MultiFab::Copy(state[lev], vort[lev], 0, 1, 3, 0);
    }
  }

  // ---------------------------------------------------------------------
  // Volume integrals, each location counted once on its finest level
  // ---------------------------------------------------------------------
  Real vol = 0.0, ensInt = 0.0, rhoInt = 0.0, rhoEnsInt = 0.0;
  for (int lev = 0; lev < Nlev; ++lev) {
    Print() << "Integrating level " << lev << std::endl;
    iMultiFab mask(grids[lev], dmap[lev], 1, 0);
    if (lev < finestLevel) {
      mask = makeFineMask(
        grids[lev], dmap[lev], grids[lev + 1], refRatios[lev], 1, 0);
    } else {
      mask.setVal(1);
    }
    MultiFab rho(grids[lev], dmap[lev], 1, 0);
    rho.setVal(0.0);
    if (favre != 0) {
      amrData.FillVar(rho, lev, {densityName}, {0});
    }

    const auto dx = geoms[lev].CellSizeArray();
    const Real volLev = AMREX_D_TERM(dx[0], *dx[1], *dx[2]);

    ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum> reduce_op;
    ReduceData<Real, Real, Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(state[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      auto const& ens = state[lev].const_array(mfi);
      auto const& r = rho.const_array(mfi);
      auto const& vf = volFrac[lev].const_array(mfi);
      auto const& m = mask.const_array(mfi);
      reduce_op.eval(
        bx, reduce_data,
        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept -> ReduceTuple {
          if (m(i, j, k) == 0 || vf(i, j, k) <= 0.0) {
            return {0.0, 0.0, 0.0, 0.0};
          }
          const Real dV = volLev * vf(i, j, k);
          const Real e = ens(i, j, k);
          return {dV, e * dV, r(i, j, k) * dV, r(i, j, k) * e * dV};
        });
    }
    const ReduceTuple sums = reduce_data.value(reduce_op);
    vol += amrex::get<0>(sums);
    ensInt += amrex::get<1>(sums);
    rhoInt += amrex::get<2>(sums);
    rhoEnsInt += amrex::get<3>(sums);
  }
  ParallelDescriptor::ReduceRealSum({vol, ensInt, rhoInt, rhoEnsInt});

  const Real ensAvg = (vol > 0.0) ? ensInt / vol : 0.0;
  const Real ensFavre = (rhoInt > 0.0) ? rhoEnsInt / rhoInt : 0.0;

  // ---------------------------------------------------------------------
  // Write the results
  // ---------------------------------------------------------------------
  Print().SetPrecision(12) << "Volume                        = " << vol << "\n"
                           << "Integral of enstrophy         = " << ensInt
                           << "\n"
                           << "Volume average of enstrophy   = " << ensAvg
                           << "\n";
  if (favre != 0) {
    Print().SetPrecision(12)
      << "Integral of density           = " << rhoInt << "\n"
      << "Integral of density*enstrophy = " << rhoEnsInt << "\n"
      << "Favre average of enstrophy    = " << ensFavre << "\n";
  }

  if (ParallelDescriptor::IOProcessor()) {
    const std::string datfile = outfile + ".dat";
    FILE* file = fopen(datfile.c_str(), "w");
    if (file == nullptr) {
      Abort("Cannot open " + datfile + " for writing");
    }
    fprintf(file, "# time volume enstrophy_integral enstrophy_average");
    if (favre != 0) {
      fprintf(file, " rho_integral rho_enstrophy_integral enstrophy_favre");
    }
    fprintf(
      file, "\n%.15e %.15e %.15e %.15e", amrData.Time(), vol, ensInt, ensAvg);
    if (favre != 0) {
      fprintf(file, " %.15e %.15e %.15e", rhoInt, rhoEnsInt, ensFavre);
    }
    fprintf(file, "\n");
    fclose(file);
  }

  Vector<std::string> outNames = {"enstrophy"};
  if (writeVort != 0) {
    outNames.push_back("x_vorticity");
    outNames.push_back("y_vorticity");
    outNames.push_back("z_vorticity");
  }

  Print() << "Writing new data to " << outfile << std::endl;
  Vector<int> isteps(Nlev, 0);
  amrex::WriteMultiLevelPlotfile(
    outfile, Nlev, GetVecOfConstPtrs(state), outNames, geoms, amrData.Time(),
    isteps, refRatios);
}

int
main(int argc, char* argv[])
{
  amrex::Initialize(argc, argv);
  {
    static_assert(
      AMREX_SPACEDIM == 3, "This tool must be compiled with DIM = 3");

    if (argc < 2) {
      print_usage(argc, argv);
    } else if (
      (std::strcmp(argv[1], "-h") == 0) ||
      (std::strcmp(argv[1], "--help") == 0)) {
      print_usage(argc, argv);
    }

    ParmParse pp;

    if (pp.contains("verbose")) {
      AmrData::SetVerbose(true);
    }

    const int nPlotFiles = pp.countval("infile");
    if (nPlotFiles == 0) {
      Abort("No plotfile given, use infile=FILE [FILE ...]");
    }
    Vector<std::string> infiles(nPlotFiles);
    pp.getarr("infile", infiles, 0, nPlotFiles);
    if (nPlotFiles > 1 && pp.contains("outfile")) {
      Abort("outfile can only be used with a single infile");
    }

    // Cap the number of plotfile data files via the n_files option (AMReX)
    int n_files = amrex::VisMF::GetNOutFiles();
    pp.query("n_files", n_files);
    amrex::VisMF::SetNOutFiles(n_files);

    DataServices::SetBatchMode();

    for (std::string infile : infiles) {
      while (infile.size() > 1 && infile.back() == '/') {
        infile.pop_back();
      }
      std::string outfile = infile + "_enstrophy";
      pp.query("outfile", outfile);
      processPlotfile(infile, outfile, pp);
    }
  }
  amrex::Finalize();
  return 0;
}
