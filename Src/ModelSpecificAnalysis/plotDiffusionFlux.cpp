#include <string>
#include <iostream>
#include <memory>

#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_DataServices.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_VisMF.H>
#include <AMReX_MLMG.H>
#include <AMReX_MLPoisson.H>

#include <mechanism.H>
#include <PelePhysics.H>

using namespace amrex;
namespace m2c = pele::physics::utilities::mks2cgs;
namespace c2m = pele::physics::utilities::cgs2mks;

pele::physics::PeleParams<pele::physics::transport::TransParm<
  pele::physics::PhysicsType::eos_type,
  pele::physics::PhysicsType::transport_type>>
  trans_parms;

static void
print_usage(int, char* argv[])
{
  std::cerr << "Usage:\n"
            << "  " << argv[0] << " infile=FILE [OPTIONS]\n\n"

            << "Required arguments:\n"
            << "  infile=FILE        AMReX plotfile\n\n"

            << "Options:\n"
            << "  -h, --help         Show this help message\n\n"
            << "Visit PeleAnalysis/Src/InputSamples for examples or refer to "
            << "the documentation.\n";

  std::exit(1);
}

std::string
getFileRoot(const std::string& infile)
{
  std::vector<std::string> tokens = Tokenize(infile, std::string("/"));
  return tokens[tokens.size() - 1];
}

int
main(int argc, char* argv[])
{
  Initialize(argc, argv);
  {
    if (argc < 2) {
      print_usage(argc, argv);
    } else if (
      (std::strcmp(argv[1], "-h") == 0) ||
      (std::strcmp(argv[1], "--help") == 0)) {
      print_usage(argc, argv);
    }

    ParmParse pp;

    if (pp.contains("verbose"))
      AmrData::SetVerbose(true);

    std::string plotFileName;
    pp.get("infile", plotFileName);
    DataServices::SetBatchMode();
    Amrvis::FileType fileType(Amrvis::NEWPLT);

    DataServices dataServices(plotFileName, fileType);
    if (!dataServices.AmrDataOk()) {
      DataServices::Dispatch(DataServices::ExitRequest, NULL);
      // ^^^ this calls ParallelDescriptor::EndParallel() and exit()
    }
    AmrData& amrData = dataServices.AmrDataRef();

    trans_parms.initialize();
    const bool use_soret = trans_parms.host_parm().use_soret;

    int finestLevel = amrData.FinestLevel();
    pp.query("finestLevel", finestLevel);
    int Nlev = finestLevel + 1;

    // Auxiliary variables: names copied unchanged from input to output plotfile
    int nAuxVar = pp.countval("Aux_Variables");
    Vector<std::string> auxVar(nAuxVar);
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      pp.get("Aux_Variables", auxVar[ivar], ivar);
    }

    // Domain boundaries for the gradients (as in grad.cpp): periodic,
    // symmetric (reflect_odd) or else zero-gradient (Neumann)
    Vector<int> is_per(AMREX_SPACEDIM, 0);
    pp.queryarr("is_per", is_per, 0, AMREX_SPACEDIM);
    Vector<int> sym_dir(AMREX_SPACEDIM, 0);
    pp.queryarr("sym_dir", sym_dir, 0, AMREX_SPACEDIM);

    int idYin = -1;
    int idTin = -1;
    int idRin = -1;
    Vector<std::string> spec_names;
    pele::physics::eos::speciesNames<pele::physics::PhysicsType::eos_type>(
      spec_names);
    const Vector<std::string>& plotVarNames = amrData.PlotVarNames();
    const std::string spName = "Y(" + spec_names[0] + ")";
    const std::string TName = "temp";
    const std::string RName = "density";
    for (int i = 0; i < plotVarNames.size(); ++i) {
      if (plotVarNames[i] == spName)
        idYin = i;
      if (plotVarNames[i] == TName)
        idTin = i;
      if (plotVarNames[i] == RName)
        idRin = i;
    }
    if (idYin < 0 || idTin < 0 || idRin < 0)
      Print() << "Cannot find required data in pltfile" << std::endl;

    // Input: Y, T, rho, aux vars
    const int idYlocal = 0;
    const int idTlocal = NUM_SPECIES;
    const int idRlocal = NUM_SPECIES + 1;
    const int idAuxLocal = NUM_SPECIES + 2;
    const int nCompIn = NUM_SPECIES + 2 + nAuxVar;

    // Work: rhoD, chi, then the fields to differentiate (X_0..X_N-1, T)
    const int idDwork = 0;
    const int idChiwork = NUM_SPECIES;
    const int idPhiwork = 2 * NUM_SPECIES;
    const int nPhi = NUM_SPECIES + 1;
    const int idTphi = NUM_SPECIES; // T is the last field to differentiate
    const int nCompWork = idPhiwork + nPhi;

    // Output: flux components of species n at n*AMREX_SPACEDIM + dir, aux vars
    const int idAuxOut = NUM_SPECIES * AMREX_SPACEDIM;
    const int nCompOut = idAuxOut + nAuxVar;

    Vector<std::string> outNames(nCompOut);
    Vector<std::string> inNames(nCompIn);
    Vector<int> destFillComps(nCompIn);
    const std::string dirNames[3] = {"x", "y", "z"};
    for (int i = 0; i < NUM_SPECIES; ++i) {
      destFillComps[i] = idYlocal + i;
      inNames[i] = "Y(" + spec_names[i] + ")";
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        outNames[i * AMREX_SPACEDIM + d] =
          "j_" + dirNames[d] + "(" + spec_names[i] + ")";
      }
    }
    destFillComps[idTlocal] = idTlocal;
    destFillComps[idRlocal] = idRlocal;
    inNames[idTlocal] = TName;
    inNames[idRlocal] = RName;

    // Auxiliary variables are read into the input MultiFab and appended,
    // unchanged, to the output plotfile after the computed fields
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      if (amrData.StateNumber(auxVar[ivar]) < 0) {
        amrex::Abort("Unknown auxiliary variable name: " + auxVar[ivar]);
      }
      destFillComps[idAuxLocal + ivar] = idAuxLocal + ivar;
      inNames[idAuxLocal + ivar] = auxVar[ivar];
      outNames[idAuxOut + ivar] = auxVar[ivar];
    }

    RealBox rb(&(amrData.ProbLo()[0]), &(amrData.ProbHi()[0]));
    const int coord = 0;
    Vector<Geometry> geoms(Nlev);
    Vector<BoxArray> grids(Nlev);
    Vector<DistributionMapping> dmap(Nlev);
    Vector<MultiFab> indata(Nlev);
    Vector<MultiFab> work(Nlev);
    Vector<MultiFab> gradPhi(Nlev); // cell-centered grad, comp c*DIM + dir
    Vector<std::unique_ptr<MultiFab>> outdata(Nlev);
    const int nGrow = 1;

    for (int lev = 0; lev < Nlev; ++lev) {
      grids[lev] = amrData.boxArray(lev);
      dmap[lev] = DistributionMapping(grids[lev]);
      geoms[lev] =
        Geometry(amrData.ProbDomain()[lev], &rb, coord, &(is_per[0]));
      indata[lev].define(grids[lev], dmap[lev], nCompIn, nGrow);
      work[lev].define(grids[lev], dmap[lev], nCompWork, nGrow);
      work[lev].setVal(0.0);
      gradPhi[lev].define(grids[lev], dmap[lev], nPhi * AMREX_SPACEDIM, 0);
      outdata[lev].reset(new MultiFab(grids[lev], dmap[lev], nCompOut, 0));

      Print() << "Reading data for level " << lev << std::endl;
      amrData.FillVar(indata[lev], lev, inNames, destFillComps);
      Print() << "Data has been read for level " << lev << std::endl;

      // Plotfile data are in MKS, PelePhysics transport works in CGS:
      // convert density to g/cm^3 (see plotTransportCoeff)
      indata[lev].mult(m2c::Rho(1.0), idRlocal, 1, nGrow);

      auto const* ltransparm = trans_parms.device_parm();

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
      for (MFIter mfi(indata[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& Y_a = indata[lev].array(mfi, idYlocal);
        Array4<Real> const& T_a = indata[lev].array(mfi, idTlocal);
        Array4<Real> const& rho_a = indata[lev].array(mfi, idRlocal);
        Array4<Real> const& D_a = work[lev].array(mfi, idDwork);
        Array4<Real> const& chi_a = work[lev].array(mfi, idChiwork);
        Array4<Real> const& phi_a = work[lev].array(mfi, idPhiwork);

        // Only rhoD and chi are used; mu, xi, lambda go to scratch
        FArrayBox scratch(bx, 3, The_Async_Arena());
        Array4<Real> const& mu_a = scratch.array(0);
        Array4<Real> const& xi_a = scratch.array(1);
        Array4<Real> const& lam_a = scratch.array(2);

        // Simple transport: rhoD_i = rho * D_i^mix * W_i / Wbar (CGS), i.e.
        // the Hirschfelder-Curtiss flux is -rhoD_i grad(X_i)
        amrex::launch(bx, [=] AMREX_GPU_DEVICE(amrex::Box const& tbx) {
          auto trans = pele::physics::PhysicsType::transport();
          trans.get_transport_coeffs(
            tbx, Y_a, T_a, rho_a, D_a, chi_a, mu_a, xi_a, lam_a, ltransparm);
        });

        amrex::ParallelFor(
          bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            auto eos = pele::physics::PhysicsType::eos();
            Real Yl[NUM_SPECIES];
            Real Xl[NUM_SPECIES];
            for (int n = 0; n < NUM_SPECIES; ++n) {
              Yl[n] = Y_a(i, j, k, n);
              // g/(cm s) -> kg/(m s)
              D_a(i, j, k, n) = c2m::Mu(D_a(i, j, k, n));
            }
            eos.Y2X(Yl, Xl);
            for (int n = 0; n < NUM_SPECIES; ++n) {
              phi_a(i, j, k, n) = Xl[n];
            }
            phi_a(i, j, k, idTphi) = T_a(i, j, k);
          });
      }
      work[lev].FillBoundary(idPhiwork, nPhi, geoms[lev].periodicity());
    }

    // Composite cell-centered gradients of X_n and T via MLMG, one field at a
    // time, exactly as in grad.cpp (coarse-fine consistent)
    std::array<LinOpBCType, AMREX_SPACEDIM> lo_bc;
    std::array<LinOpBCType, AMREX_SPACEDIM> hi_bc;
    for (int idim = 0; idim < AMREX_SPACEDIM; idim++) {
      if (is_per[idim] == 1) {
        lo_bc[idim] = hi_bc[idim] = LinOpBCType::Periodic;
      } else if (sym_dir[idim] == 1) {
        lo_bc[idim] = hi_bc[idim] = LinOpBCType::reflect_odd;
      } else {
        lo_bc[idim] = hi_bc[idim] = LinOpBCType::Neumann;
      }
    }
    LPInfo info;
    info.setAgglomeration(1);
    info.setConsolidation(1);
    info.setMetricTerm(false);
    info.setMaxCoarseningLevel(0);

    // T is only needed for the Soret term
    const int nPhiGrad = use_soret ? nPhi : NUM_SPECIES;
    for (int c = 0; c < nPhiGrad; ++c) {
      Print() << "Computing gradient " << c + 1 << "/" << nPhiGrad
              << std::endl;
      MLPoisson poisson({geoms}, {grids}, {dmap}, info);
      poisson.setMaxOrder(4);
      poisson.setDomainBC(lo_bc, hi_bc);

      Vector<Array<MultiFab, AMREX_SPACEDIM>> faceGrad(Nlev);
      Vector<std::unique_ptr<MultiFab>> phi;
      Vector<MultiFab> laps;
      for (int lev = 0; lev < Nlev; ++lev) {
        for (int idim = 0; idim < AMREX_SPACEDIM; idim++) {
          faceGrad[lev][idim].define(
            amrex::convert(grids[lev], IntVect::TheDimensionVector(idim)),
            dmap[lev], 1, 0);
        }
        phi.push_back(std::make_unique<MultiFab>(
          work[lev], amrex::make_alias, idPhiwork + c, 1));
        poisson.setLevelBC(lev, phi[lev].get());
        laps.emplace_back(grids[lev], dmap[lev], 1, 1);
      }

      MLMG mlmg(poisson);
      mlmg.apply(GetVecOfPtrs(laps), GetVecOfPtrs(phi));
      mlmg.getFluxes(
        GetVecOfArrOfPtrs(faceGrad), GetVecOfPtrs(phi),
        MLMG::Location::FaceCenter);

      for (int lev = 0; lev < Nlev; ++lev) {
        MultiFab gradAlias(
          gradPhi[lev], amrex::make_alias, c * AMREX_SPACEDIM, AMREX_SPACEDIM);
        average_face_to_cellcenter(
          gradAlias, 0, GetArrOfConstPtrs(faceGrad[lev]));
        gradAlias.mult(-1.0); // MLPoisson flux is -grad(phi)
      }
    }

    // j_i = -rhoD_i grad(X_i) [- rhoD_i chi_i grad(T)/T], then the
    // mass-conserving correction j_i -= Y_i sum_k j_k (as PeleLMeX does)
    for (int lev = 0; lev < Nlev; ++lev) {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
      for (MFIter mfi(*outdata[lev], TilingIfNotGPU()); mfi.isValid();
           ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& Y_a = indata[lev].const_array(mfi, idYlocal);
        auto const& T_a = indata[lev].const_array(mfi, idTlocal);
        auto const& D_a = work[lev].const_array(mfi, idDwork);
        auto const& chi_a = work[lev].const_array(mfi, idChiwork);
        auto const& g_a = gradPhi[lev].const_array(mfi);
        auto const& j_a = outdata[lev]->array(mfi);
        amrex::ParallelFor(
          bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            for (int d = 0; d < AMREX_SPACEDIM; ++d) {
              Real sumJ = 0.0;
              for (int n = 0; n < NUM_SPECIES; ++n) {
                Real jn =
                  -D_a(i, j, k, n) * g_a(i, j, k, n * AMREX_SPACEDIM + d);
                if (use_soret) {
                  jn -= D_a(i, j, k, n) * chi_a(i, j, k, n) *
                        g_a(i, j, k, idTphi * AMREX_SPACEDIM + d) /
                        T_a(i, j, k);
                }
                j_a(i, j, k, n * AMREX_SPACEDIM + d) = jn;
                sumJ += jn;
              }
              for (int n = 0; n < NUM_SPECIES; ++n) {
                j_a(i, j, k, n * AMREX_SPACEDIM + d) -= Y_a(i, j, k, n) * sumJ;
              }
            }
          });
      }

      // Copy auxiliary variables unchanged from the input to the output
      for (int ivar = 0; ivar < nAuxVar; ++ivar) {
        MultiFab::Copy(
          *outdata[lev], indata[lev], idAuxLocal + ivar, idAuxOut + ivar, 1, 0);
      }

      Print() << "Derive finished for level " << lev << std::endl;
    }

    std::string outfile(getFileRoot(plotFileName) + "_J");

    // Cap the number of plotfile data files via the n_files option (AMReX)
    int n_files = amrex::VisMF::GetNOutFiles();
    pp.query("n_files", n_files);
    amrex::VisMF::SetNOutFiles(n_files);

    Print() << "Writing new data to " << outfile << std::endl;
    Vector<int> isteps(Nlev, 0);
    Vector<IntVect> refRatios(Nlev - 1, {AMREX_D_DECL(2, 2, 2)});
    amrex::WriteMultiLevelPlotfile(
      outfile, Nlev, GetVecOfConstPtrs(outdata), outNames, geoms, 0.0, isteps,
      refRatios);
  }
  Finalize();
  return 0;
}
