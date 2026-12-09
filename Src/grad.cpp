#include <string>
#include <array>
#include <iostream>

// General AMReX Utils
#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_VisMF.H>
#include <AMReX_MLMG.H>

// Non-EB Solver
#ifndef AMREX_USE_EB
#include <AMReX_MLPoisson.H>
#endif

// For EB
#ifdef AMREX_USE_EB
#include <AMReX_EBMultiFabUtil.H>
#include <AMReX_MLEBABecLap.H>
#include <PeleAnalysis_EB.H>
#endif

using namespace amrex;

static void
print_usage(int, char* argv[])
{
  std::cerr
    << "Usage:\n"
    << "  " << argv[0]
    << " infile=FILE gradVar=NAME is_per=\"I I (I)\" [OPTIONS]\n\n"

    << "Required arguments:\n"
    << "  infile=FILE        AMReX plotfile\n"
    << "  gradVar=NAME       Plotfile variable to take the gradient of\n"
    << "  is_per=I I (I)     Periodicity per direction (must match the "
    << "simulation)\n\n"

    << "Options:\n"
    << "  -h, --help         Show this help message\n"
    << "  sym_dir=I I (I)    1 = symmetry planes on both sides of that\n"
    << "                     direction (DEF: 0 0 (0))\n"
    << "  odd_dir=I I (I)    1 = gradVar flips sign at the symmetry plane\n"
    << "                     of that direction; overrides the choice made\n"
    << "                     from the name of gradVar (DEF: not set)\n\n"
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
  amrex::Initialize(argc, argv);
  {
    if (argc < 2) {
      print_usage(argc, argv);
    } else if (
      (std::strcmp(argv[1], "-h") == 0) ||
      (std::strcmp(argv[1], "--help") == 0)) {
      print_usage(argc, argv);
    }

    const Real pf_strt_time_io = ParallelDescriptor::second();
    //------------------------------------------------------------------------------------------
    // Set defaults input values
    //------------------------------------------------------------------------------------------
    std::string gradVar = "";
    std::string infile = "";
    int finestLevel = 1000;
    int nAuxVar = 0;
    int verbose = 1;
    int n_files = amrex::VisMF::GetNOutFiles();

    //------------------------------------------------------------------------------------------
    // ParmParse
    //------------------------------------------------------------------------------------------
    ParmParse pp;

    if (pp.contains("help")) {
      print_usage(argc, argv);
    }
    // General settings
    pp.query("verbose", verbose);

    pp.get("infile", infile);
    if (infile.empty()) {
      Abort("Plotfile not specified, Use infile=");
    }
    if (verbose > 0)
      Print() << "infile = " << infile << std::endl;

    pp.get("gradVar", gradVar);
    if (verbose > 0)
      Print() << "Chosen gradVar: " << gradVar << std::endl;

    pp.query("finestLevel", finestLevel);

    pp.query(
      "n_files", n_files); // Cap on the number of plotfile data files (VisMF)

    std::string outfile(getFileRoot(infile) + "_gt");
    pp.query("outfile", outfile); // Ability to change pltfile path and name

    PlotFileData pf(infile);

    // Plotfile global infos
    if (verbose > 0)
      Print() << "Initialising global infos!" << std::endl;
    finestLevel = std::min(finestLevel, pf.finestLevel());
    int Nlev = finestLevel + 1;
    if (verbose > 0)
      Print() << "finestLevel = " << finestLevel << "!" << std::endl;
    const Vector<std::string>& plotVarNames = pf.varNames();
    RealBox rb(&(pf.probLo()[0]), &(pf.probHi()[0]));

    // Gradient variable
    if (verbose > 0)
      Print() << "Checking for gradVar!" << std::endl;
    int idC = -1;
    for (int i = 0; i < plotVarNames.size(); ++i) {
      if (plotVarNames[i] == gradVar)
        idC = i;
    }
    if (idC < 0) {
      Abort("Cannot find " + gradVar + " in pltfile. Check gradVar=");
    }

    // Auxiliary variables
    if (verbose > 0)
      Print() << "Checking for auxiliary variables!" << std::endl;
    nAuxVar = pp.countval("Aux_Variables");
    Vector<std::string> AuxVar(nAuxVar);
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      pp.get("Aux_Variables", AuxVar[ivar], ivar);
    }

    //------------------------------------------------------------------------------------------
    // Variables index management
    //------------------------------------------------------------------------------------------
    if (verbose > 0)
      Print() << "Index Management!" << std::endl;
    const int idCst = 0;
    int nCompIn = idCst + 1;
    Vector<std::string> inVarNames(nCompIn);
    inVarNames[idCst] = plotVarNames[idC];
    Print() << "invarNames = " << inVarNames[0] << std::endl;

    if (nAuxVar > 0) {
      inVarNames.resize(nCompIn + nAuxVar);
      for (int ivar = 0; ivar < nAuxVar; ++ivar) {
        auto it =
          std::find(plotVarNames.begin(), plotVarNames.end(), AuxVar[ivar]);
        if (it == plotVarNames.end()) {
          amrex::Abort("Unknown auxiliary variable name: " + AuxVar[ivar]);
        }
        inVarNames[nCompIn] = AuxVar[ivar];
        nCompIn++;
      }
    }

    Vector<int> destFillComps(nCompIn);
    for (int i = 0; i < nCompIn; ++i) {
      destFillComps[i] = i;
    }

    const int idGr = nCompIn;
    const int nCompOut =
      idGr + AMREX_SPACEDIM + 1; // 1 component stores the ||gradT||

    // Check symmetry/periodicity in given coordinate direction
    Vector<int> sym_dir(AMREX_SPACEDIM, 0);
    pp.queryarr("sym_dir", sym_dir, 0, AMREX_SPACEDIM);

    // At a symmetry plane a scalar and the velocity components parallel to it
    // have a zero gradient (even, Neumann); the velocity or momentum component
    // normal to it is mirrored with a sign change (odd, zero at the plane,
    // reflect_odd). The component is recognised by name only; any variable not
    // in the list below is treated as even.
    int oddDir = -1;
    const std::array<std::array<std::string, 5>, 3> vecNames = {{
      {"x_velocity", "xvel", "x_vel", "xmom", "x_momentum"},
      {"y_velocity", "yvel", "y_vel", "ymom", "y_momentum"},
      {"z_velocity", "zvel", "z_vel", "zmom", "z_momentum"},
    }};
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      for (const auto& name : vecNames[idim]) {
        if (gradVar == name) {
          oddDir = idim;
        }
      }
    }

    // Periodicity has no safe default: it must match the simulation
    Vector<int> is_per(AMREX_SPACEDIM, 0);
    pp.getarr("is_per", is_per, 0, AMREX_SPACEDIM);
    if (verbose > 0) {
      Print() << "Periodicity assumed for this case: ";
      for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        Print() << is_per[idim] << " ";
      }
      Print() << "\n";
    }

    // odd_dir, when given, overrides the name-based choice per direction, for
    // variables the name list does not cover (e.g. a flux component j_x(...))
    // or to force a name-matched variable back to even
    Vector<int> isOdd(AMREX_SPACEDIM, 0);
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      isOdd[idim] = (idim == oddDir) ? 1 : 0;
    }
    const bool oddFromInput = pp.contains("odd_dir");
    if (oddFromInput) {
      pp.getarr("odd_dir", isOdd, 0, AMREX_SPACEDIM);
    }
    const std::string oddSource =
      oddFromInput ? " [set by odd_dir]" : " [chosen from its name]";

    // Always report how gradVar is treated at the symmetry planes
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      const char dirName = "xyz"[idim];
      if (sym_dir[idim] == 1 && is_per[idim] == 0) {
        if (isOdd[idim] == 1) {
          Print() << "Symmetry planes normal to " << dirName << ": " << gradVar
                  << " is treated as ODD (sign change at the plane, zero "
                     "there)"
                  << oddSource << "\n";
        } else {
          Print() << "Symmetry planes normal to " << dirName << ": " << gradVar
                  << " is treated as EVEN (zero gradient at the plane)"
                  << oddSource << "\n";
        }
      } else if (oddFromInput && isOdd[idim] == 1) {
        Print() << "WARNING: odd_dir = 1 for " << dirName
                << " is ignored: there is no symmetry plane in that direction "
                   "(sym_dir = 0 or periodic)\n";
      }
    }

    int coord = 0;

    //------------------------------------------------------------------------------------------
    // Initialising MultiFabs and loading the pltfile Data
    //------------------------------------------------------------------------------------------

    if (verbose > 0)
      Print() << "Start of gradient computation!" << std::endl;
    Vector<MultiFab> state(Nlev);
    Vector<Geometry> geoms(Nlev);
    Vector<BoxArray> grids(Nlev);
    Vector<DistributionMapping> dmap(Nlev);
    const int nGrow = 1;

    // Read data on all the levels
    if (verbose > 0)
      Print() << "Reading data on all levels!" << std::endl;
    for (int lev = 0; lev < Nlev; ++lev) {
      const BoxArray ba = pf.boxArray(lev);
      grids[lev] = ba;
      dmap[lev] = pf.DistributionMap(lev);
      geoms[lev] = Geometry(pf.probDomain(lev), &rb, coord, &(is_per[0]));
      state[lev].define(grids[lev], dmap[lev], nCompOut, nGrow);
      state[lev].setVal(0.0);
      for (int n = 0; n < inVarNames.size(); ++n) {
        const MultiFab& src = pf.get(lev, inVarNames[n]);
        MultiFab::Copy(state[lev], src, 0, n, 1, 0);
      }
      state[lev].FillBoundary(idCst, 1, geoms[lev].periodicity());
      Print() << "...done reading the plotfile data at level " << lev << "..."
              << std::endl;
    }

//------------------------------------------------------------------------------------------
// Build the EB
//------------------------------------------------------------------------------------------
#ifdef AMREX_USE_EB

    Vector<std::unique_ptr<EBFArrayBoxFactory>> eb_factory =
      pele_analysis::buildEBFactories(geoms, grids, dmap, verbose);

#endif

    //------------------------------------------------------------------------------------------
    // EB Solver Section
    //------------------------------------------------------------------------------------------

#ifdef AMREX_USE_EB
    if (verbose > 0)
      Print() << "Setting up solver!" << std::endl;
    LPInfo info_apply;
    info_apply.setMaxCoarseningLevel(0);
    MLEBABecLap poisson_eb(
      geoms, grids, dmap, info_apply, amrex::GetVecOfConstPtrs(eb_factory));
    poisson_eb.setVerbose(verbose);
    poisson_eb.setMaxOrder(4);

    // Poisson like solver able to handle EB'S
    poisson_eb.setScalars(0.0, 1.0);
    for (int lev = 0; lev <= finestLevel; ++lev) {
      poisson_eb.setBCoeffs(lev, -1.0);
    }

    if (verbose > 0)
      Print() << "Setting Boundary Conditions" << std::endl;
    std::array<LinOpBCType, AMREX_SPACEDIM> lo_bc;
    std::array<LinOpBCType, AMREX_SPACEDIM> hi_bc;
    for (int idim = 0; idim < AMREX_SPACEDIM; idim++) {
      if (is_per[idim] == 1) {
        lo_bc[idim] = hi_bc[idim] = LinOpBCType::Periodic;
      } else {
        if (sym_dir[idim] == 1 && isOdd[idim] == 1) {
          lo_bc[idim] = hi_bc[idim] = LinOpBCType::reflect_odd;
        } else {
          lo_bc[idim] = hi_bc[idim] = LinOpBCType::Neumann;
        }
      }
    }
    poisson_eb.setDomainBC(lo_bc, hi_bc);

    // Need to apply the operator to ensure CF consistency with composite solve
    int nGrowGrad = 0; // No need for ghost face on gradient
    Vector<Array<MultiFab, AMREX_SPACEDIM>> grad(Nlev);
    Vector<std::unique_ptr<MultiFab>> phi;
    Vector<MultiFab> laps;
    for (int lev = 0; lev < Nlev; ++lev) {
      for (int idim = 0; idim < AMREX_SPACEDIM; idim++) {
        const auto& ba = grids[lev];
        grad[lev][idim].define(
          amrex::convert(ba, IntVect::TheDimensionVector(idim)), dmap[lev], 1,
          nGrowGrad, MFInfo(), *eb_factory[lev]);
      }
      phi.push_back(
        std::make_unique<MultiFab>(state[lev], amrex::make_alias, idCst, 1));
      poisson_eb.setLevelBC(lev, phi[lev].get());
      laps.emplace_back(grids[lev], dmap[lev], 1, 1);
    }

    if (verbose > 0)
      Print() << "Getting Fluxes!" << std::endl;
    MLMG mlmg_eb(poisson_eb);
    mlmg_eb.apply(GetVecOfPtrs(laps), GetVecOfPtrs(phi));
    mlmg_eb.getFluxes(
      GetVecOfArrOfPtrs(grad), GetVecOfPtrs(phi), MLMG::Location::FaceCentroid);
#else

    //------------------------------------------------------------------------------------------
    // Alternative solver if USE_EB = FALSE
    //------------------------------------------------------------------------------------------

    // Get face-centered gradients from MLMG
    if (verbose > 0)
      Print() << "Setting up solver!" << std::endl;
    LPInfo info;
    info.setAgglomeration(true);
    info.setConsolidation(true);
    info.setMetricTerm(false);
    info.setMaxCoarseningLevel(0);
    MLPoisson poisson({geoms}, {grids}, {dmap}, info);
    poisson.setMaxOrder(4);

    if (verbose > 0)
      Print() << "Setting Boundary Conditions" << std::endl;
    std::array<LinOpBCType, AMREX_SPACEDIM> lo_bc;
    std::array<LinOpBCType, AMREX_SPACEDIM> hi_bc;
    for (int idim = 0; idim < AMREX_SPACEDIM; idim++) {
      if (is_per[idim] == 1) {
        lo_bc[idim] = hi_bc[idim] = LinOpBCType::Periodic;
      } else {
        if (sym_dir[idim] == 1 && isOdd[idim] == 1) {
          lo_bc[idim] = hi_bc[idim] = LinOpBCType::reflect_odd;
        } else {
          lo_bc[idim] = hi_bc[idim] = LinOpBCType::Neumann;
        }
      }
    }
    poisson.setDomainBC(lo_bc, hi_bc);

    // Need to apply the operator to ensure CF consistency with composite solve
    int nGrowGrad = 0; // No need for ghost face on gradient
    Vector<Array<MultiFab, AMREX_SPACEDIM>> grad(Nlev);
    Vector<std::unique_ptr<MultiFab>> phi;
    Vector<MultiFab> laps;
    for (int lev = 0; lev < Nlev; ++lev) {
      for (int idim = 0; idim < AMREX_SPACEDIM; idim++) {
        const auto& ba = grids[lev];
        grad[lev][idim].define(
          amrex::convert(ba, IntVect::TheDimensionVector(idim)), dmap[lev], 1,
          nGrowGrad);
      }
      phi.push_back(
        std::make_unique<MultiFab>(state[lev], amrex::make_alias, idCst, 1));
      poisson.setLevelBC(lev, phi[lev].get());
      laps.emplace_back(grids[lev], dmap[lev], 1, 1);
    }

    if (verbose > 0)
      Print() << "Getting Fluxes!" << std::endl;
    MLMG mlmg(poisson);
    mlmg.apply(GetVecOfPtrs(laps), GetVecOfPtrs(phi));
    mlmg.getFluxes(
      GetVecOfArrOfPtrs(grad), GetVecOfPtrs(phi), MLMG::Location::FaceCenter);

#endif

    for (int lev = 0; lev < Nlev; ++lev) {
      // Convert to cell avg gradient
      MultiFab gradAlias(state[lev], amrex::make_alias, idGr, AMREX_SPACEDIM);
#ifdef AMREX_USE_EB
      EB_average_face_to_cellcenter(gradAlias, 0, GetArrOfConstPtrs(grad[lev]));
      // *(-1) Not needed when using MLEBABecLap
#else
      average_face_to_cellcenter(gradAlias, 0, GetArrOfConstPtrs(grad[lev]));
      gradAlias.mult(-1.0);
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
      for (MFIter mfi(state[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& grad_a = gradAlias.const_array(mfi);
        auto const& gradMag = state[lev].array(mfi, idGr + AMREX_SPACEDIM);
        amrex::ParallelFor(
          bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            gradMag(i, j, k) = std::sqrt(AMREX_D_TERM(
              grad_a(i, j, k, 0) * grad_a(i, j, k, 0),
              +grad_a(i, j, k, 1) * grad_a(i, j, k, 1),
              +grad_a(i, j, k, 2) * grad_a(i, j, k, 2)));
          });
      }
    }

    //------------------------------------------------------------------------------------------
    // Write the results
    //------------------------------------------------------------------------------------------
    Vector<std::string> nnames(nCompOut);
    for (int i = 0; i < nCompIn; ++i) {
      nnames[i] = inVarNames[i];
    }
    nnames[idGr + 0] = gradVar + "_gx";
    nnames[idGr + 1] = gradVar + "_gy";
#if AMREX_SPACEDIM == 3
    nnames[idGr + 2] = gradVar + "_gz";
#endif
    nnames[idGr + AMREX_SPACEDIM] = "||grad" + gradVar + "||";
    if (verbose > 0)
      Print() << "Writing results to " << outfile << std::endl;
    Vector<int> isteps(Nlev, 0);
    Vector<IntVect> refRatios(Nlev - 1, IntVect(2));
    for (int lev = 0; lev < Nlev - 1; ++lev) {
      refRatios[lev] = IntVect(pf.refRatio(lev));
    }
    VisMF::SetNOutFiles(n_files);
    Real time = pf.time();
    amrex::WriteMultiLevelPlotfile(
      outfile, Nlev, GetVecOfConstPtrs(state), nnames, geoms, time, isteps,
      refRatios);
    const Real pf_end_time_io = ParallelDescriptor::second();
    Real pf_io_time = pf_end_time_io - pf_strt_time_io;
    Print() << "Duration: " << pf_io_time << " s" << std::endl;
  }

  amrex::Finalize();
  return 0;
}
