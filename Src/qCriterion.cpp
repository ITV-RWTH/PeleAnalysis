// Parallel backends marked "No" for this tool in the parallel-support table
// (Docs/source/index.rst): it does not compile, crashes or gives wrong
// results with them, so such builds are refused at compile time.
#if defined(AMREX_USE_OMP)
#error \
  "qCriterion does not support OpenMP builds (see the parallel-support table in Docs/source/index.rst). Build with USE_OMP=FALSE."
#endif
#if defined(AMREX_USE_GPU)
#error \
  "qCriterion does not support GPU builds (see the parallel-support table in Docs/source/index.rst). Build with USE_CUDA, USE_HIP and USE_SYCL set to FALSE."
#endif

#include <iostream>

#include <AMReX_BCRec.H>
#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_DataServices.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_VisMF.H>

#include <analysis_util.H>

using namespace amrex;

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

    // ---------------------------------------------------------------------
    // Set defaults input values
    // ---------------------------------------------------------------------
    std::string infile = "";
    int finestLevel = 1000;
    int nAuxVar = 0;

    // ---------------------------------------------------------------------
    // ParmParse
    // ---------------------------------------------------------------------
    ParmParse pp;

    pp.get("infile", infile);
    pp.query("finestLevel", finestLevel);

    // Initialize DataService
    DataServices::SetBatchMode();
    Amrvis::FileType fileType(Amrvis::NEWPLT);
    DataServices dataServices(infile, fileType);
    if (!dataServices.AmrDataOk()) {
      DataServices::Dispatch(DataServices::ExitRequest, NULL);
    }
    AmrData& amrData = dataServices.AmrDataRef();

    // Plotfile global infos
    finestLevel = std::min(finestLevel, amrData.FinestLevel());
    int Nlev = finestLevel + 1;
    const Vector<std::string>& plotVarNames = amrData.PlotVarNames();
    RealBox rb(&(amrData.ProbLo()[0]), &(amrData.ProbHi()[0]));

    int ID_VEL_X = -1, ID_VEL_Y = -1, ID_VEL_Z = -1;
    std::string gradVar_vel_x = "x_velocity";
    std::string gradVar_vel_y = "y_velocity";
    std::string gradVar_vel_z = "z_velocity";
    for (int i = 0; i < plotVarNames.size(); ++i) {
      if (plotVarNames[i] == gradVar_vel_x)
        ID_VEL_X = i;
      else if (plotVarNames[i] == gradVar_vel_y)
        ID_VEL_Y = i;
      else if (plotVarNames[i] == gradVar_vel_z)
        ID_VEL_Z = i;
    }
    if (ID_VEL_X == -1 || ID_VEL_Y == -1 || ID_VEL_Z == -1) {
      std::cerr
        << "At least one velocity component was not found in the plt-file!\n";
    }

    // Auxiliary variables
    nAuxVar = pp.countval("Aux_Variables");
    Vector<std::string> AuxVar(nAuxVar);
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      pp.get("Aux_Variables", AuxVar[ivar], ivar);
    }

    // ---------------------------------------------------------------------
    // Variables index management
    // ---------------------------------------------------------------------
    int nCompIn = AMREX_SPACEDIM /*velocities*/;
    Vector<std::string> inVarNames(nCompIn);
    inVarNames[0] = plotVarNames[ID_VEL_X];
    inVarNames[1] = plotVarNames[ID_VEL_Y];
    inVarNames[2] = plotVarNames[ID_VEL_Z];

    if (nAuxVar > 0) {
      for (int ivar = 0; ivar < nAuxVar; ++ivar) {
        if (amrData.StateNumber(AuxVar[ivar]) < 0) {
          amrex::Abort("Unknown auxiliary variable name: " + AuxVar[ivar]);
        }
        inVarNames.push_back(AuxVar[ivar]);
      }
      nCompIn += nAuxVar;
    }

    Vector<int> destFillComps(nCompIn);
    for (int i = 0; i < nCompIn; ++i) {
      destFillComps[i] = i;
    }

    const int idGr_vel_x = nCompIn + 0 * AMREX_SPACEDIM;
    const int idGr_vel_y = nCompIn + 1 * AMREX_SPACEDIM;
    const int idGr_vel_z = nCompIn + 2 * AMREX_SPACEDIM;
    const int idQ = nCompIn + 3 * AMREX_SPACEDIM;
    const int idQNorm = nCompIn + 3 * AMREX_SPACEDIM + 1 /*Q*/;
    const int nCompOut = nCompIn + 3 * AMREX_SPACEDIM + 2 /*Q and Q_norm*/;

    // Check periodicity in given coordinate direction; analysis_util::gradient
    // reads the symmetry planes (sym_dir) itself
    Vector<int> is_per(AMREX_SPACEDIM, 1);
    pp.queryarr("is_per", is_per, 0, AMREX_SPACEDIM);
    Print() << "Periodicity assumed for this case: ";
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      Print() << is_per[idim] << " ";
    }
    Print() << "\n";
    BCRec vel_x_BC;
    BCRec vel_y_BC;
    BCRec vel_z_BC;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      vel_x_BC.setLo(idim, BCType::foextrap);
      vel_y_BC.setLo(idim, BCType::foextrap);
      vel_z_BC.setLo(idim, BCType::foextrap);
      vel_x_BC.setHi(idim, BCType::foextrap);
      vel_y_BC.setHi(idim, BCType::foextrap);
      vel_z_BC.setHi(idim, BCType::foextrap);
      if (is_per[idim]) {
        vel_x_BC.setLo(idim, BCType::int_dir);
        vel_y_BC.setLo(idim, BCType::int_dir);
        vel_z_BC.setLo(idim, BCType::int_dir);
        vel_x_BC.setHi(idim, BCType::int_dir);
        vel_y_BC.setHi(idim, BCType::int_dir);
        vel_z_BC.setHi(idim, BCType::int_dir);
      }
    }

    int coord = 0;

    // ---------------------------------------------------------------------
    // Let's start the real work
    // ---------------------------------------------------------------------
    Vector<MultiFab> state(Nlev);
    Vector<Geometry> geoms(Nlev);
    Vector<BoxArray> grids(Nlev);
    Vector<DistributionMapping> dmap(Nlev);
    const int nGrow = 1;

    // Read data on all the levels
    for (int lev = 0; lev < Nlev; ++lev) {

      const BoxArray ba = amrData.boxArray(lev);
      grids[lev] = ba;
      dmap[lev] = DistributionMapping(ba);
      geoms[lev] =
        Geometry(amrData.ProbDomain()[lev], &rb, coord, &(is_per[0]));
      state[lev].define(grids[lev], dmap[lev], nCompOut, nGrow);

      Print() << "Reading data for level: " << lev << std::endl;
      amrData.FillVar(state[lev], lev, inVarNames, destFillComps);

      // Velocities are components 0..2 of state (see inVarNames)
      state[lev].FillBoundary(0, AMREX_SPACEDIM, geoms[lev].periodicity());
    }

    // Cell-centered velocity gradients, stored in state from idGr_vel_x on
    // (component n * AMREX_SPACEDIM + dir). At a symmetry plane only the
    // velocity component normal to it is odd (zero on the plane); the
    // tangential components have zero normal gradient
    const Vector<IntVect> velParity = {
      IntVect::TheDimensionVector(0), IntVect::TheDimensionVector(1),
      IntVect::TheDimensionVector(2)};
    Vector<MultiFab> gradVel;
    gradVel.reserve(Nlev);
    for (int lev = 0; lev < Nlev; ++lev) {
      gradVel.emplace_back(
        state[lev], amrex::make_alias, idGr_vel_x, 3 * AMREX_SPACEDIM);
    }
    analysis_util::gradient(state, geoms, 0, 3, gradVel, &velParity);

    for (int lev = 0; lev < Nlev; ++lev) {
      MultiFab gradAlias_vel_x(
        state[lev], amrex::make_alias, idGr_vel_x, AMREX_SPACEDIM);
      MultiFab gradAlias_vel_y(
        state[lev], amrex::make_alias, idGr_vel_y, AMREX_SPACEDIM);
      MultiFab gradAlias_vel_z(
        state[lev], amrex::make_alias, idGr_vel_z, AMREX_SPACEDIM);
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
      for (MFIter mfi(state[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        auto const& grad_vel_x_a = gradAlias_vel_x.const_array(mfi);
        auto const& grad_vel_y_a = gradAlias_vel_y.const_array(mfi);
        auto const& grad_vel_z_a = gradAlias_vel_z.const_array(mfi);

        // Intermediates:
        MultiFab S_mf(
          state[lev].boxArray(), state[lev].DistributionMap(), 9, 0);
        auto const& S_a = S_mf[mfi].array();
        MultiFab S_abs_mf(
          state[lev].boxArray(), state[lev].DistributionMap(), 1, 0);
        auto const& S_abs_a = S_abs_mf[mfi].array();
        MultiFab Omega_mf(
          state[lev].boxArray(), state[lev].DistributionMap(), 9, 0);
        auto const& Omega_a = Omega_mf[mfi].array();
        MultiFab Omega_abs_mf(
          state[lev].boxArray(), state[lev].DistributionMap(), 1, 0);
        auto const& Omega_abs_a = Omega_abs_mf[mfi].array();

        auto const& Q = state[lev].array(mfi, idQ);
        auto const& Q_norm = state[lev].array(mfi, idQNorm);

        amrex::ParallelFor(
          bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            // Compute Strain Rate Tensor S_ij:
            S_a(i, j, k, AMREX_SPACEDIM * 0 + 0) = grad_vel_x_a(i, j, k, 0);
            S_a(i, j, k, AMREX_SPACEDIM * 0 + 1) =
              0.5 * (grad_vel_x_a(i, j, k, 1) + grad_vel_y_a(i, j, k, 0));
            S_a(i, j, k, AMREX_SPACEDIM * 0 + 2) =
              0.5 * (grad_vel_x_a(i, j, k, 2) + grad_vel_z_a(i, j, k, 0));

            S_a(i, j, k, AMREX_SPACEDIM * 1 + 0) =
              0.5 * (grad_vel_y_a(i, j, k, 0) + grad_vel_x_a(i, j, k, 1));
            S_a(i, j, k, AMREX_SPACEDIM * 1 + 1) = grad_vel_y_a(i, j, k, 1);
            S_a(i, j, k, AMREX_SPACEDIM * 1 + 2) =
              0.5 * (grad_vel_y_a(i, j, k, 2) + grad_vel_z_a(i, j, k, 1));

            S_a(i, j, k, AMREX_SPACEDIM * 2 + 0) =
              0.5 * (grad_vel_z_a(i, j, k, 0) + grad_vel_x_a(i, j, k, 2));
            S_a(i, j, k, AMREX_SPACEDIM * 2 + 1) =
              0.5 * (grad_vel_z_a(i, j, k, 1) + grad_vel_y_a(i, j, k, 2));
            S_a(i, j, k, AMREX_SPACEDIM * 2 + 2) = grad_vel_z_a(i, j, k, 2);

            S_abs_a(i, j, k) = S_a(i, j, k, AMREX_SPACEDIM * 0 + 0) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 0 + 0) +
                               S_a(i, j, k, AMREX_SPACEDIM * 0 + 1) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 0 + 1) +
                               S_a(i, j, k, AMREX_SPACEDIM * 0 + 2) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 0 + 2) +
                               S_a(i, j, k, AMREX_SPACEDIM * 1 + 0) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 1 + 0) +
                               S_a(i, j, k, AMREX_SPACEDIM * 1 + 1) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 1 + 1) +
                               S_a(i, j, k, AMREX_SPACEDIM * 1 + 2) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 1 + 2) +
                               S_a(i, j, k, AMREX_SPACEDIM * 2 + 0) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 2 + 0) +
                               S_a(i, j, k, AMREX_SPACEDIM * 2 + 1) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 2 + 1) +
                               S_a(i, j, k, AMREX_SPACEDIM * 2 + 2) *
                                 S_a(i, j, k, AMREX_SPACEDIM * 2 + 2);

            // Compute Vorticity Tensor Omega_ij:
            Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 0) = 0.0;
            Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 1) =
              0.5 * (grad_vel_x_a(i, j, k, 1) - grad_vel_y_a(i, j, k, 0));
            Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 2) =
              0.5 * (grad_vel_x_a(i, j, k, 2) - grad_vel_z_a(i, j, k, 0));

            Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 0) =
              0.5 * (grad_vel_y_a(i, j, k, 0) - grad_vel_x_a(i, j, k, 1));
            Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 1) = 0.0;
            Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 2) =
              0.5 * (grad_vel_y_a(i, j, k, 2) - grad_vel_z_a(i, j, k, 1));

            Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 0) =
              0.5 * (grad_vel_z_a(i, j, k, 0) - grad_vel_x_a(i, j, k, 2));
            Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 1) =
              0.5 * (grad_vel_z_a(i, j, k, 1) - grad_vel_y_a(i, j, k, 2));
            Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 2) = 0.0;

            Omega_abs_a(i, j, k) = Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 0) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 0) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 1) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 1) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 2) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 0 + 2) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 0) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 0) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 1) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 1) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 2) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 1 + 2) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 0) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 0) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 1) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 1) +
                                   Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 2) *
                                     Omega_a(i, j, k, AMREX_SPACEDIM * 2 + 2);

            // Compute Q-criterion:
            Q(i, j, k) = 0.5 * (Omega_abs_a(i, j, k) - S_abs_a(i, j, k));
            Q_norm(i, j, k) = (Omega_abs_a(i, j, k) - S_abs_a(i, j, k)) /
                              (Omega_abs_a(i, j, k) + S_abs_a(i, j, k));
          });
      }
    }

    // ---------------------------------------------------------------------
    // Write the results
    // ---------------------------------------------------------------------
    Vector<std::string> nnames(nCompOut);
    for (int i = 0; i < nCompIn; ++i) {
      nnames[i] = inVarNames[i];
    }
    nnames[idGr_vel_x + 0] = gradVar_vel_x + "_gx";
    nnames[idGr_vel_x + 1] = gradVar_vel_x + "_gy";
    nnames[idGr_vel_x + 2] = gradVar_vel_x + "_gz";
    nnames[idGr_vel_y + 0] = gradVar_vel_y + "_gx";
    nnames[idGr_vel_y + 1] = gradVar_vel_y + "_gy";
    nnames[idGr_vel_y + 2] = gradVar_vel_y + "_gz";
    nnames[idGr_vel_z + 0] = gradVar_vel_z + "_gx";
    nnames[idGr_vel_z + 1] = gradVar_vel_z + "_gy";
    nnames[idGr_vel_z + 2] = gradVar_vel_z + "_gz";

    nnames[idQ] = "Q";
    nnames[idQNorm] = "Q_norm";

    std::string outfile(getFileRoot(infile) + "_qCriterion");
    pp.query("outfile", outfile);

    // Cap the number of plotfile data files via the n_files option (AMReX)
    int n_files = amrex::VisMF::GetNOutFiles();
    pp.query("n_files", n_files);
    amrex::VisMF::SetNOutFiles(n_files);

    Print() << "Writing new data to " << outfile << std::endl;
    Vector<int> isteps(Nlev, 0);
    Vector<IntVect> refRatios(Nlev - 1, {AMREX_D_DECL(2, 2, 2)});
    amrex::WriteMultiLevelPlotfile(
      outfile, Nlev, GetVecOfConstPtrs(state), nnames, geoms, 0.0, isteps,
      refRatios);
  }
  amrex::Finalize();
  return 0;
}
