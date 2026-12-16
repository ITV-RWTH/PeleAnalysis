// Parallel backends marked "No" for this tool in the parallel-support table
// (Docs/source/index.rst): it does not compile, crashes or gives wrong
// results with them, so such builds are refused at compile time.
#if defined(AMREX_USE_GPU)
#error \
  "plotDiffusionFlux does not support GPU builds (see the parallel-support table in Docs/source/index.rst). Build with USE_CUDA, USE_HIP and USE_SYCL set to FALSE."
#endif

#include <algorithm>
#include <cstring>
#include <string>
#include <iostream>
#include <memory>

#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_PlotFileUtil.H>

#include <analysis_util.H>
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
            << "  " << argv[0]
            << " infile=FILE is_per=\"I I (I)\" [OPTIONS]\n\n"

            << "Required arguments:\n"
            << "  infile=FILE        AMReX plotfile\n"
            << "  is_per=I I (I)     Periodicity per direction (must match the "
            << "simulation)\n\n"

            << "Options:\n"
            << "  -h, --help         Show this help message\n\n"
            << "Visit PeleAnalysis/Src/InputSamples for examples or refer to "
            << "the documentation.\n";

  std::exit(1);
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

    std::string plotFileName;
    pp.get("infile", plotFileName);
    PlotFileData pf(plotFileName);

    trans_parms.initialize();
    const bool use_soret = trans_parms.host_parm().use_soret;

    int finestLevel = pf.finestLevel();
    pp.query("finestLevel", finestLevel);
    finestLevel = std::min(finestLevel, pf.finestLevel());
    const int Nlev = finestLevel + 1;

    // Auxiliary variables: names copied unchanged from input to output plotfile
    int nAuxVar = pp.countval("Aux_Variables");
    Vector<std::string> auxVar(nAuxVar);
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      pp.get("Aux_Variables", auxVar[ivar], ivar);
    }

    // Periodicity has no safe default: it must match the simulation. The
    // other boundaries get a zero normal gradient (Neumann), which is also
    // the correct symmetry condition for the scalars X and T
    Vector<int> is_per(AMREX_SPACEDIM, 0);
    pp.getarr("is_per", is_per, 0, AMREX_SPACEDIM);

    Vector<std::string> spec_names;
    pele::physics::eos::speciesNames<pele::physics::PhysicsType::eos_type>(
      spec_names);
    const std::string TName = "temp";
    const std::string RName = "density";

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
    // T is only needed for the Soret term
    const int nPhiGrad = use_soret ? nPhi : NUM_SPECIES;

    // Output: flux components of species n at n*AMREX_SPACEDIM + dir, aux vars
    const int idAuxOut = NUM_SPECIES * AMREX_SPACEDIM;
    const int nCompOut = idAuxOut + nAuxVar;

    Vector<std::string> outNames(nCompOut);
    Vector<std::string> inNames(nCompIn);
    const std::string dirNames[3] = {"x", "y", "z"};
    for (int i = 0; i < NUM_SPECIES; ++i) {
      inNames[idYlocal + i] = "Y(" + spec_names[i] + ")";
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        outNames[i * AMREX_SPACEDIM + d] =
          "j_" + dirNames[d] + "(" + spec_names[i] + ")";
      }
    }
    inNames[idTlocal] = TName;
    inNames[idRlocal] = RName;

    // Auxiliary variables are read into the input MultiFab and appended,
    // unchanged, to the output plotfile after the computed fields
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      inNames[idAuxLocal + ivar] = auxVar[ivar];
      outNames[idAuxOut + ivar] = auxVar[ivar];
    }

    // Every input variable must be in the plotfile (aborts otherwise)
    for (const auto& name : inNames) {
      analysis_util::find_var_index(pf.varNames(), name);
    }

    RealBox rb(&(pf.probLo()[0]), &(pf.probHi()[0]));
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
      grids[lev] = pf.boxArray(lev);
      dmap[lev] = pf.DistributionMap(lev);
      geoms[lev] = Geometry(pf.probDomain(lev), &rb, coord, &(is_per[0]));
      indata[lev].define(grids[lev], dmap[lev], nCompIn, nGrow);
      indata[lev].setVal(0.0);
      work[lev].define(grids[lev], dmap[lev], nCompWork, nGrow);
      work[lev].setVal(0.0);
      gradPhi[lev].define(grids[lev], dmap[lev], nPhiGrad * AMREX_SPACEDIM, 0);
      outdata[lev].reset(new MultiFab(grids[lev], dmap[lev], nCompOut, 0));

      Print() << "Reading data for level " << lev << std::endl;
      for (int n = 0; n < nCompIn; ++n) {
        MultiFab::Copy(indata[lev], pf.get(lev, inNames[n]), 0, n, 1, 0);
      }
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

    // Composite cell-centered gradients of X_n and T (coarse-fine
    // consistent). X and T are scalars, so they are even at symmetry planes
    // whatever sym_dir or odd_dir are set to
    Print() << "Computing the gradients of " << nPhiGrad << " fields"
            << std::endl;
    const Vector<IntVect> evenParity(nPhiGrad, IntVect(0));
    analysis_util::gradient(
      work, geoms, idPhiwork, nPhiGrad, gradPhi, &evenParity);

    // j_i = -rhoD_i grad(X_i) [- rhoD_i chi_i grad(T)/T], then the
    // mass-conserving correction j_i -= Y_i sum_k j_k (as PeleLMeX does)
    for (int lev = 0; lev < Nlev; ++lev) {
#ifdef AMREX_USE_OMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
      for (MFIter mfi(*outdata[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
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

    std::string outfile(analysis_util::get_file_root(plotFileName) + "_J");

    // Cap the number of plotfile data files via the n_files option (AMReX)
    analysis_util::set_plot_nfiles();

    Print() << "Writing new data to " << outfile << std::endl;
    Vector<int> isteps(Nlev, 0);
    Vector<IntVect> refRatios(Nlev - 1);
    for (int lev = 0; lev < Nlev - 1; ++lev) {
      refRatios[lev] = IntVect(pf.refRatio(lev));
    }
    amrex::WriteMultiLevelPlotfile(
      outfile, Nlev, GetVecOfConstPtrs(outdata), outNames, geoms, pf.time(),
      isteps, refRatios);
  }
  Finalize();
  return 0;
}
