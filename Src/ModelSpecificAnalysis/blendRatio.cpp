// Parallel backends marked "No" for this tool in the parallel-support table
// (Docs/source/index.rst): it does not compile, crashes or gives wrong
// results with them, so such builds are refused at compile time.
#if defined(AMREX_USE_GPU)
#error \
  "blendRatio does not support GPU builds (see the parallel-support table in Docs/source/index.rst). Build with USE_CUDA, USE_HIP and USE_SYCL set to FALSE."
#endif

#include <string>
#include <iostream>
#include <set>
#include <cstring>

#include <AMReX_ParmParse.H>
#include <AMReX_MultiFab.H>
#include <AMReX_DataServices.H>
#include <AMReX_VisMF.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_PlotFileUtil.H>
#include <PelePhysics.H>

using namespace amrex;

static void
print_usage(int, char* argv[])
{
  std::cerr
    << "Computes the local blend ratio of two or more fuel species from an\n"
       "AMReX plotfile,\n"
       "  R_k = X_k / sum_j X_j   (j over the fuel species),\n"
       "e.g. R_H2 = X_H2 / (X_H2 + X_NH3), together with the summed fuel mole\n"
       "fraction X_fuel.\n\n"

    << "Usage:\n"
    << "  " << argv[0] << " infile=FILE fuelNames=\"N1 N2 ...\" [OPTIONS]\n\n"

    << "Required arguments:\n"
    << "  infile=FILE             AMReX plotfile holding Y(<species>) for "
       "every\n"
    << "                          species in the compiled mechanism\n"
    << "  fuelNames=\"N1 N2 ...\"   Two or more fuel species\n\n"

    << "Options:\n"
    << "  minFuelMoleFrac=F       Below this X_fuel, R_<fuel> is set to "
       "fillValue\n"
    << "                          (DEF: 1e-6)\n"
    << "  fillValue=F             Value of R_<fuel> in masked cells (DEF: -1)\n"
    << "  outsuffix=STR           Suffix appended to the input name (DEF: "
       "_blendRatio)\n"
    << "  finestLevel=N           Finest AMR level used (DEF: finest in "
       "file)\n"
    << "  is_per=I J [K]          Periodicity flags per direction (DEF: 1 1 "
       "1)\n"
    << "  Aux_Variables=\"V1 ...\"  Variables copied unchanged to the output\n"
    << "  n_files=N               Max number of plotfile data files written\n"
    << "  -h, --help              Show this help message\n\n"

    << "The ratio describes the fuel species present in the cell. For a blend\n"
       "that is conserved through the flame, use computeMixtureFraction with\n"
       "fuelBlend=1.\n";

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

    if (pp.contains("help"))
      print_usage(argc, argv);

    if (pp.contains("verbose"))
      AmrData::SetVerbose(true);

    std::string plotFileName;
    pp.get("infile", plotFileName);

    Vector<std::string> fuelNames;
    pp.getarr("fuelNames", fuelNames);
    const int nFuel = static_cast<int>(fuelNames.size());
    if (nFuel < 2) {
      amrex::Abort("blendRatio needs at least two species in fuelNames");
    }

    Real minFuelMoleFrac = 1.0e-6;
    pp.query("minFuelMoleFrac", minFuelMoleFrac);
    Real fillValue = -1.0;
    pp.query("fillValue", fillValue);
    std::string outsuffix = "_blendRatio";
    pp.query("outsuffix", outsuffix);
    Vector<int> is_per(AMREX_SPACEDIM, 1);
    pp.queryarr("is_per", is_per, 0, AMREX_SPACEDIM);

    const std::string eosName =
      pele::physics::PhysicsType::eos_type::identifier();
    if (eosName == "GammaLaw" || eosName == "Manifold") {
      amrex::Abort(
        "blendRatio needs a chemical mechanism, but the compiled EOS is " +
        eosName);
    }

    Vector<std::string> spec_names;
    pele::physics::eos::speciesNames<pele::physics::PhysicsType::eos_type>(
      spec_names);
    auto eos = pele::physics::PhysicsType::eos();
    Real mwt[NUM_SPECIES];
    eos.molecular_weight(mwt);

    // Locate each fuel species in the mechanism ordering used to fill indata.
    Vector<int> fuelIdx(nFuel, -1);
    for (int f = 0; f < nFuel; ++f) {
      for (int i = 0; i < NUM_SPECIES; ++i) {
        if (spec_names[i] == fuelNames[f]) {
          fuelIdx[f] = i;
        }
      }
      if (fuelIdx[f] < 0) {
        amrex::Abort(
          "Fuel species " + fuelNames[f] + " not found in mechanism");
      }
      for (int g = 0; g < f; ++g) {
        if (fuelIdx[g] == fuelIdx[f]) {
          amrex::Abort("Fuel species " + fuelNames[f] + " listed twice");
        }
      }
    }

    DataServices::SetBatchMode();
    Amrvis::FileType fileType(Amrvis::NEWPLT);
    DataServices dataServices(plotFileName, fileType);
    if (!dataServices.AmrDataOk()) {
      DataServices::Dispatch(DataServices::ExitRequest, NULL);
    }
    AmrData& amrData = dataServices.AmrDataRef();

    int finestLevel = amrData.FinestLevel();
    pp.query("finestLevel", finestLevel);
    const int Nlev = finestLevel + 1;

    int nAuxVar = pp.countval("Aux_Variables");
    Vector<std::string> auxVar(nAuxVar);
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      pp.get("Aux_Variables", auxVar[ivar], ivar);
    }

    // Input: all species (the full set is needed for the mean molecular
    // weight in X_fuel), then the auxiliary variables.
    // Output: R_<fuel> per fuel, X_fuel, then the auxiliary variables.
    const int idAuxLocal = NUM_SPECIES;
    const int idXfuelOut = nFuel;
    const int idAuxOut = nFuel + 1;
    const int nCompIn = NUM_SPECIES + nAuxVar;
    const int nCompOut = idAuxOut + nAuxVar;
    Vector<std::string> inNames(nCompIn), outNames(nCompOut);
    Vector<int> destFillComps(nCompIn);
    for (int i = 0; i < NUM_SPECIES; ++i) {
      destFillComps[i] = i;
      inNames[i] = "Y(" + spec_names[i] + ")";
    }
    for (int f = 0; f < nFuel; ++f) {
      outNames[f] = "R_" + fuelNames[f];
    }
    outNames[idXfuelOut] = "X_fuel";
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      if (amrData.StateNumber(auxVar[ivar]) < 0) {
        amrex::Abort("Unknown auxiliary variable name: " + auxVar[ivar]);
      }
      destFillComps[idAuxLocal + ivar] = idAuxLocal + ivar;
      inNames[idAuxLocal + ivar] = auxVar[ivar];
      outNames[idAuxOut + ivar] = auxVar[ivar];
    }
    {
      std::set<std::string> seen;
      for (const auto& nm : outNames) {
        if (!seen.insert(nm).second) {
          amrex::Abort("Output variable " + nm + " would be written twice");
        }
      }
    }

    // Tables for the kernel: inverse molecular weights of all species, and the
    // mechanism index of each fuel species.
    Vector<Real> invW_h(NUM_SPECIES);
    for (int i = 0; i < NUM_SPECIES; ++i) {
      invW_h[i] = 1.0 / mwt[i];
    }
    Gpu::DeviceVector<Real> invW_d(NUM_SPECIES);
    Gpu::DeviceVector<int> fuelIdx_d(nFuel);
    Gpu::copyAsync(Gpu::hostToDevice, invW_h.begin(), invW_h.end(),
                   invW_d.begin());
    Gpu::copyAsync(Gpu::hostToDevice, fuelIdx.begin(), fuelIdx.end(),
                   fuelIdx_d.begin());
    Gpu::streamSynchronize();
    const Real* invW = invW_d.data();
    const int* fIdx = fuelIdx_d.data();

    Vector<MultiFab> outdata(Nlev);
    Vector<Geometry> geoms(Nlev);
    RealBox rb(&(amrData.ProbLo()[0]), &(amrData.ProbHi()[0]));
    constexpr int nGrow = 0;

    for (int lev = 0; lev < Nlev; ++lev) {
      const BoxArray ba = amrData.boxArray(lev);
      const DistributionMapping dm(ba);
      MultiFab indata(ba, dm, nCompIn, nGrow);
      outdata[lev].define(ba, dm, nCompOut, nGrow);

      Print() << "Reading data for level " << lev << std::endl;
      amrData.FillVar(indata, lev, inNames, destFillComps);
      geoms[lev] = Geometry(
        amrData.ProbDomain()[lev], &rb, amrData.CoordSys(), &(is_per[0]));

      auto in_ma = indata.const_arrays();
      auto out_ma = outdata[lev].arrays();
      amrex::ParallelFor(
        outdata[lev],
        [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
          // X_k = W_mix Y_k / W_k: the mean molecular weight cancels in R_k
          // and is only needed for X_fuel.
          Real molAll = 0.0;
          for (int n = 0; n < NUM_SPECIES; ++n) {
            molAll += in_ma[box_no](i, j, k, n) * invW[n];
          }
          Real molFuel = 0.0;
          for (int f = 0; f < nFuel; ++f) {
            molFuel += amrex::max(in_ma[box_no](i, j, k, fIdx[f]), 0.0) *
                       invW[fIdx[f]];
          }
          const Real Xfuel = (molAll > 0.0) ? molFuel / molAll : 0.0;
          out_ma[box_no](i, j, k, idXfuelOut) = Xfuel;
          const bool masked = !(Xfuel >= minFuelMoleFrac) || molFuel <= 0.0;
          for (int f = 0; f < nFuel; ++f) {
            out_ma[box_no](i, j, k, f) =
              masked ? fillValue
                     : amrex::max(in_ma[box_no](i, j, k, fIdx[f]), 0.0) *
                         invW[fIdx[f]] / molFuel;
          }
        });

      for (int ivar = 0; ivar < nAuxVar; ++ivar) {
        MultiFab::Copy(
          outdata[lev], indata, idAuxLocal + ivar, idAuxOut + ivar, 1, nGrow);
      }
      Print() << "Derive finished for level " << lev << std::endl;
    }

    std::string outfile(getFileRoot(plotFileName) + outsuffix);

    int n_files = amrex::VisMF::GetNOutFiles();
    pp.query("n_files", n_files);
    amrex::VisMF::SetNOutFiles(n_files);

    Print() << "Writing new data to " << outfile << std::endl;
    Vector<int> isteps(Nlev, 0);
    Vector<IntVect> refRatios(Nlev - 1);
    for (int lev = 0; lev < Nlev - 1; ++lev) {
      const int rr = amrData.RefRatio()[lev];
      refRatios[lev] = IntVect{AMREX_D_DECL(rr, rr, rr)};
    }
    amrex::WriteMultiLevelPlotfile(
      outfile, Nlev, GetVecOfConstPtrs(outdata), outNames, geoms, 0.0, isteps,
      refRatios);
  }
  Finalize();
  return 0;
}
