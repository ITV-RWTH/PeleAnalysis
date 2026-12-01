// Parallel backends marked "No" for this tool in the parallel-support table
// (Docs/source/index.rst): it does not compile, crashes or gives wrong
// results with them, so such builds are refused at compile time.
#if defined(AMREX_USE_GPU)
#error \
  "computeMixtureFraction does not support GPU builds (see the parallel-support table in Docs/source/index.rst). Build with USE_CUDA, USE_HIP and USE_SYCL set to FALSE."
#endif

#include <string>
#include <iostream>
#include <set>
#include <cstring>
#include <cmath>
#include <algorithm>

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
    << "Computes the Bilger mixture fraction Z from an AMReX plotfile, and\n"
       "optionally the mass fraction of every element in the mechanism, the\n"
       "local equivalence ratio and the local composition of a blended fuel.\n"
       "The fuel stream may be a single species or a blend.\n\n"

    << "Usage:\n"
    << "  " << argv[0] << " infile=FILE [OPTIONS]\n\n"

    << "Required arguments:\n"
    << "  infile=FILE             AMReX plotfile holding Y(<species>) for "
       "every\n"
    << "                          species in the compiled mechanism\n\n"

    << "Fuel stream (pick one; DEF: pure H2):\n"
    << "  fuelName=NAME           Single fuel species\n"
    << "  fuelNames=\"N1 N2 ...\"   Blend components, with one of:\n"
    << "  fuelMoleFracs=\"X1 ...\"    their mole fractions\n"
    << "  fuelMassFracs=\"Y1 ...\"    their mass fractions\n"
    << "                          Either is normalised to sum to one\n\n"

    << "Options:\n"
    << "  YO2ox=F                 O2 mass fraction of the oxidizer (DEF: "
       "0.233)\n"
    << "  YN2ox=F                 N2 mass fraction of the oxidizer (DEF: "
       "0.767)\n"
    << "  elementMassFracs=0|1    Also write Z_<elem> for each mechanism "
       "element (DEF: 0)\n"
    << "  equivRatio=0|1          Also write the local equivalence ratio phi "
       "(DEF: 0)\n"
    << "  phiMax=F                Cap on phi where there is no oxygen (DEF: "
       "1e10)\n"
    << "  fuelBlend=0|1           Also write, per fuel component, Z_<fuel> and "
       "the\n"
    << "                          local fuel mole fraction X_<fuel>_fuel (DEF: "
       "0)\n"
    << "  blendZmin=F             Below this total fuel mass fraction "
       "X_<fuel>_fuel\n"
    << "                          is set to blendFill (DEF: 1e-3)\n"
    << "  blendFill=F             Fill value for masked cells (DEF: -1)\n"
    << "  outsuffix=STR           Suffix appended to the input name (DEF: "
       "_ZC)\n"
    << "  finestLevel=N           Finest AMR level used (DEF: finest in "
       "file)\n"
    << "  is_per=I J [K]          Periodicity flags per direction (DEF: 1 1 "
       "1)\n"
    << "  Aux_Variables=\"V1 ...\"  Variables copied unchanged to the output\n"
    << "  n_files=N               Max number of plotfile data files written\n"
    << "  -h, --help              Show this help message\n\n"

    << "For a reaction progress variable, use the progVar tool.\n"
    << "Visit PeleAnalysis/Src/InputSamples for examples or refer to "
       "the documentation.\n";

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

    // Fuel stream. Either a single species or a blend given as fuelNames plus
    // one of fuelMoleFracs / fuelMassFracs. The component list is settled first
    // so that reading, validating and normalising the fractions happens once,
    // on every path, rather than being duplicated per case.
    Vector<std::string> fuelNames;
    if (pp.countval("fuelNames") > 0) {
      pp.getarr("fuelNames", fuelNames);
    } else {
      std::string fuelName = "H2";
      pp.query("fuelName", fuelName);
      fuelNames = {fuelName};
    }
    const int nFuel = static_cast<int>(fuelNames.size());

    Vector<Real> fuelFracs;
    bool fuelFracsAreMole = true;
    const int nMole = pp.countval("fuelMoleFracs");
    const int nMass = pp.countval("fuelMassFracs");
    if (nMole > 0 && nMass > 0) {
      amrex::Abort("Give either fuelMoleFracs or fuelMassFracs, not both");
    }
    if (nMole > 0) {
      pp.getarr("fuelMoleFracs", fuelFracs);
    } else if (nMass > 0) {
      pp.getarr("fuelMassFracs", fuelFracs);
      fuelFracsAreMole = false;
    } else if (nFuel == 1) {
      // A lone component needs no fraction: any positive value normalises to 1
      // in the loop below.
      fuelFracs = {1.0};
    } else {
      amrex::Abort("fuelNames with more than one entry needs fuelMoleFracs or "
                   "fuelMassFracs");
    }

    if (static_cast<int>(fuelFracs.size()) != nFuel) {
      amrex::Abort("fuelNames and the fuel fractions must have equal length");
    }
    Real sumF = 0.0;
    for (const Real x : fuelFracs) {
      if (x < 0.0) {
        amrex::Abort("Fuel fractions must not be negative");
      }
      sumF += x;
    }
    if (sumF <= 0.0) {
      amrex::Abort("Fuel fractions must not sum to zero");
    }
    for (Real& x : fuelFracs) {
      x /= sumF;
    }

    // Oxidizer stream composition (mass fractions); defaults to air.
    Real YO2ox = 0.233;
    pp.query("YO2ox", YO2ox);
    Real YN2ox = 0.767;
    pp.query("YN2ox", YN2ox);
    std::string outsuffix = "_ZC";
    pp.query("outsuffix", outsuffix);
    int elementMassFracs = 0;
    pp.query("elementMassFracs", elementMassFracs);
    int equivRatio = 0;
    pp.query("equivRatio", equivRatio);
    Real phiMax = 1.0e10;
    pp.query("phiMax", phiMax);
    int fuelBlend = 0;
    pp.query("fuelBlend", fuelBlend);
    Real blendZmin = 1.0e-3;
    pp.query("blendZmin", blendZmin);
    Real blendFill = -1.0;
    pp.query("blendFill", blendFill);
    // Upper bound on the number of fuel components fuelBlend can handle; it
    // only sizes the fixed arrays handed to the device kernel.
    constexpr int maxBlend = 8;
    if (fuelBlend && nFuel > maxBlend) {
      amrex::Abort(
        "fuelBlend supports at most " + std::to_string(maxBlend) +
        " fuel components");
    }
    Vector<int> is_per(AMREX_SPACEDIM, 1);
    pp.queryarr("is_per", is_per, 0, AMREX_SPACEDIM);
    DataServices::SetBatchMode();
    Amrvis::FileType fileType(Amrvis::NEWPLT);

    DataServices dataServices(plotFileName, fileType);
    if (!dataServices.AmrDataOk()) {
      DataServices::Dispatch(DataServices::ExitRequest, NULL);
    }
    AmrData& amrData = dataServices.AmrDataRef();

    int finestLevel = amrData.FinestLevel();
    pp.query("finestLevel", finestLevel);
    int Nlev = finestLevel + 1;
    Vector<std::string> spec_names;
    pele::physics::eos::speciesNames<pele::physics::PhysicsType::eos_type>(
      spec_names);
    auto eos = pele::physics::PhysicsType::eos();

    // The CHON helpers this tool used to call raise an error for these two, and
    // the general mechanism calls below would instead return meaningless
    // numbers, so the check has to be made explicitly.
    const std::string eosName =
      pele::physics::PhysicsType::eos_type::identifier();
    if (eosName == "GammaLaw" || eosName == "Manifold") {
      amrex::Abort(
        "computeMixtureFraction needs a chemical mechanism, but the compiled "
        "EOS is " +
        eosName);
    }

    // The element set comes from the mechanism: its size, its names and its
    // order are all mechanism properties and none of them is CHON in general.
    // drm19's own order is O H C N Ar, alzeta carries F, IonizedAir carries a
    // free electron, and Ar or He appear in about half of the bundled
    // mechanisms. Assuming a CHON quartet silently drops every one of those.
    Vector<std::string> elemNames;
    CKSYME_STR(elemNames);
    Real atw[NUM_ELEMENTS];
    CKAWT(atw);
    int ecomp[NUM_SPECIES * NUM_ELEMENTS];
    CKNCF(ecomp);

    // Auxiliary variables: names copied unchanged from input to output plotfile
    int nAuxVar = pp.countval("Aux_Variables");
    Vector<std::string> auxVar(nAuxVar);
    for (int ivar = 0; ivar < nAuxVar; ++ivar) {
      pp.get("Aux_Variables", auxVar[ivar], ivar);
    }

    // Output layout: Z, then one elemental mass fraction per element in the
    // mechanism when they are requested, then phi, then the fuel blend block
    // (Z_<fuel> per component, Z_ox, X_<fuel>_fuel per component and the
    // residual of the decomposition), then the auxiliary variables.
    constexpr int idZlocal = 0; // Z out here
    const int idElemOut = 1;
    const int nElemOut = elementMassFracs ? NUM_ELEMENTS : 0;
    const int idPhiOut = idElemOut + nElemOut;
    const int nPhiOut = equivRatio ? 1 : 0;
    const int idBlendOut = idPhiOut + nPhiOut;
    const int nBlendOut = fuelBlend ? 2 * nFuel + 2 : 0;

    const int idAuxLocal = NUM_SPECIES;            // aux vars start in input
    const int idAuxOut = idBlendOut + nBlendOut;   // aux vars start in output
    const int nCompIn = NUM_SPECIES + nAuxVar;
    const int nCompOut = idAuxOut + nAuxVar;
    Vector<std::string> outNames(nCompOut);
    Vector<std::string> inNames(nCompIn);
    Vector<int> destFillComps(nCompIn);

    for (int i = 0; i < NUM_SPECIES; ++i) {
      destFillComps[i] = i;
      inNames[i] = "Y(" + spec_names[i] + ")";
    }
    // out
    outNames[idZlocal] = "Z";
    for (int e = 0; e < nElemOut; ++e) {
      outNames[idElemOut + e] = "Z_" + elemNames[e];
    }
    if (equivRatio) {
      outNames[idPhiOut] = "phi";
    }
    if (fuelBlend) {
      for (int f = 0; f < nFuel; ++f) {
        outNames[idBlendOut + f] = "Z_" + fuelNames[f];
        outNames[idBlendOut + nFuel + 1 + f] = "X_" + fuelNames[f] + "_fuel";
      }
      outNames[idBlendOut + nFuel] = "Z_ox";
      outNames[idBlendOut + 2 * nFuel + 1] = "blendResidual";
    }

    // Auxiliary variables are read into the input MultiFab and appended,
    // unchanged, to the output plotfile after the computed field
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

    Vector<MultiFab> outdata(Nlev);
    Vector<Geometry> geoms(Nlev);
    RealBox rb(&(amrData.ProbLo()[0]), &(amrData.ProbHi()[0]));
    constexpr int nGrow = 0;

    Real Zfu = -1.0;
    Real Zox = -1.0;

    Real YF[NUM_SPECIES], YO[NUM_SPECIES];
    for (int i = 0; i < NUM_SPECIES; ++i) {
      YF[i] = 0.0;
      YO[i] = 0.0;
      if (spec_names[i] == "O2") {
        YO[i] = YO2ox;
      }
      if (spec_names[i] == "N2") {
        YO[i] = YN2ox;
      }
    }

    // Locate each fuel component in the mechanism ordering used to fill indata
    // (destFillComps[i] = i, inNames[i] = Y(spec_names[i])).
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

    // Bilger's coupling function is defined on C, H and O:
    //   beta = 2 Z_C / W_C + Z_H / (2 W_H) - Z_O / W_O
    // Each of the three is located by name in the mechanism's element list
    // rather than assumed to occupy a fixed slot; an element the mechanism does
    // not carry simply contributes nothing. Every other element - N, Ar, He, a
    // free electron - has zero weight, which is correct: they are diluents that
    // the coupling function is meant to ignore.
    Array<amrex::Real, NUM_ELEMENTS> Beta_mix;
    for (int e = 0; e < NUM_ELEMENTS; ++e) {
      Beta_mix[e] = 0.0;
      if (atw[e] <= 0.0) {
        continue;
      }
      if (elemNames[e] == "C") {
        Beta_mix[e] = 2.0 / atw[e];
      } else if (elemNames[e] == "H") {
        Beta_mix[e] = 1.0 / (2.0 * atw[e]);
      } else if (elemNames[e] == "O") {
        Beta_mix[e] = -1.0 / atw[e];
      }
    }

    amrex::Array<amrex::Real, NUM_SPECIES> spec_Bilger_fact;
    amrex::Real mwt[NUM_SPECIES];
    eos.molecular_weight(mwt);

    // Fuel stream mass fractions. Mole fractions need converting with
    //   Y_k = X_k W_k / sum_j (X_j W_j)
    // whereas mass fractions were already normalised to sum to one above and
    // are therefore the answer as they stand.
    if (fuelFracsAreMole) {
      Real denom = 0.0;
      for (int f = 0; f < nFuel; ++f) {
        denom += fuelFracs[f] * mwt[fuelIdx[f]];
      }
      for (int f = 0; f < nFuel; ++f) {
        YF[fuelIdx[f]] = fuelFracs[f] * mwt[fuelIdx[f]] / denom;
      }
    } else {
      for (int f = 0; f < nFuel; ++f) {
        YF[fuelIdx[f]] = fuelFracs[f];
      }
    }
    Print() << "Fuel stream composition (mass fractions):\n";
    for (int f = 0; f < nFuel; ++f) {
      Print() << "  Y(" << fuelNames[f] << ") = " << YF[fuelIdx[f]] << "\n";
    }

    // Mass fraction of each element in each species, in mechanism element
    // order,
    //   w_elem(e,i) = n_{e,i} * A_e / W_i
    // so that Z_e = sum_i w_elem(e,i) Y_i. This is the same expression as
    // eos.Y2Z, but with the mechanism lookups hoisted out of the cell loop:
    // Y2Z rebuilds atomicWeight, get_imw and the whole NUM_SPECIES*NUM_ELEMENTS
    // composition matrix on every call, which is not something to do per cell.
    amrex::Array2D<amrex::Real, 0, NUM_ELEMENTS - 1, 0, NUM_SPECIES - 1> w_elem;
    for (int e = 0; e < NUM_ELEMENTS; ++e) {
      for (int i = 0; i < NUM_SPECIES; ++i) {
        w_elem(e, i) =
          (atw[e] > 0.0) ? ecomp[i * NUM_ELEMENTS + e] * atw[e] / mwt[i] : 0.0;
      }
    }

    Zfu = 0.0;
    Zox = 0.0;
    for (int i = 0; i < NUM_SPECIES; ++i) {
      spec_Bilger_fact[i] = 0.0;
      for (int e = 0; e < NUM_ELEMENTS; ++e) {
        // w_elem is exactly the n_{e,i} A_e / W_i factor this used to spell out
        // inline, so it is reused rather than recomputed.
        spec_Bilger_fact[i] += Beta_mix[e] * w_elem(e, i);
      }
      Zfu += spec_Bilger_fact[i] * YF[i];
      Zox += spec_Bilger_fact[i] * YO[i];
    }
    if (Zfu == Zox) {
      amrex::Abort("Fuel and oxidizer Bilger values are equal; check the fuel "
                   "stream and oxidizer composition (Zfu - Zox is zero)");
    }
    const Real denom_inv = 1.0 / (Zfu - Zox);
    Print() << "Zfu = " << Zfu << ", Zox = " << Zox << std::endl;

    // An element outside C, H and O is invisible to Bilger's coupling function.
    // That is the right answer while it stands alone - Ar, He and free
    // electrons are diluents - and it is also the right answer for N, which the
    // formulation excludes deliberately even in a mechanism with NOx chemistry.
    // It is not the right answer for anything else that is bonded to C, H or O,
    // because that element is then part of the combustion chemistry and Z
    // cannot see it. Warn only in that last case, so the message means
    // something when it appears: F in the alzeta mechanism triggers it, Ar and
    // NOx nitrogen do not.
    auto isBilgerElem = [&](int e) {
      return elemNames[e] == "C" || elemNames[e] == "H" || elemNames[e] == "O";
    };
    for (int e = 0; e < NUM_ELEMENTS; ++e) {
      if (isBilgerElem(e) || elemNames[e] == "N") {
        continue;
      }
      for (int i = 0; i < NUM_SPECIES; ++i) {
        if (ecomp[i * NUM_ELEMENTS + e] == 0) {
          continue;
        }
        bool bondedToCHO = false;
        for (int e2 = 0; e2 < NUM_ELEMENTS; ++e2) {
          if (isBilgerElem(e2) && ecomp[i * NUM_ELEMENTS + e2] > 0) {
            bondedToCHO = true;
            break;
          }
        }
        if (bondedToCHO) {
          Print() << "\n*** WARNING: element " << elemNames[e]
                  << " is bonded to C, H or O in " << spec_names[i] << ".\n"
                  << "    The Bilger coupling function is built on C, H and O "
                     "alone, so Z does not\n"
                  << "    account for " << elemNames[e] << " chemistry. Z_"
                  << elemNames[e] << " and the other elemental mass\n"
                  << "    fractions are unaffected.\n\n";
          break; // one warning per element is enough
        }
      }
    }

    // ------------------------------------------------------------------------
    // Equivalence ratio and fuel blend. Both work on the element moles per unit
    // mass of mixture,
    //   n_e = sum_i nmol(e,i) Y_i,   nmol(e,i) = n_{e,i} / W_i,
    // which are conserved by chemistry, so neither quantity changes between
    // the fresh and the burnt state of the same parcel.
    // ------------------------------------------------------------------------
    const bool needElemMoles = equivRatio || fuelBlend;
    int iC = -1, iH = -1, iO = -1;
    for (int e = 0; e < NUM_ELEMENTS; ++e) {
      if (elemNames[e] == "C") {
        iC = e;
      } else if (elemNames[e] == "H") {
        iH = e;
      } else if (elemNames[e] == "O") {
        iO = e;
      }
    }
    if (equivRatio && iO < 0) {
      amrex::Abort("equivRatio needs a mechanism that carries O");
    }

    Vector<Real> nmol_h(NUM_ELEMENTS * NUM_SPECIES, 0.0);
    for (int e = 0; e < NUM_ELEMENTS; ++e) {
      for (int i = 0; i < NUM_SPECIES; ++i) {
        nmol_h[e * NUM_SPECIES + i] = ecomp[i * NUM_ELEMENTS + e] / mwt[i];
      }
    }

    // Fuel blend: the element content of a cell is decomposed into K + 1
    // source materials, the K pure fuel components and the oxidizer stream,
    //   n_e = sum_m A(e,m) c_m,
    // with A(e,m) the element moles per unit mass of material m. c_m is then
    // the local mass fraction of material that originated from source m. The
    // system is solved in the least-squares sense, c = (A^T A)^{-1} A^T n, so
    // that elements carried by none of the sources (or redundant ones such as
    // Ar in air) do no harm. It is only solvable when the columns of A are
    // linearly independent, which is checked here once.
    const int nSrc = fuelBlend ? nFuel + 1 : 0;
    Vector<Real> Amat_h(NUM_ELEMENTS * std::max(nSrc, 1), 0.0); // A(e,m)
    Vector<Real> Pmat_h(std::max(nSrc, 1) * NUM_ELEMENTS, 0.0); // P(m,e)
    Vector<Real> invW_h(std::max(nFuel, 1), 0.0);
    if (fuelBlend) {
      Vector<std::string> srcNames(nSrc);
      for (int m = 0; m < nSrc; ++m) {
        srcNames[m] = (m < nFuel) ? fuelNames[m] : std::string("oxidizer");
        for (int e = 0; e < NUM_ELEMENTS; ++e) {
          Real a = 0.0;
          if (m < nFuel) {
            a = nmol_h[e * NUM_SPECIES + fuelIdx[m]];
          } else {
            for (int i = 0; i < NUM_SPECIES; ++i) {
              a += nmol_h[e * NUM_SPECIES + i] * YO[i];
            }
          }
          Amat_h[e * nSrc + m] = a;
        }
      }
      for (int f = 0; f < nFuel; ++f) {
        invW_h[f] = 1.0 / mwt[fuelIdx[f]];
      }

      // Rank check by modified Gram-Schmidt on the normalised columns: a column
      // that is (nearly) a combination of the ones before it leaves almost
      // nothing behind once those are projected out.
      {
        Vector<Vector<Real>> q;
        for (int m = 0; m < nSrc; ++m) {
          Vector<Real> v(NUM_ELEMENTS);
          Real nrm = 0.0;
          for (int e = 0; e < NUM_ELEMENTS; ++e) {
            v[e] = Amat_h[e * nSrc + m];
            nrm += v[e] * v[e];
          }
          nrm = std::sqrt(nrm);
          if (nrm <= 0.0) {
            amrex::Abort("fuelBlend: source " + srcNames[m] +
                         " carries no element of the mechanism");
          }
          for (auto& x : v) {
            x /= nrm;
          }
          for (const auto& u : q) {
            Real d = 0.0;
            for (int e = 0; e < NUM_ELEMENTS; ++e) {
              d += u[e] * v[e];
            }
            for (int e = 0; e < NUM_ELEMENTS; ++e) {
              v[e] -= d * u[e];
            }
          }
          Real rem = 0.0;
          for (int e = 0; e < NUM_ELEMENTS; ++e) {
            rem += v[e] * v[e];
          }
          rem = std::sqrt(rem);
          if (rem < 1.0e-8) {
            std::string prev;
            for (int g = 0; g < m; ++g) {
              prev += (g ? ", " : "") + srcNames[g];
            }
            amrex::Abort(
              "fuelBlend: the element composition of " + srcNames[m] +
              " is a combination of that of " + prev +
              ", so the sources cannot be told apart from the element mass "
              "fractions. Remove or merge fuel components.");
          }
          for (auto& x : v) {
            x /= rem;
          }
          q.push_back(v);
        }
      }

      // P = (A^T A)^{-1} A^T, inverting the small Gram matrix by Gauss-Jordan
      // elimination with partial pivoting.
      Vector<Real> G(nSrc * nSrc, 0.0), Ginv(nSrc * nSrc, 0.0);
      for (int a = 0; a < nSrc; ++a) {
        Ginv[a * nSrc + a] = 1.0;
        for (int b = 0; b < nSrc; ++b) {
          for (int e = 0; e < NUM_ELEMENTS; ++e) {
            G[a * nSrc + b] += Amat_h[e * nSrc + a] * Amat_h[e * nSrc + b];
          }
        }
      }
      for (int col = 0; col < nSrc; ++col) {
        int piv = col;
        for (int r = col + 1; r < nSrc; ++r) {
          if (std::abs(G[r * nSrc + col]) > std::abs(G[piv * nSrc + col])) {
            piv = r;
          }
        }
        for (int c = 0; c < nSrc; ++c) {
          std::swap(G[col * nSrc + c], G[piv * nSrc + c]);
          std::swap(Ginv[col * nSrc + c], Ginv[piv * nSrc + c]);
        }
        const Real d = G[col * nSrc + col];
        for (int c = 0; c < nSrc; ++c) {
          G[col * nSrc + c] /= d;
          Ginv[col * nSrc + c] /= d;
        }
        for (int r = 0; r < nSrc; ++r) {
          if (r == col) {
            continue;
          }
          const Real fct = G[r * nSrc + col];
          for (int c = 0; c < nSrc; ++c) {
            G[r * nSrc + c] -= fct * G[col * nSrc + c];
            Ginv[r * nSrc + c] -= fct * Ginv[col * nSrc + c];
          }
        }
      }
      for (int m = 0; m < nSrc; ++m) {
        for (int e = 0; e < NUM_ELEMENTS; ++e) {
          Real p = 0.0;
          for (int b = 0; b < nSrc; ++b) {
            p += Ginv[m * nSrc + b] * Amat_h[e * nSrc + b];
          }
          Pmat_h[m * NUM_ELEMENTS + e] = p;
        }
      }
      Print() << "Fuel blend decomposition into: ";
      for (int m = 0; m < nSrc; ++m) {
        Print() << srcNames[m] << (m + 1 < nSrc ? ", " : "\n");
      }
    }

    // The tables go to the device as plain arrays; they are too large to be
    // captured by value in the kernel on every backend.
    Gpu::DeviceVector<Real> nmol_d(nmol_h.size());
    Gpu::DeviceVector<Real> Amat_d(Amat_h.size());
    Gpu::DeviceVector<Real> Pmat_d(Pmat_h.size());
    Gpu::DeviceVector<Real> invW_d(invW_h.size());
    Gpu::copyAsync(Gpu::hostToDevice, nmol_h.begin(), nmol_h.end(),
                   nmol_d.begin());
    Gpu::copyAsync(Gpu::hostToDevice, Amat_h.begin(), Amat_h.end(),
                   Amat_d.begin());
    Gpu::copyAsync(Gpu::hostToDevice, Pmat_h.begin(), Pmat_h.end(),
                   Pmat_d.begin());
    Gpu::copyAsync(Gpu::hostToDevice, invW_h.begin(), invW_h.end(),
                   invW_d.begin());
    Gpu::streamSynchronize();
    const Real* nmol_p = nmol_d.data();
    const Real* Amat_p = Amat_d.data();
    const Real* Pmat_p = Pmat_d.data();
    const Real* invW_p = invW_d.data();

    for (int lev = 0; lev < Nlev; ++lev) {
      const BoxArray ba = amrData.boxArray(lev);
      const DistributionMapping dm(ba);
      MultiFab indata(ba, dm, nCompIn, nGrow);
      outdata[lev].define(ba, dm, nCompOut, nGrow);

      Print() << "Reading data for level " << lev << std::endl;
      amrData.FillVar(indata, lev, inNames, destFillComps);
      geoms[lev] = Geometry(
        amrData.ProbDomain()[lev], &rb, amrData.CoordSys(), &(is_per[0]));
      Print() << "Data has been read for level " << lev << std::endl;
      auto in_ma = indata.const_arrays();
      auto out_ma = outdata[lev].arrays();
      const int doElem = elementMassFracs;
      const int doPhi = equivRatio;
      const int doBlend = fuelBlend;
      const int doElemMoles = needElemMoles;
      amrex::ParallelFor(
        outdata[lev],
        [=] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
          Real Zloc = 0.0;
          for (int n = 0; n < NUM_SPECIES; ++n) {
            Zloc += in_ma[box_no](i, j, k, n) * spec_Bilger_fact[n];
          }
          out_ma[box_no](i, j, k, idZlocal) = (Zloc - Zox) * denom_inv;

          if (doElem) {
            for (int e = 0; e < NUM_ELEMENTS; ++e) {
              Real Ze = 0.0;
              for (int n = 0; n < NUM_SPECIES; ++n) {
                Ze += w_elem(e, n) * in_ma[box_no](i, j, k, n);
              }
              out_ma[box_no](i, j, k, idElemOut + e) = Ze;
            }
          }

          if (doElemMoles) {
            Real nel[NUM_ELEMENTS];
            for (int e = 0; e < NUM_ELEMENTS; ++e) {
              nel[e] = 0.0;
              for (int n = 0; n < NUM_SPECIES; ++n) {
                nel[e] += nmol_p[e * NUM_SPECIES + n] * in_ma[box_no](i, j, k, n);
              }
            }

            if (doPhi) {
              // phi = (2 n_C + n_H / 2) / n_O: the oxygen atoms needed to
              // turn all C into CO2 and all H into H2O, over those present.
              // N is taken to end up as N2 and so needs none.
              const Real need =
                (iC >= 0 ? 2.0 * nel[iC] : 0.0) + (iH >= 0 ? 0.5 * nel[iH] : 0.0);
              const Real have = nel[iO];
              out_ma[box_no](i, j, k, idPhiOut) =
                (need < phiMax * have) ? need / have : phiMax;
            }

            if (doBlend) {
              Real c[maxBlend + 1];
              Real Zfuel = 0.0;
              for (int m = 0; m < nSrc; ++m) {
                c[m] = 0.0;
                for (int e = 0; e < NUM_ELEMENTS; ++e) {
                  c[m] += Pmat_p[m * NUM_ELEMENTS + e] * nel[e];
                }
                out_ma[box_no](i, j, k, idBlendOut + m) = c[m];
                if (m < nFuel) {
                  Zfuel += c[m];
                }
              }
              Real xsum = 0.0;
              for (int f = 0; f < nFuel; ++f) {
                xsum += amrex::max(c[f], 0.0) * invW_p[f];
              }
              const bool masked = (Zfuel < blendZmin) || (xsum <= 0.0);
              for (int f = 0; f < nFuel; ++f) {
                out_ma[box_no](i, j, k, idBlendOut + nSrc + f) =
                  masked ? blendFill
                         : amrex::max(c[f], 0.0) * invW_p[f] / xsum;
              }
              // Relative element-space residual of the decomposition: zero
              // when the cell is an exact mix of the sources, non-zero where
              // differential diffusion has separated elements that the sources
              // tie together (e.g. N from O in air).
              Real r2 = 0.0, n2 = 0.0;
              for (int e = 0; e < NUM_ELEMENTS; ++e) {
                Real fit = 0.0;
                for (int m = 0; m < nSrc; ++m) {
                  fit += Amat_p[e * nSrc + m] * c[m];
                }
                r2 += (nel[e] - fit) * (nel[e] - fit);
                n2 += nel[e] * nel[e];
              }
              out_ma[box_no](i, j, k, idBlendOut + nSrc + nFuel) =
                (n2 > 0.0) ? std::sqrt(r2 / n2) : 0.0;
            }
          }
        });

      // Copy auxiliary variables unchanged from the input to the output
      for (int ivar = 0; ivar < nAuxVar; ++ivar) {
        MultiFab::Copy(
          outdata[lev], indata, idAuxLocal + ivar, idAuxOut + ivar, 1, nGrow);
      }

      Print() << "Derive finished for level " << lev << std::endl;
    }

    std::string outfile(getFileRoot(plotFileName) + outsuffix);

    // Cap the number of plotfile data files via the n_files option (AMReX)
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
