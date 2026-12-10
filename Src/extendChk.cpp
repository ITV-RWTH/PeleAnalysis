#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <regex>
#include <set>
#include <sstream>

#include "AMReX_ParmParse.H"
#include "AMReX_ParallelDescriptor.H"
#include "AMReX_MultiFab.H"
#include "AMReX_VisMF.H"
#include "AMReX_Geometry.H"
#include "AMReX_Utility.H"

#if AMREX_SPACEDIM != 2
#error \
  "extendChk supports 2D builds only (see Docs/source/analysis/extendChk.rst). Build with DIM=2."
#endif

#if defined(AMREX_USE_EB)
#error \
  "extendChk does not support embedded boundaries (see Docs/source/analysis/extendChk.rst). Build with USE_EB=FALSE."
#endif

#if defined(AMREX_USE_OMP)
#error \
  "extendChk does not support OpenMP builds (see the parallel-support table in Docs/source/index.rst). Build with USE_OMP=FALSE."
#endif

#if defined(AMREX_USE_GPU)
#error \
  "extendChk does not support GPU builds (see the parallel-support table in Docs/source/index.rst). Build with USE_CUDA, USE_HIP and USE_SYCL set to FALSE."
#endif

using namespace amrex;
namespace fs = std::filesystem;

// Extend the domain of a PeleLMeX checkpoint in one direction, at its lower or
// upper side. Every MultiFab of every level (state, gradp, p, aux, divU, I_R,
// ...) keeps its data in the original domain. The added cells are filled
//   - mode = extrude:   with the value of the boundary cell (cell-centred) or
//                       boundary node (nodal) of the same column, or
//   - mode = duplicate: with a periodic copy of the original domain.
// With extrude, boxes of finer levels that touch the extended side are
// extended to the new boundary, so the hierarchy stays nested; the first
// regrid after the restart removes the refinement that is not needed. With
// duplicate, the boxes of every level are duplicated with the data. The
// checkpoint Header gets the new domain coordinates and BoxArrays; all other
// Header lines and all other files are copied unchanged.

static void
print_usage(int, char* argv[])
{
  std::cerr
    << "Usage:\n"
    << "  " << argv[0]
    << " infile=CHK outfile=CHK_EXT (new_length=L | add_fraction=F) "
       "[OPTIONS]\n\n"

    << "Required arguments:\n"
    << "  infile=DIR         PeleLMeX checkpoint to extend\n"
    << "  outfile=DIR        Extended checkpoint (must differ from infile)\n"
    << "  new_length=L       New domain length in direction dir, or\n"
    << "  add_fraction=F     fraction of the current length to add.\n"
    << "                     Rounded up to a multiple of blocking_factor\n"
    << "                     level-0 cells.\n\n"

    << "Options:\n"
    << "  dir=INT            Direction to extend (DEF: AMREX_SPACEDIM-1)\n"
    << "  side=lo|hi         Side of the domain to extend (DEF: hi)\n"
    << "  mode=extrude|duplicate  Fill the new cells with the boundary\n"
    << "                     values or a periodic copy (DEF: extrude)\n"
    << "  ref_ratio=INT ...  Refinement ratio between levels, one value or "
       "one\n"
    << "                     per level (DEF: 2)\n"
    << "  blocking_factor=INT  Level-0 cells added are a multiple of this\n"
    << "                     (DEF: 8)\n"
    << "  max_grid_size=INT  Max size of the added boxes (DEF: 32)\n"
    << "  is_per=INT ...     Periodicity per direction, used to fill ghost\n"
    << "                     cells (DEF: 0 ...)\n"
    << "  verbose=1          Print progress information\n"
    << "  -h, --help         Show this help message\n\n"
    << "Visit PeleAnalysis/Src/InputsSamples for examples or refer to "
    << "the documentation.\n";

  std::exit(1);
}

// Parsed checkpoint Header: the lines before prob_lo, prob_lo, prob_hi, the
// BoxArray of each level and everything after them (kept verbatim).
struct ChkHeader
{
  std::vector<std::string> head; // title, finest level, step, time, dt, ...
  int finest_level = 0;
  std::array<Real, AMREX_SPACEDIM> prob_lo{};
  std::array<Real, AMREX_SPACEDIM> prob_hi{};
  Vector<BoxArray> grids;
  std::string tail;
};

static bool
isRealTuple(const std::string& line, int n)
{
  std::istringstream ls(line);
  int count = 0;
  double v;
  while (ls >> v) {
    ++count;
  }
  return count == n && ls.eof();
}

static ChkHeader
readChkHeader(const std::string& file)
{
  Vector<char> buf;
  ParallelDescriptor::ReadAndBcastFile(file, buf);
  std::istringstream is(std::string(buf.dataPtr()));

  ChkHeader h;
  std::string line;
  // Lines up to prob_hi: prob_lo and prob_hi are the first two consecutive
  // lines with AMREX_SPACEDIM reals each (with or without the EB level line)
  std::vector<std::string> lines;
  while (std::getline(is, line)) {
    lines.push_back(line);
    const std::size_t n = lines.size();
    if (
      n >= 4 && AMREX_SPACEDIM > 1 &&
      isRealTuple(lines[n - 2], AMREX_SPACEDIM) &&
      isRealTuple(lines[n - 1], AMREX_SPACEDIM)) {
      break;
    }
  }
  if (lines.size() < 4 || !isRealTuple(lines.back(), AMREX_SPACEDIM)) {
    Abort("Could not parse checkpoint header " + file);
  }
  {
    std::istringstream llo(lines[lines.size() - 2]);
    std::istringstream lhi(lines[lines.size() - 1]);
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      llo >> h.prob_lo[d];
      lhi >> h.prob_hi[d];
    }
  }
  h.head.assign(lines.begin(), lines.end() - 2);
  // title, finest level, step, time, dt, dt_prev; checkpoints of EB builds
  // have an additional line (finest level of the EB generation)
  if (h.head.size() != 6) {
    Abort(
      "Unexpected checkpoint header " + file +
      " (a checkpoint of a build with embedded boundaries?); extendChk "
      "supports checkpoints of non-EB builds only");
  }
  h.finest_level = std::stoi(h.head.at(1));
  h.grids.resize(h.finest_level + 1);
  for (int lev = 0; lev <= h.finest_level; ++lev) {
    h.grids[lev].readFrom(is);
    std::getline(is, line); // rest of the line after the BoxArray
  }
  h.tail.assign(
    std::istreambuf_iterator<char>(is), std::istreambuf_iterator<char>());
  return h;
}

static void
writeChkHeader(const std::string& file, const ChkHeader& h)
{
  if (!ParallelDescriptor::IOProcessor()) {
    return;
  }
  std::ofstream os(file);
  os << std::setprecision(17);
  for (const auto& l : h.head) {
    os << l << "\n";
  }
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    os << h.prob_lo[d] << " ";
  }
  os << "\n";
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    os << h.prob_hi[d] << " ";
  }
  os << "\n";
  for (const auto& ba : h.grids) {
    ba.writeOn(os);
    os << "\n";
  }
  os << h.tail;
  if (!os) {
    Abort("Could not write " + file);
  }
}

// Geometry of the extension on one level, in the index space of the extended
// domain (the old data are shifted by nadd for side = lo).
struct LevelExt
{
  Box newDom;   // extended domain (cell-centred)
  int olo = 0;  // first cell of the original domain in dir
  int ohi = 0;  // last cell of the original domain in dir
  int nold = 0; // cells of the original domain in dir
  int nadd = 0; // cells added in dir
};

struct ExtOptions
{
  int dir = AMREX_SPACEDIM - 1;
  bool hi = true;
  bool duplicate = false;
  int max_grid_size = 32;
};

// Grids of the extended level from the (already shifted) original grids.
static BoxArray
extendBoxArray(const BoxArray& ba, const LevelExt& L, const ExtOptions& o)
{
  const int d = o.dir;
  BoxList bl(ba.boxList());
  if (o.duplicate) {
    // Periodic copies of every box, cropped to the new domain
    const int ncopy = (L.nadd + L.nold - 1) / L.nold;
    for (int k = 1; k <= ncopy; ++k) {
      const int s = o.hi ? k * L.nold : -k * L.nold;
      for (int i = 0; i < ba.size(); ++i) {
        Box b = amrex::shift(ba[i], d, s) & L.newDom;
        if (b.ok()) {
          bl.push_back(b);
        }
      }
    }
  } else {
    // Boxes touching the extended side reach out to the new boundary
    for (int i = 0; i < ba.size(); ++i) {
      const Box& b = ba[i];
      Box ext = b;
      if (o.hi && b.bigEnd(d) == L.ohi) {
        ext.setSmall(d, L.ohi + 1);
        ext.setBig(d, L.newDom.bigEnd(d));
      } else if (!o.hi && b.smallEnd(d) == L.olo) {
        ext.setSmall(d, L.newDom.smallEnd(d));
        ext.setBig(d, L.olo - 1);
      } else {
        continue;
      }
      BoxList part(ext);
      part.maxSize(o.max_grid_size);
      bl.join(part);
    }
  }
  return BoxArray(bl);
}

// Extend one MultiFab (whose BoxArray is already shifted into the extended
// index space) onto the cell-centred grids newCC.
static MultiFab
extendMultiFab(
  MultiFab& old,
  const BoxArray& newCC,
  const Geometry& newGeom,
  const LevelExt& L,
  const ExtOptions& o)
{
  const int d = o.dir;
  const IndexType ixt = old.ixType();
  const BoxArray newBA = amrex::convert(newCC, ixt);
  DistributionMapping dm(newBA);
  const int ncomp = old.nComp();
  MultiFab mf(newBA, dm, ncomp, old.nGrowVect());
  mf.setVal(0.0);

  if (o.duplicate) {
    // Shifted copies first, the original last: on nodal data the shared
    // boundary nodes keep their original values
    const int ncopy = (L.nadd + L.nold - 1) / L.nold;
    for (int k = ncopy; k >= 1; --k) {
      IntVect sv(0);
      sv[d] = o.hi ? k * L.nold : -k * L.nold;
      old.shift(sv);
      mf.ParallelCopy(old, 0, 0, ncomp);
      old.shift(-sv);
    }
    mf.ParallelCopy(old, 0, 0, ncomp);
  } else {
    mf.ParallelCopy(old, 0, 0, ncomp);

    // Row that is extruded: boundary cell (cell-centred) or boundary node
    // (nodal) of the original domain on the extended side
    const int jsrc = o.hi ? L.ohi + (ixt.nodeCentered(d) ? 1 : 0) : L.olo;
    auto isNew = [&](int j) { return o.hi ? (j > jsrc) : (j < jsrc); };

    // One strip box per box of mf (same DistributionMapping) holding the
    // source row over the tangential extent of the box
    BoxList sl(ixt);
    for (int i = 0; i < newBA.size(); ++i) {
      Box s = newBA[i];
      s.setSmall(d, jsrc);
      s.setBig(d, jsrc);
      sl.push_back(s);
    }
    MultiFab strip(BoxArray(sl), dm, ncomp, 0);
    strip.setVal(0.0);
    strip.ParallelCopy(old, 0, 0, ncomp);

    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
      const Box& vb = mfi.validbox();
      auto const& a = mf.array(mfi);
      auto const& s = strip.const_array(mfi);
      amrex::LoopOnCpu(vb, ncomp, [&](int i, int j, int k, int n) noexcept {
        IntVect iv(AMREX_D_DECL(i, j, k));
        if (isNew(iv[d])) {
          IntVect sv = iv;
          sv[d] = jsrc;
          a(iv, n) = s(sv, n);
        }
      });
    }
  }

  // Ghost cells: neighbouring boxes and periodic images, then the nearest
  // cell inside the domain for ghost cells outside non-periodic boundaries
  if (mf.nGrowVect().max() > 0) {
    mf.FillBoundary(newGeom.periodicity());
    const Box dom = amrex::convert(newGeom.Domain(), ixt);
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
      auto const& a = mf.array(mfi);
      amrex::LoopOnCpu(
        mfi.fabbox(), ncomp, [&](int i, int j, int k, int n) noexcept {
          IntVect iv(AMREX_D_DECL(i, j, k));
          IntVect src = iv;
          bool outside = false;
          for (int dd = 0; dd < AMREX_SPACEDIM; ++dd) {
            if (newGeom.isPeriodic(dd)) {
              continue;
            }
            if (iv[dd] < dom.smallEnd(dd) || iv[dd] > dom.bigEnd(dd)) {
              src[dd] = std::clamp(iv[dd], dom.smallEnd(dd), dom.bigEnd(dd));
              outside = true;
            }
          }
          if (outside) {
            a(iv, n) = a(src, n);
          }
        });
    }
  }
  return mf;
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
    int verbose = 0;
    pp.query("verbose", verbose);

    // ------------------------------------------------------------------
    // Options
    // ------------------------------------------------------------------
    std::string infile, outfile;
    pp.get("infile", infile);
    pp.get("outfile", outfile);
    while (infile.size() > 1 && infile.back() == '/') {
      infile.pop_back();
    }
    while (outfile.size() > 1 && outfile.back() == '/') {
      outfile.pop_back();
    }
    if (
      !fs::is_directory(infile) || !fs::exists(fs::path(infile) / "Header") ||
      !fs::is_directory(fs::path(infile) / "Level_0")) {
      Abort("infile " + infile + " is not a checkpoint directory");
    }
    if (
      fs::exists(outfile) &&
      fs::equivalent(fs::path(infile), fs::path(outfile))) {
      Abort("outfile must differ from infile");
    }

    ExtOptions o;
    pp.query("dir", o.dir);
    if (o.dir < 0 || o.dir >= AMREX_SPACEDIM) {
      Abort("dir must be between 0 and AMREX_SPACEDIM-1");
    }
    std::string side = "hi";
    pp.query("side", side);
    if (side != "lo" && side != "hi") {
      Abort("side must be lo or hi");
    }
    o.hi = (side == "hi");
    std::string mode = "extrude";
    pp.query("mode", mode);
    if (mode != "extrude" && mode != "duplicate") {
      Abort("mode must be extrude or duplicate");
    }
    o.duplicate = (mode == "duplicate");

    const bool hasLength = pp.contains("new_length");
    const bool hasFraction = pp.contains("add_fraction");
    if (hasLength == hasFraction) {
      Abort("Give exactly one of new_length and add_fraction");
    }
    Real new_length = 0.0, add_fraction = 0.0;
    if (hasLength) {
      pp.get("new_length", new_length);
    } else {
      pp.get("add_fraction", add_fraction);
      if (add_fraction <= 0.0) {
        Abort("add_fraction must be positive");
      }
    }

    int blocking_factor = 8;
    pp.query("blocking_factor", blocking_factor);
    pp.query("max_grid_size", o.max_grid_size);
    if (blocking_factor < 1 || o.max_grid_size < blocking_factor) {
      Abort("need 1 <= blocking_factor <= max_grid_size");
    }
    Vector<int> is_per(AMREX_SPACEDIM, 0);
    pp.queryarr("is_per", is_per, 0, AMREX_SPACEDIM);

    // ------------------------------------------------------------------
    // Header, level domains and size of the extension
    // ------------------------------------------------------------------
    ChkHeader hdr = readChkHeader(infile + "/Header");
    const int nlev = hdr.finest_level + 1;

    Vector<int> rr(std::max(nlev - 1, 1), 2);
    const int nrr = pp.countval("ref_ratio");
    if (nrr == 1) {
      int r = 2;
      pp.get("ref_ratio", r);
      std::fill(rr.begin(), rr.end(), r);
    } else if (nrr > 1) {
      if (nrr < nlev - 1) {
        Abort("ref_ratio needs one value or one per level");
      }
      pp.getarr("ref_ratio", rr, 0, nlev - 1);
    }

    const int d = o.dir;
    const Box dom0 = hdr.grids[0].minimalBox();
    if (hdr.grids[0].numPts() != dom0.numPts()) {
      Abort("Level 0 of " + infile + " does not cover a rectangular domain");
    }
    if (dom0.smallEnd() != IntVect::TheZeroVector()) {
      Abort("Level 0 domain does not start at index 0");
    }
    const int n_old = dom0.length(d);
    const Real len_old = hdr.prob_hi[d] - hdr.prob_lo[d];
    const Real dx0 = len_old / static_cast<Real>(n_old);
    const Real len_req =
      hasLength ? new_length : len_old * (1.0 + add_fraction);
    if (len_req <= len_old * (1.0 + 1.0e-12)) {
      Abort("The requested size does not extend the domain");
    }
    int n_add =
      static_cast<int>(std::ceil((len_req - len_old) / dx0 * (1.0 - 1.0e-12)));
    n_add = ((n_add + blocking_factor - 1) / blocking_factor) * blocking_factor;
    const int n_new = n_old + n_add;

    Vector<LevelExt> L(nlev);
    {
      int r = 1;
      for (int lev = 0; lev < nlev; ++lev) {
        if (lev > 0) {
          r *= rr[lev - 1];
        }
        L[lev].nold = n_old * r;
        L[lev].nadd = n_add * r;
        L[lev].newDom = amrex::refine(dom0, r);
        L[lev].newDom.setBig(d, n_new * r - 1);
        L[lev].olo = o.hi ? 0 : L[lev].nadd;
        L[lev].ohi = L[lev].olo + L[lev].nold - 1;
        const Box oldDom = amrex::refine(dom0, r);
        if (!oldDom.contains(hdr.grids[lev].minimalBox())) {
          Abort(
            "Level " + std::to_string(lev) +
            " lies outside the domain implied by ref_ratio; check ref_ratio");
        }
      }
    }

    ChkHeader out = hdr;
    if (o.hi) {
      out.prob_hi[d] = hdr.prob_lo[d] + n_new * dx0;
    } else {
      out.prob_lo[d] = hdr.prob_hi[d] - n_new * dx0;
    }
    RealBox newRB(out.prob_lo.data(), out.prob_hi.data());

    // New level grids
    for (int lev = 0; lev < nlev; ++lev) {
      BoxArray ba = hdr.grids[lev];
      if (!o.hi) {
        ba.shift(d, L[lev].nadd);
      }
      out.grids[lev] = extendBoxArray(ba, L[lev], o);
      if (verbose) {
        Print() << "Level " << lev << ": " << hdr.grids[lev].size() << " -> "
                << out.grids[lev].size() << " boxes, domain " << L[lev].newDom
                << "\n";
      }
    }
    for (int lev = 1; lev < nlev; ++lev) {
      const BoxArray crse = amrex::coarsen(out.grids[lev], rr[lev - 1]);
      if (!out.grids[lev - 1].contains(crse)) {
        Abort(
          "Level " + std::to_string(lev) +
          " is not contained in the level below after the extension");
      }
    }

    // ------------------------------------------------------------------
    // Output tree: copy everything that is not level MultiFab data
    // ------------------------------------------------------------------
    static const std::regex level_re(R"(Level_(\d+))");
    std::vector<std::pair<int, std::string>> mfNames; // level, name
    std::vector<fs::path> copyEntries;
    for (const auto& e : fs::directory_iterator(infile)) {
      const std::string name = e.path().filename().string();
      std::smatch m;
      if (e.is_directory() && std::regex_match(name, m, level_re)) {
        const int lev = std::stoi(m[1]);
        std::set<std::string> mfs;
        for (const auto& le : fs::directory_iterator(e.path())) {
          const std::string ln = le.path().filename().string();
          if (
            le.is_regular_file() && ln.size() > 2 &&
            ln.compare(ln.size() - 2, 2, "_H") == 0) {
            mfs.insert(ln.substr(0, ln.size() - 2));
          }
        }
        for (const auto& le : fs::directory_iterator(e.path())) {
          const std::string ln = le.path().filename().string();
          bool isMF = false;
          for (const auto& mf : mfs) {
            if (ln == mf + "_H" || ln.rfind(mf + "_D_", 0) == 0) {
              isMF = true;
            }
          }
          if (!isMF) {
            copyEntries.push_back(fs::path(name) / ln);
          }
        }
        if (lev < nlev) {
          for (const auto& mf : mfs) {
            mfNames.emplace_back(lev, mf);
          }
        }
      } else if (name != "Header") {
        copyEntries.push_back(fs::path(name));
      }
    }
    std::sort(mfNames.begin(), mfNames.end());

    UtilCreateCleanDirectory(outfile, true);
    if (ParallelDescriptor::IOProcessor()) {
      for (int lev = 0; lev < nlev; ++lev) {
        fs::create_directories(
          fs::path(outfile) / ("Level_" + std::to_string(lev)));
      }
      for (const auto& rel : copyEntries) {
        fs::create_directories((fs::path(outfile) / rel).parent_path());
        fs::copy(
          fs::path(infile) / rel, fs::path(outfile) / rel,
          fs::copy_options::recursive | fs::copy_options::copy_symlinks);
      }
    }
    ParallelDescriptor::Barrier();

    // ------------------------------------------------------------------
    // Extend every MultiFab
    // ------------------------------------------------------------------
    Array<int, AMREX_SPACEDIM> per{
      AMREX_D_DECL(is_per[0], is_per[1], is_per[2])};
    for (const auto& [lev, name] : mfNames) {
      const std::string rel = "Level_" + std::to_string(lev) + "/" + name;
      MultiFab old;
      VisMF::Read(old, infile + "/" + rel);
      const BoxArray oldCC =
        amrex::convert(old.boxArray(), IndexType::TheCellType());
      if (!o.hi) {
        IntVect sv(0);
        sv[d] = L[lev].nadd;
        old.shift(sv);
      }

      // MultiFabs on the level grids use the new level grids; any other
      // BoxArray is extended on its own
      BoxArray newCC;
      if (oldCC == hdr.grids[lev]) {
        newCC = out.grids[lev];
      } else {
        BoxArray ba = oldCC;
        if (!o.hi) {
          ba.shift(d, L[lev].nadd);
        }
        newCC = extendBoxArray(ba, L[lev], o);
      }

      Geometry geom(L[lev].newDom, newRB, 0, per);
      MultiFab mf = extendMultiFab(old, newCC, geom, L[lev], o);
      VisMF::Write(mf, outfile + "/" + rel);
      if (verbose) {
        Print() << "Extended " << rel << ": " << old.boxArray().size() << " -> "
                << mf.boxArray().size() << " boxes, " << mf.nComp()
                << " comps, " << mf.nGrowVect() << " ghost cells"
                << (mf.ixType().cellCentered() ? "" : ", nodal") << "\n";
      }
    }

    writeChkHeader(outfile + "/Header", out);

    Print() << "Wrote " << outfile << ": direction " << d << ", side " << side
            << ", mode " << mode << ", " << n_old << " -> " << n_new
            << " level-0 cells.\nRestart PeleLMeX with:\n  amr.n_cell =";
    for (int dd = 0; dd < AMREX_SPACEDIM; ++dd) {
      Print() << " " << L[0].newDom.length(dd);
    }
    Print() << "\n  geometry.prob_lo =";
    for (int dd = 0; dd < AMREX_SPACEDIM; ++dd) {
      Print() << " " << std::setprecision(17) << out.prob_lo[dd];
    }
    Print() << "\n  geometry.prob_hi =";
    for (int dd = 0; dd < AMREX_SPACEDIM; ++dd) {
      Print() << " " << std::setprecision(17) << out.prob_hi[dd];
    }
    Print() << "\n";
  }
  Finalize();
  return 0;
}
