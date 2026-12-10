#include <AMReX_MLMG.H>
#include <AMReX_MLPoisson.H>
#include <AMReX_MLABecLaplacian.H>
#include <analysis_util.H>
#include <AMReX_ParmParse.H>

namespace analysis_util {

void
face_gradient(
  const amrex::Vector<amrex::MultiFab>&                        a_mf,
  const amrex::Vector<amrex::Geometry>&                        geoms,
  const int                                                    comp,
  const amrex::IntVect&                                        odd,
  amrex::Vector<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>>& grad_fc)
{
  // Need the data in to have at least one grow cell
  AMREX_ALWAYS_ASSERT(a_mf[0].nGrowVect() > amrex::IntVect(0));

  const int nlev = static_cast<int>(a_mf.size());
  amrex::Vector<amrex::BoxArray>          grids(nlev);
  amrex::Vector<amrex::DistributionMapping> dmap(nlev);
  for (int lev = 0; lev < nlev; ++lev) {
    grids[lev] = a_mf[lev].boxArray();
    dmap[lev]  = a_mf[lev].DistributionMap();
  }

  amrex::LPInfo info;
  info.setAgglomeration(1);
  info.setConsolidation(1);
  info.setMetricTerm(false);
  info.setMaxCoarseningLevel(0);

  amrex::ParmParse pp;
  amrex::Vector<int> sym_dir(AMREX_SPACEDIM, 0);
  pp.queryarr("sym_dir", sym_dir, 0, AMREX_SPACEDIM);

  const amrex::IntVect periodicity = geoms[0].periodicity().intVect();
  amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM> lo_bc;
  amrex::Array<amrex::LinOpBCType, AMREX_SPACEDIM> hi_bc;
  for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
    if (periodicity[idim] == 1) {
      lo_bc[idim] = hi_bc[idim] = amrex::LinOpBCType::Periodic;
    } else if (sym_dir[idim] == 1 && odd[idim] == 1) {
      // Flips sign at the symmetry plane: odd, zero on the plane
      lo_bc[idim] = hi_bc[idim] = amrex::LinOpBCType::reflect_odd;
    } else {
      // Mirrored without sign change (or no symmetry plane): zero gradient
      lo_bc[idim] = hi_bc[idim] = amrex::LinOpBCType::Neumann;
    }
  }
  amrex::MLPoisson poisson({geoms}, {grids}, {dmap}, info);
  poisson.setMaxOrder(4);
  poisson.setDomainBC(lo_bc, hi_bc);

  constexpr int nGrowGrad = 1;
  grad_fc.resize(nlev);
  amrex::Vector<std::unique_ptr<amrex::MultiFab>> phi(nlev);
  amrex::Vector<amrex::MultiFab>                  lap;
  lap.reserve(nlev);
  for (int lev = 0; lev < nlev; ++lev) {
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      grad_fc[lev][idim] = amrex::MultiFab(
        amrex::convert(grids[lev], amrex::IntVect::TheDimensionVector(idim)),
        dmap[lev], 1, nGrowGrad);
    }
    phi[lev] =
      std::make_unique<amrex::MultiFab>(a_mf[lev], amrex::make_alias, comp, 1);
    poisson.setLevelBC(lev, phi[lev].get());
    lap.emplace_back(grids[lev], dmap[lev], 1, 1);
  }

  // Need to apply the operator to ensure CF consistency with composite solve
  amrex::MLMG mlmg(poisson);
  mlmg.apply(GetVecOfPtrs(lap), GetVecOfPtrs(phi));
  mlmg.getFluxes(
    GetVecOfArrOfPtrs(grad_fc), GetVecOfPtrs(phi),
    amrex::MLMG::Location::FaceCenter);
  for (int lev = 0; lev < nlev; ++lev) {
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
      // The MLPoisson flux is -grad(phi)
      grad_fc[lev][idim].mult(-1.0, 0, 1, 0);
    }
  }
}

void
gradient(
  const amrex::Vector<amrex::MultiFab>& a_mf,
  const amrex::Vector<amrex::Geometry>& geoms,
  const int                             scomp,
  const int                             ncomp,
  amrex::Vector<amrex::MultiFab>&       grad_mf,
  const amrex::Vector<amrex::IntVect>*  odd_dirs)
{
  // Need AMREX_SPACEDIM components of gradients
  AMREX_ALWAYS_ASSERT(grad_mf[0].nComp() == AMREX_SPACEDIM * ncomp);
  // One parity mask per differentiated component
  AMREX_ALWAYS_ASSERT(
    odd_dirs == nullptr || static_cast<int>(odd_dirs->size()) == ncomp);

  // Without odd_dirs, the ParmParse odd_dir applies to all ncomp fields
  amrex::ParmParse pp;
  amrex::Vector<int> odd_dir(AMREX_SPACEDIM, 0);
  pp.queryarr("odd_dir", odd_dir, 0, AMREX_SPACEDIM);
  amrex::IntVect odd_default(0);
  for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
    odd_default[idim] = odd_dir[idim];
  }

  const int nlev = static_cast<int>(a_mf.size());
  for (int n = 0; n < ncomp; ++n) {
    // The parity at a symmetry plane can differ between components (e.g. the
    // components of a vector), so each one gets its own domain BCs
    const amrex::IntVect& odd =
      (odd_dirs != nullptr) ? (*odd_dirs)[n] : odd_default;
    amrex::Vector<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>> grad;
    face_gradient(a_mf, geoms, scomp + n, odd, grad);
    for (int lev = 0; lev < nlev; ++lev) {
      // Convert to cell avg gradient
      amrex::MultiFab gradAlias(
        grad_mf[lev], amrex::make_alias, n * AMREX_SPACEDIM, AMREX_SPACEDIM);
      average_face_to_cellcenter(gradAlias, 0, GetArrOfConstPtrs(grad[lev]));
    }
  }
}

} // namespace analysis_util
