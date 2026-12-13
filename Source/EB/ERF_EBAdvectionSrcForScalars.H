/**
 * \file ERF_EBAdvectionSrcForScalars.H
 * \brief Defines EB scalar-advection flux builders for higher-order stencils.
 */
#include <ERF_IndexDefines.H>
#include <ERF_Interpolation.H>

#include <iostream>
#include <fstream>
#include <type_traits>
#include <AMReX_Vector.H>

namespace erf_eb_scal_adv_detail {

template <typename InterpT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int avail_stencil_cells (int n_lo, int n_hi, amrex::Real vel, amrex::Real upw_frac, int ncells) noexcept
{
    constexpr bool is_centered = std::is_same_v<InterpT, CENTERED2> ||
                                 std::is_same_v<InterpT, CENTERED4> ||
                                 std::is_same_v<InterpT, CENTERED6>;
    if (is_centered || upw_frac < amrex::Real(1.0) || vel == amrex::Real(0.0)) {
        return amrex::min(n_lo, n_hi);
    }
    const int req_dnw = amrex::max(1, ncells - 1);
    const int n_upw   = (vel > amrex::Real(0.0)) ? n_lo : n_hi;
    const int n_dnw   = (vel > amrex::Real(0.0)) ? n_hi : n_lo;
    return (n_dnw >= req_dnw) ? n_upw : amrex::min(n_upw, n_dnw + 1);
}

} // namespace erf_eb_scal_adv_detail

/**
 * \brief Build EB scalar fluxes with selected horizontal and vertical interpolation.
 *
 * The wrapper reduces interpolation order locally when covered EB cells truncate
 * the upwind or downwind stencil.
 *
 * \tparam InterpType_H Horizontal interpolation functor.
 * \tparam InterpType_V Vertical interpolation functor.
 */
template<typename InterpType_H, typename InterpType_V>
void
EBAdvectionSrcForScalarsWrapper (const amrex::Box& bx,
                                const int& ncomp, const int& icomp,
                                const amrex::GpuArray<const amrex::Array4<amrex::Real>, AMREX_SPACEDIM> flx_arr,
                                const amrex::Array4<const amrex::Real>& cell_prim,
                                const amrex::Array4<const amrex::Real>& avg_xmom,
                                const amrex::Array4<const amrex::Real>& avg_ymom,
                                const amrex::Array4<const amrex::Real>& avg_zmom,
                                const amrex::Array4<const amrex::EBCellFlag>& cellflag,
                                const amrex::Array4<const amrex::Real>& ax_arr,
                                const amrex::Array4<const amrex::Real>& ay_arr,
                                const amrex::Array4<const amrex::Real>& az_arr,
                                const amrex::Real horiz_upw_frac,
                                const amrex::Real vert_upw_frac)
{
    // Instantiate structs for vert/horiz interp
    InterpType_H interp_prim_h(cell_prim, horiz_upw_frac);
    InterpType_V interp_prim_v(cell_prim, vert_upw_frac);

    const int ncells_h = interp_prim_h.GetUpwindCellNumber();
    const int ncells_v = interp_prim_v.GetUpwindCellNumber();

    // Instantiate structs for lower-order vert/horiz interp
    CENTERED2 interp_prim_CEN2(cell_prim, 0);
    CENTERED4 interp_prim_CEN4(cell_prim, 0);
    UPWIND3   interp_prim_UPW3(cell_prim, horiz_upw_frac);
    constexpr bool h_is_cen = std::is_same_v<InterpType_H, CENTERED2> ||
                              std::is_same_v<InterpType_H, CENTERED4> ||
                              std::is_same_v<InterpType_H, CENTERED6>;
    constexpr bool v_is_cen = std::is_same_v<InterpType_V, CENTERED2> ||
                              std::is_same_v<InterpType_V, CENTERED4> ||
                              std::is_same_v<InterpType_V, CENTERED6>;

    const amrex::Box xbx = amrex::surroundingNodes(bx,0).grow(amrex::IntVect(0, 1, 1));
    const amrex::Box ybx = amrex::surroundingNodes(bx,1).grow(amrex::IntVect(1, 0, 1));
    const amrex::Box zbx = amrex::surroundingNodes(bx,2).grow(amrex::IntVect(1, 1, 0));

    amrex::ParallelFor(xbx, ncomp,[=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
    {
        const int cons_index = icomp + n;

        if ( ax_arr(i,j,k) > zero )
        {
            int n_lo = 0, n_hi = 0;
            for (int ii = 0; ii < ncells_h && !cellflag(i-ii-1,j,k).isCovered(); ++ii) { ++n_lo; }
            for (int ii = 0; ii < ncells_h && !cellflag(i+ii  ,j,k).isCovered(); ++ii) { ++n_hi; }
            const int icell = erf_eb_scal_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, avg_xmom(i,j,k), horiz_upw_frac, ncells_h);

            const int prim_index = cons_index - 1;
            amrex::Real interpx(zero);

            if (icell == ncells_h) {
                interp_prim_h.InterpolateInX(i,j,k,prim_index,interpx,avg_xmom(i,j,k));
            } else if (icell <= 1) {
                interp_prim_CEN2.InterpolateInX(i,j,k,prim_index,interpx,avg_xmom(i,j,k));
            } else if (icell == 2) {
                if (h_is_cen) {
                    interp_prim_CEN4.InterpolateInX(i,j,k,prim_index,interpx,avg_xmom(i,j,k));
                } else {
                    interp_prim_UPW3.InterpolateInX(i,j,k,prim_index,interpx,avg_xmom(i,j,k));
                }
            }
            (flx_arr[0])(i,j,k,cons_index) = avg_xmom(i,j,k) * interpx;
        }
        else
        {
            (flx_arr[0])(i,j,k,cons_index) = zero;
        }
    });

    amrex::ParallelFor(ybx, ncomp,[=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
    {
        const int cons_index = icomp + n;

        if ( ay_arr(i,j,k) > zero )
        {
            int n_lo = 0, n_hi = 0;
            for (int jj = 0; jj < ncells_h && !cellflag(i,j-jj-1,k).isCovered(); ++jj) { ++n_lo; }
            for (int jj = 0; jj < ncells_h && !cellflag(i,j+jj  ,k).isCovered(); ++jj) { ++n_hi; }
            const int jcell = erf_eb_scal_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, avg_ymom(i,j,k), horiz_upw_frac, ncells_h);

            const int prim_index = cons_index - 1;
            amrex::Real interpy(zero);

            if (jcell == ncells_h) {
                interp_prim_h.InterpolateInY(i,j,k,prim_index,interpy,avg_ymom(i,j,k));
            } else if (jcell <= 1) {
                interp_prim_CEN2.InterpolateInY(i,j,k,prim_index,interpy,avg_ymom(i,j,k));
            } else if (jcell == 2) {
                if (h_is_cen) {
                    interp_prim_CEN4.InterpolateInY(i,j,k,prim_index,interpy,avg_ymom(i,j,k));
                } else {
                    interp_prim_UPW3.InterpolateInY(i,j,k,prim_index,interpy,avg_ymom(i,j,k));
                }
            }
            (flx_arr[1])(i,j,k,cons_index) = avg_ymom(i,j,k) * interpy;
        }
        else
        {
            (flx_arr[1])(i,j,k,cons_index) = zero;
        }
    });

    interp_prim_UPW3.SetUpwinding(vert_upw_frac);

    amrex::ParallelFor(zbx, ncomp,[=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
    {
        const int cons_index = icomp + n;

        if ( az_arr(i,j,k) > zero )
        {
            int n_lo = 0, n_hi = 0;
            for (int kk = 0; kk < ncells_v && !cellflag(i,j,k-kk-1).isCovered(); ++kk) { ++n_lo; }
            for (int kk = 0; kk < ncells_v && !cellflag(i,j,k+kk  ).isCovered(); ++kk) { ++n_hi; }
            const int kcell = erf_eb_scal_adv_detail::avail_stencil_cells<InterpType_V>(
                n_lo, n_hi, avg_zmom(i,j,k), vert_upw_frac, ncells_v);

            const int prim_index = cons_index - 1;
            amrex::Real interpz(zero);

            if (kcell == ncells_v) {
                interp_prim_v.InterpolateInZ(i,j,k,prim_index,interpz,avg_zmom(i,j,k));
            } else if (kcell <= 1) {
                interp_prim_CEN2.InterpolateInZ(i,j,k,prim_index,interpz,avg_zmom(i,j,k));
            } else if (kcell == 2) {
                if (v_is_cen) {
                    interp_prim_CEN4.InterpolateInZ(i,j,k,prim_index,interpz,avg_zmom(i,j,k));
                } else {
                    interp_prim_UPW3.InterpolateInZ(i,j,k,prim_index,interpz,avg_zmom(i,j,k));
                }
            }
            (flx_arr[2])(i,j,k,cons_index) = avg_zmom(i,j,k) * interpz;
        }
        else
        {
            (flx_arr[2])(i,j,k,cons_index) = zero;
        }
    });
}


/**
 * \brief Dispatch EB scalar flux construction on the vertical advection scheme.
 * \tparam InterpType_H Horizontal interpolation functor selected by the caller.
 */
template<typename InterpType_H>
void
EBAdvectionSrcForScalarsVert (const amrex::Box& bx,
                            const int& ncomp, const int& icomp,
                            const amrex::GpuArray<const amrex::Array4<amrex::Real>, AMREX_SPACEDIM> flx_arr,
                            const amrex::Array4<const amrex::Real>& cell_prim,
                            const amrex::Array4<const amrex::Real>& avg_xmom,
                            const amrex::Array4<const amrex::Real>& avg_ymom,
                            const amrex::Array4<const amrex::Real>& avg_zmom,
                            const amrex::Array4<const amrex::EBCellFlag>& cellflag,
                            const amrex::Array4<const amrex::Real>& ax_arr,
                            const amrex::Array4<const amrex::Real>& ay_arr,
                            const amrex::Array4<const amrex::Real>& az_arr,
                            const amrex::Real horiz_upw_frac,
                            const amrex::Real vert_upw_frac,
                            const AdvType vert_adv_type)
{
    switch(vert_adv_type) {
    case AdvType::Centered_2nd:
        EBAdvectionSrcForScalarsWrapper<InterpType_H,CENTERED2>(bx, ncomp, icomp,
                                                            flx_arr, cell_prim,
                                                            avg_xmom, avg_ymom, avg_zmom,
                                                            cellflag, ax_arr, ay_arr, az_arr,
                                                            horiz_upw_frac, vert_upw_frac);
        break;
    case AdvType::Upwind_3rd:
        EBAdvectionSrcForScalarsWrapper<InterpType_H,UPWIND3>(bx, ncomp, icomp,
                                                            flx_arr, cell_prim,
                                                            avg_xmom, avg_ymom, avg_zmom,
                                                            cellflag, ax_arr, ay_arr, az_arr,
                                                            horiz_upw_frac, vert_upw_frac);
        break;
    case AdvType::Centered_4th:
        EBAdvectionSrcForScalarsWrapper<InterpType_H,CENTERED4>(bx, ncomp, icomp,
                                                            flx_arr, cell_prim,
                                                            avg_xmom, avg_ymom, avg_zmom,
                                                            cellflag, ax_arr, ay_arr, az_arr,
                                                            horiz_upw_frac, vert_upw_frac);
        break;
    case AdvType::Upwind_5th:
        EBAdvectionSrcForScalarsWrapper<InterpType_H,UPWIND5>(bx, ncomp, icomp,
                                                            flx_arr, cell_prim,
                                                            avg_xmom, avg_ymom, avg_zmom,
                                                            cellflag, ax_arr, ay_arr, az_arr,
                                                            horiz_upw_frac, vert_upw_frac);
        break;
    case AdvType::Centered_6th:
        EBAdvectionSrcForScalarsWrapper<InterpType_H,CENTERED6>(bx, ncomp, icomp,
                                                            flx_arr, cell_prim,
                                                            avg_xmom, avg_ymom, avg_zmom,
                                                            cellflag, ax_arr, ay_arr, az_arr,
                                                            horiz_upw_frac, vert_upw_frac);
        break;
    default:
        AMREX_ASSERT_WITH_MESSAGE(false, "Unknown vertical advection scheme!");
    }
}
