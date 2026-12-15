/**
 * \file ERF_EBAdvectionSrcForMom.H
 * \brief Defines EB momentum-advection flux builders for higher-order stencils.
 */
#include <type_traits>
#include <ERF_IndexDefines.H>
#include <ERF_Interpolation.H>

namespace erf_eb_mom_adv_detail {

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

} // namespace erf_eb_mom_adv_detail

/**
 * \brief Build EB momentum fluxes with selected horizontal and vertical interpolation.
 *
 * The wrapper handles the x-, y-, and z-momentum grids separately and reduces
 * interpolation order near covered EB cells and vertical domain boundaries.
 * It stores unweighted flux densities on open faces and zero on closed faces;
 * area fractions are applied by the divergence after centroid interpolation.
 *
 * \tparam InterpType_H Horizontal interpolation functor.
 * \tparam InterpType_V Vertical interpolation functor.
 * \tparam WallInterpType Wall interpolation functor retained for interface symmetry.
 */
template<typename InterpType_H, typename InterpType_V, typename WallInterpType>
void
EBAdvectionSrcForMomWrapper (const amrex::Vector<amrex::Box>& bxx_grown,
                            const amrex::Vector<amrex::Box>& bxy_grown,
                            const amrex::Vector<amrex::Box>& bxz_grown,
                            const amrex::Array4<const amrex::Real>& rho_u,
                            const amrex::Array4<const amrex::Real>& rho_v,
                            const amrex::Array4<const amrex::Real>& rho_w,
                            const amrex::Array4<const amrex::Real>& u,
                            const amrex::Array4<const amrex::Real>& v,
                            const amrex::Array4<const amrex::Real>& w,
                            const amrex::FabType u_type,
                            const amrex::FabType v_type,
                            const amrex::FabType w_type,
                            const amrex::Array4<const amrex::EBCellFlag>& u_cflag,
                            const amrex::Array4<const amrex::Real>& u_afrac_x,
                            const amrex::Array4<const amrex::Real>& u_afrac_y,
                            const amrex::Array4<const amrex::Real>& u_afrac_z,
                            const amrex::Array4<const amrex::EBCellFlag>& v_cflag,
                            const amrex::Array4<const amrex::Real>& v_afrac_x,
                            const amrex::Array4<const amrex::Real>& v_afrac_y,
                            const amrex::Array4<const amrex::Real>& v_afrac_z,
                            const amrex::Array4<const amrex::EBCellFlag>& w_cflag,
                            const amrex::Array4<const amrex::Real>& w_afrac_x,
                            const amrex::Array4<const amrex::Real>& w_afrac_y,
                            const amrex::Array4<const amrex::Real>& w_afrac_z,
                            const amrex::Array4<const amrex::Real>& mf_uy_inv,
                            const amrex::Array4<const amrex::Real>& mf_vx_inv,
                            const amrex::Real upw_frac_h,
                            const amrex::Real upw_frac_v,
                            const AdvType /*vert_adv_type*/,
                                  amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_u_arr,
                                  amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_v_arr,
                                  amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_w_arr,
                            const int lo_z_face, const int hi_z_face)
{
    // Instantiate the appropriate structs
    InterpType_H interp_u_horz(u, upw_frac_h); InterpType_V interp_u_vert(u, upw_frac_v); // X-MOM
    InterpType_H interp_v_horz(v, upw_frac_h); InterpType_V interp_v_vert(v, upw_frac_v); // Y-MOM
    InterpType_H interp_w_horz(w, upw_frac_h); InterpType_V interp_w_vert(w, upw_frac_v); // Z-MOM
    // WallInterpType interp_w_wall(w, upw_frac_v); // Z-MOM @ wall

    const int ncells_u_horz = interp_u_horz.GetUpwindCellNumber();
    const int ncells_u_vert = interp_u_vert.GetUpwindCellNumber();
    const int ncells_v_horz = interp_v_horz.GetUpwindCellNumber();
    const int ncells_v_vert = interp_v_vert.GetUpwindCellNumber();
    const int ncells_w_horz = interp_w_horz.GetUpwindCellNumber();
    const int ncells_w_vert = interp_w_vert.GetUpwindCellNumber();

    // Instantiate lower-order interpolation structs with direction-specific upwinding
    CENTERED2 interp_u_CEN2(u, 0);
    CENTERED2 interp_v_CEN2(v, 0);
    CENTERED2 interp_w_CEN2(w, 0);
    CENTERED4 interp_u_CEN4(u, 0);
    CENTERED4 interp_v_CEN4(v, 0);
    CENTERED4 interp_w_CEN4(w, 0);
    constexpr bool h_is_cen = std::is_same_v<InterpType_H, CENTERED2> ||
                              std::is_same_v<InterpType_H, CENTERED4> ||
                              std::is_same_v<InterpType_H, CENTERED6>;
    constexpr bool v_is_cen = std::is_same_v<InterpType_V, CENTERED2> ||
                              std::is_same_v<InterpType_V, CENTERED4> ||
                              std::is_same_v<InterpType_V, CENTERED6>;

    UPWIND3   interp_u_UPW3_horz(u, upw_frac_h); UPWIND3 interp_u_UPW3_vert(u, upw_frac_v);
    UPWIND3   interp_v_UPW3_horz(v, upw_frac_h); UPWIND3 interp_v_UPW3_vert(v, upw_frac_v);
    UPWIND3   interp_w_UPW3_horz(w, upw_frac_h); UPWIND3 interp_w_UPW3_vert(w, upw_frac_v);

    // The vertical fallbacks take the vertical upwind fraction
    UPWIND3   interp_u_UPW3_v(u, upw_frac_v);
    UPWIND3   interp_v_UPW3_v(v, upw_frac_v);
    UPWIND3   interp_w_UPW3_v(w, upw_frac_v);

    bool u_is_regular = (u_type == amrex::FabType::regular);
    bool v_is_regular = (v_type == amrex::FabType::regular);
    bool w_is_regular = (w_type == amrex::FabType::regular);

    bool u_is_singlevalued = (u_type == amrex::FabType::singlevalued);
    bool v_is_singlevalued = (v_type == amrex::FabType::singlevalued);
    bool w_is_singlevalued = (w_type == amrex::FabType::singlevalued);

    // ---------------------------------------------------- //
    // x-momentum
    // ---------------------------------------------------- //

    amrex::ParallelFor(bxx_grown[0], bxx_grown[1], bxx_grown[2],
    // x-momentum: x-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = u_is_regular || (u_is_singlevalued && u_afrac_x(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_u_avg = myhalf * (rho_u(i-1,j,k) * mf_uy_inv(i-1,j,0) + rho_u(i,j,k) * mf_uy_inv(i,j,0));

            int n_lo = 0, n_hi = 0;
            for (int ii = 0; ii < ncells_u_horz && !u_cflag(i-ii-1,j,k).isCovered(); ++ii) { ++n_lo; }
            for (int ii = 0; ii < ncells_u_horz && !u_cflag(i+ii  ,j,k).isCovered(); ++ii) { ++n_hi; }
            const int icell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, rho_u_avg, upw_frac_h, ncells_u_horz);

            amrex::Real interpx = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpx = zero;
            } else if (!u_cflag(i-1,j,k).isRegular() || !u_cflag(i,j,k).isRegular()) {
                interpx = (rho_u_avg >= zero) ? u(i-1,j,k) : u(i,j,k);
            } else if (icell==ncells_u_horz) {
                interp_u_horz.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
            } else if (icell<=1) {
                interp_u_CEN2.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                if (!h_is_cen && rho_u_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_h, amrex::Real(0.5));
                    interpx -= myhalf * upw1 * std::copysign(one, rho_u_avg) * (u(i,j,k) - u(i-1,j,k));
                }
            } else if (icell==2) {
                if (h_is_cen) {
                    interp_u_CEN4.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                } else {
                    interp_u_UPW3_horz.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                }
            }
            flx_u_arr[0](i,j,k) = rho_u_avg * interpx;

        } else {

            flx_u_arr[0](i,j,k) = zero;
        }
    },
    // x-momentum: y-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = u_is_regular || (u_is_singlevalued && u_afrac_y(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_v_avg = myhalf * (rho_v(i,j,k) * mf_vx_inv(i,j,0) + rho_v(i-1,j,k) * mf_vx_inv(i-1,j,0));

            int n_lo = 0, n_hi = 0;
            for (int jj = 0; jj < ncells_u_horz && !u_cflag(i,j-jj-1,k).isCovered(); ++jj) { ++n_lo; }
            for (int jj = 0; jj < ncells_u_horz && !u_cflag(i,j+jj  ,k).isCovered(); ++jj) { ++n_hi; }
            const int jcell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, rho_v_avg, upw_frac_h, ncells_u_horz);

            amrex::Real interpy = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpy = zero;
            } else if (!u_cflag(i,j-1,k).isRegular() || !u_cflag(i,j,k).isRegular()) {
                interpy = (rho_v_avg >= zero) ? u(i,j-1,k) : u(i,j,k);
            } else if (jcell==ncells_u_horz) {
                interp_u_horz.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
            } else if (jcell<=1) {
                interp_u_CEN2.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                if (!h_is_cen && rho_v_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_h, amrex::Real(0.5));
                    interpy -= myhalf * upw1 * std::copysign(one, rho_v_avg) * (u(i,j,k) - u(i,j-1,k));
                }
            } else if (jcell==2) {
                if (h_is_cen) {
                    interp_u_CEN4.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                } else {
                    interp_u_UPW3_horz.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                }
            }
            flx_u_arr[1](i,j,k) = rho_v_avg * interpy;

        } else {

            flx_u_arr[1](i,j,k) = zero;
        }
    },
    // x-momentum: z-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = u_is_regular || (u_is_singlevalued && u_afrac_z(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_w_avg = myhalf * (rho_w(i,j,k) + rho_w(i-1,j,k));

            int n_lo = 0, n_hi = 0;
            for (int kk = 0; kk < ncells_u_vert && !u_cflag(i,j,k-kk-1).isCovered(); ++kk) { ++n_lo; }
            for (int kk = 0; kk < ncells_u_vert && !u_cflag(i,j,k+kk  ).isCovered(); ++kk) { ++n_hi; }
            const int kcell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_V>(
                n_lo, n_hi, rho_w_avg, upw_frac_v, ncells_u_vert);

            amrex::Real interpz = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpz = zero;
            } else if (!u_cflag(i,j,k-1).isRegular() || !u_cflag(i,j,k).isRegular()) {
                interpz = (rho_w_avg >= zero) ? u(i,j,k-1) : u(i,j,k);
            } else if (kcell==ncells_u_vert) {
                interp_u_vert.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
            } else if (kcell<=1) {
                interp_u_CEN2.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                if (!v_is_cen && rho_w_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_v, amrex::Real(0.5));
                    interpz -= myhalf * upw1 * std::copysign(one, rho_w_avg) * (u(i,j,k) - u(i,j,k-1));
                }
            } else if (kcell==2) {
                if (v_is_cen) {
                    interp_u_CEN4.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                } else {
                    interp_u_UPW3_vert.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                }
            }
            flx_u_arr[2](i,j,k) = rho_w_avg * interpz;

        } else {

            flx_u_arr[2](i,j,k) = zero;
        }
    });

    // ---------------------------------------------------- //
    // y-momentum
    // ---------------------------------------------------- //

    amrex::ParallelFor(bxy_grown[0], bxy_grown[1], bxy_grown[2],
    // y-momentum: x-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = v_is_regular || (v_is_singlevalued && v_afrac_x(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_u_avg = myhalf * (rho_u(i,j,k) * mf_uy_inv(i,j,0) + rho_u(i,j-1,k) * mf_uy_inv(i,j-1,0));

            int n_lo = 0, n_hi = 0;
            for (int ii = 0; ii < ncells_v_horz && !v_cflag(i-ii-1,j,k).isCovered(); ++ii) { ++n_lo; }
            for (int ii = 0; ii < ncells_v_horz && !v_cflag(i+ii  ,j,k).isCovered(); ++ii) { ++n_hi; }
            const int icell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, rho_u_avg, upw_frac_h, ncells_v_horz);

            amrex::Real interpx = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpx = zero;
            } else if (!v_cflag(i-1,j,k).isRegular() || !v_cflag(i,j,k).isRegular()) {
                interpx = (rho_u_avg >= zero) ? v(i-1,j,k) : v(i,j,k);
            } else if (icell==ncells_v_horz) {
                interp_v_horz.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
            } else if (icell<=1) {
                interp_v_CEN2.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                if (!h_is_cen && rho_u_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_h, amrex::Real(0.5));
                    interpx -= myhalf * upw1 * std::copysign(one, rho_u_avg) * (v(i,j,k) - v(i-1,j,k));
                }
            } else if (icell==2) {
                if (h_is_cen) {
                    interp_v_CEN4.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                } else {
                    interp_v_UPW3_horz.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                }
            }
            flx_v_arr[0](i,j,k) = rho_u_avg * interpx;

        } else {

            flx_v_arr[0](i,j,k) = zero;
        }
    },
    // y-momentum: y-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = v_is_regular || (v_is_singlevalued && v_afrac_y(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_v_avg = myhalf * (rho_v(i,j,k) * mf_vx_inv(i,j,0) + rho_v(i,j-1,k) * mf_vx_inv(i,j-1,0));

            int n_lo = 0, n_hi = 0;
            for (int jj = 0; jj < ncells_v_horz && !v_cflag(i,j-jj-1,k).isCovered(); ++jj) { ++n_lo; }
            for (int jj = 0; jj < ncells_v_horz && !v_cflag(i,j+jj  ,k).isCovered(); ++jj) { ++n_hi; }
            const int jcell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, rho_v_avg, upw_frac_h, ncells_v_horz);

            amrex::Real interpy = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpy = zero;
            } else if (!v_cflag(i,j-1,k).isRegular() || !v_cflag(i,j,k).isRegular()) {
                interpy = (rho_v_avg >= zero) ? v(i,j-1,k) : v(i,j,k);
            } else if (jcell==ncells_v_horz) {
                interp_v_horz.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
            } else if (jcell<=1) {
                interp_v_CEN2.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                if (!h_is_cen && rho_v_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_h, amrex::Real(0.5));
                    interpy -= myhalf * upw1 * std::copysign(one, rho_v_avg) * (v(i,j,k) - v(i,j-1,k));
                }
            } else if (jcell==2) {
                if (h_is_cen) {
                    interp_v_CEN4.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                } else {
                    interp_v_UPW3_horz.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                }
            }
            flx_v_arr[1](i,j,k) = rho_v_avg * interpy;

        } else {

            flx_v_arr[1](i,j,k) = zero;
        }
    },
    // y-momentum: z-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = v_is_regular || (v_is_singlevalued && v_afrac_z(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_w_avg = myhalf * (rho_w(i,j,k) + rho_w(i,j-1,k));

            int n_lo = 0, n_hi = 0;
            for (int kk = 0; kk < ncells_v_vert && !v_cflag(i,j,k-kk-1).isCovered(); ++kk) { ++n_lo; }
            for (int kk = 0; kk < ncells_v_vert && !v_cflag(i,j,k+kk  ).isCovered(); ++kk) { ++n_hi; }
            const int kcell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_V>(
                n_lo, n_hi, rho_w_avg, upw_frac_v, ncells_v_vert);

            amrex::Real interpz = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpz = zero;
            } else if (!v_cflag(i,j,k-1).isRegular() || !v_cflag(i,j,k).isRegular()) {
                interpz = (rho_w_avg >= zero) ? v(i,j,k-1) : v(i,j,k);
            } else if (kcell==ncells_v_vert) {
                interp_v_vert.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
            } else if (kcell<=1) {
                interp_v_CEN2.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                if (!v_is_cen && rho_w_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_v, amrex::Real(0.5));
                    interpz -= myhalf * upw1 * std::copysign(one, rho_w_avg) * (v(i,j,k) - v(i,j,k-1));
                }
            } else if (kcell==2) {
                if (v_is_cen) {
                    interp_v_CEN4.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                } else {
                    interp_v_UPW3_vert.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                }
            }
            flx_v_arr[2](i,j,k) = rho_w_avg * interpz;

        } else {

            flx_v_arr[2](i,j,k) = zero;
        }
    });

    // ---------------------------------------------------- //
    // z-momentum
    // ---------------------------------------------------- //

    amrex::ParallelFor(bxz_grown[0], bxz_grown[1], bxz_grown[2],
    // z-momentum: x-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = w_is_regular || (w_is_singlevalued && w_afrac_x(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_u_avg = myhalf * (rho_u(i,j,k) + rho_u(i,j,k-1)) * mf_uy_inv(i,j,0);

            int n_lo = 0, n_hi = 0;
            for (int ii = 0; ii < ncells_w_horz && !w_cflag(i-ii-1,j,k).isCovered(); ++ii) { ++n_lo; }
            for (int ii = 0; ii < ncells_w_horz && !w_cflag(i+ii  ,j,k).isCovered(); ++ii) { ++n_hi; }
            const int icell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, rho_u_avg, upw_frac_h, ncells_w_horz);

            amrex::Real interpx = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpx = zero;
            } else if (!w_cflag(i-1,j,k).isRegular() || !w_cflag(i,j,k).isRegular()) {
                interpx = (rho_u_avg >= zero) ? w(i-1,j,k) : w(i,j,k);
            } else if (icell==ncells_w_horz) {
                interp_w_horz.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
            } else if (icell<=1) {
                interp_w_CEN2.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                if (!h_is_cen && rho_u_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_h, amrex::Real(0.5));
                    interpx -= myhalf * upw1 * std::copysign(one, rho_u_avg) * (w(i,j,k) - w(i-1,j,k));
                }
            } else if (icell==2) {
                if (h_is_cen) {
                    interp_w_CEN4.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                } else {
                    interp_w_UPW3_horz.InterpolateInX(i,j,k,0,interpx,rho_u_avg);
                }
            }
            flx_w_arr[0](i,j,k) = rho_u_avg * interpx;

        } else {

            flx_w_arr[0](i,j,k) = zero;
        }
    },
    // z-momentum: y-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = w_is_regular || (w_is_singlevalued && w_afrac_y(i,j,k) > zero);

        if ( not_covered ) {

            amrex::Real rho_v_avg = myhalf * (rho_v(i,j,k) + rho_v(i,j,k-1)) * mf_vx_inv(i,j,0);

            int n_lo = 0, n_hi = 0;
            for (int jj = 0; jj < ncells_w_horz && !w_cflag(i,j-jj-1,k).isCovered(); ++jj) { ++n_lo; }
            for (int jj = 0; jj < ncells_w_horz && !w_cflag(i,j+jj  ,k).isCovered(); ++jj) { ++n_hi; }
            const int jcell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_H>(
                n_lo, n_hi, rho_v_avg, upw_frac_h, ncells_w_horz);

            amrex::Real interpy = zero;
            if (n_lo == 0 || n_hi == 0) {
                interpy = zero;
            } else if (!w_cflag(i,j-1,k).isRegular() || !w_cflag(i,j,k).isRegular()) {
                interpy = (rho_v_avg >= zero) ? w(i,j-1,k) : w(i,j,k);
            } else if (jcell==ncells_w_horz) {
                interp_w_horz.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
            } else if (jcell<=1) {
                interp_w_CEN2.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                if (!h_is_cen && rho_v_avg != zero) {
                    const amrex::Real upw1 = amrex::max(upw_frac_h, amrex::Real(0.5));
                    interpy -= myhalf * upw1 * std::copysign(one, rho_v_avg) * (w(i,j,k) - w(i,j-1,k));
                }
            } else if (jcell==2) {
                if (h_is_cen) {
                    interp_w_CEN4.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                } else {
                    interp_w_UPW3_horz.InterpolateInY(i,j,k,0,interpy,rho_v_avg);
                }
            }
            flx_w_arr[1](i,j,k) = rho_v_avg * interpy;

        } else {

            flx_w_arr[1](i,j,k) = zero;
        }
    },
    // z-momentum: z-face
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        bool not_covered = w_is_regular || (w_is_singlevalued && w_afrac_z(i,j,k) > zero);

        if ( not_covered ) {

            if (k==lo_z_face || k==hi_z_face+1) {

                flx_w_arr[2](i,j,k) = rho_w(i,j,k) * w(i,j,k);

            } else {
                amrex::Real rho_w_avg = myhalf * (rho_w(i,j,k) + rho_w(i,j,k-1));

                int n_lo = 0, n_hi = 0;
                for (int kk = 0; kk < ncells_w_vert && !w_cflag(i,j,k-kk-1).isCovered(); ++kk) { ++n_lo; }
                for (int kk = 0; kk < ncells_w_vert && !w_cflag(i,j,k+kk  ).isCovered(); ++kk) { ++n_hi; }
                int kcell = erf_eb_mom_adv_detail::avail_stencil_cells<InterpType_V>(
                    n_lo, n_hi, rho_w_avg, upw_frac_v, ncells_w_vert);

                bool wall_cen4 = false;
                if (k == hi_z_face || k == lo_z_face+1) {
                    kcell=std::min(kcell,1);
                } else if (k == hi_z_face-1 || k == lo_z_face+2 ) {
                    wall_cen4 = (kcell > 2);
                    kcell=std::min(kcell,2);
                }

                amrex::Real interpz = zero;
                if (n_lo == 0 || n_hi == 0) {
                    interpz = zero;
                } else if (!w_cflag(i,j,k-1).isRegular() || !w_cflag(i,j,k).isRegular()) {
                    interpz = (rho_w_avg >= zero) ? w(i,j,k-1) : w(i,j,k);
                } else if (kcell==ncells_w_vert) {
                    interp_w_vert.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                } else if (wall_cen4) {
                    interp_w_CEN4.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                } else if (kcell<=1) {
                    interp_w_CEN2.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                    if (!v_is_cen && rho_w_avg != zero) {
                        const amrex::Real upw1 = amrex::max(upw_frac_v, amrex::Real(0.5));
                        interpz -= myhalf * upw1 * std::copysign(one, rho_w_avg) * (w(i,j,k) - w(i,j,k-1));
                    }
                } else if (kcell==2) {
                    if (v_is_cen) {
                        interp_w_CEN4.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                    } else {
                        interp_w_UPW3_vert.InterpolateInZ(i,j,k,0,interpz,rho_w_avg);
                    }
                }
                flx_w_arr[2](i,j,k) = rho_w_avg * interpz;
            } // lo_z_face, hi_z_face

        } else {

            flx_w_arr[2](i,j,k) = zero;
        }
    });

}

/**
 * \brief Dispatch EB momentum flux construction on the vertical advection scheme.
 * \tparam InterpType_H Horizontal interpolation functor selected by the caller.
 */
template<typename InterpType_H>
void
EBAdvectionSrcForMomVert (const amrex::Vector<amrex::Box>& bxx_grown,
                        const amrex::Vector<amrex::Box>& bxy_grown,
                        const amrex::Vector<amrex::Box>& bxz_grown,
                        const amrex::Array4<const amrex::Real>& rho_u,
                        const amrex::Array4<const amrex::Real>& rho_v,
                        const amrex::Array4<const amrex::Real>& rho_w,
                        const amrex::Array4<const amrex::Real>& u,
                        const amrex::Array4<const amrex::Real>& v,
                        const amrex::Array4<const amrex::Real>& w,
                        const amrex::FabType u_type,
                        const amrex::FabType v_type,
                        const amrex::FabType w_type,
                        const amrex::Array4<const amrex::EBCellFlag>& u_cflag,
                        const amrex::Array4<const amrex::Real>& u_afrac_x,
                        const amrex::Array4<const amrex::Real>& u_afrac_y,
                        const amrex::Array4<const amrex::Real>& u_afrac_z,
                        const amrex::Array4<const amrex::EBCellFlag>& v_cflag,
                        const amrex::Array4<const amrex::Real>& v_afrac_x,
                        const amrex::Array4<const amrex::Real>& v_afrac_y,
                        const amrex::Array4<const amrex::Real>& v_afrac_z,
                        const amrex::Array4<const amrex::EBCellFlag>& w_cflag,
                        const amrex::Array4<const amrex::Real>& w_afrac_x,
                        const amrex::Array4<const amrex::Real>& w_afrac_y,
                        const amrex::Array4<const amrex::Real>& w_afrac_z,
                        const amrex::Array4<const amrex::Real>& mf_uy_inv,
                        const amrex::Array4<const amrex::Real>& mf_vx_inv,
                        const amrex::Real upw_frac_h,
                        const amrex::Real upw_frac_v,
                        const AdvType vert_adv_type,
                              amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_u_arr,
                              amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_v_arr,
                              amrex::GpuArray<amrex::Array4<amrex::Real>, AMREX_SPACEDIM>& flx_w_arr,
                        const int lo_z_face, const int hi_z_face)
{
    if (vert_adv_type == AdvType::Centered_2nd) {
        EBAdvectionSrcForMomWrapper<InterpType_H,CENTERED2,UPWINDALL>(
                                bxx_grown, bxy_grown, bxz_grown,
                                rho_u, rho_v, rho_w, u, v, w,
                                u_type, v_type, w_type,
                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                mf_uy_inv, mf_vx_inv,
                                upw_frac_h, upw_frac_v, vert_adv_type,
                                flx_u_arr, flx_v_arr, flx_w_arr,
                                lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Upwind_3rd) {
        EBAdvectionSrcForMomWrapper<InterpType_H,UPWIND3,UPWINDALL>(
                                bxx_grown, bxy_grown, bxz_grown,
                                rho_u, rho_v, rho_w, u, v, w,
                                u_type, v_type, w_type,
                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                mf_uy_inv, mf_vx_inv,
                                upw_frac_h, upw_frac_v, vert_adv_type,
                                flx_u_arr, flx_v_arr, flx_w_arr,
                                lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Centered_4th) {
        EBAdvectionSrcForMomWrapper<InterpType_H,CENTERED4,UPWINDALL>(
                                bxx_grown, bxy_grown, bxz_grown,
                                rho_u, rho_v, rho_w, u, v, w,
                                u_type, v_type, w_type,
                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                mf_uy_inv, mf_vx_inv,
                                upw_frac_h, upw_frac_v, vert_adv_type,
                                flx_u_arr, flx_v_arr, flx_w_arr,
                                lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Upwind_5th) {
        EBAdvectionSrcForMomWrapper<InterpType_H,UPWIND5,UPWINDALL>(
                                bxx_grown, bxy_grown, bxz_grown,
                                rho_u, rho_v, rho_w, u, v, w,
                                u_type, v_type, w_type,
                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                mf_uy_inv, mf_vx_inv,
                                upw_frac_h, upw_frac_v, vert_adv_type,
                                flx_u_arr, flx_v_arr, flx_w_arr,
                                lo_z_face, hi_z_face);
    } else if (vert_adv_type == AdvType::Centered_6th) {
        EBAdvectionSrcForMomWrapper<InterpType_H,CENTERED6,UPWINDALL>(
                                bxx_grown, bxy_grown, bxz_grown,
                                rho_u, rho_v, rho_w, u, v, w,
                                u_type, v_type, w_type,
                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                mf_uy_inv, mf_vx_inv,
                                upw_frac_h, upw_frac_v, vert_adv_type,
                                flx_u_arr, flx_v_arr, flx_w_arr,
                                lo_z_face, hi_z_face);
    } else {
        AMREX_ASSERT_WITH_MESSAGE(false, "Unknown advection scheme!");
    }
}
