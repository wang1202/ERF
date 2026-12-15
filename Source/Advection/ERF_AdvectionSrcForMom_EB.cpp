#include "AMReX_BCRec.H"

#include <ERF_Advection.H>
#include <ERF_AdvectionSrcForMom_N.H>
#include <ERF_AdvectionSrcForMom_T.H>
#include <ERF_EBAdvectionSrcForMom.H>

using namespace amrex;

/**
 * Function for computing the advective tendency for the momentum equations
 * when using EB
 *
 * @param[in] mfi MultiFab Iterator
 * @param[in] bxx box over which the x-momentum is updated
 * @param[in] bxy box over which the y-momentum is updated
 * @param[in] bxz box over which the z-momentum is updated
 * @param[in] bxx_grown grown boxes of bxx to loop over the nodal grids of bxx
 * @param[in] bxy_grown grown boxes of bxy to loop over the nodal grids of bxy
 * @param[in] bxz_grown grown boxes of bxz to loop over the nodal grids of bxz
 * @param[out] rho_u_rhs tendency for the x-momentum equation
 * @param[out] rho_v_rhs tendency for the y-momentum equation
 * @param[out] rho_w_rhs tendency for the z-momentum equation
 * @param[in] u x-component of the velocity
 * @param[in] v y-component of the velocity
 * @param[in] w z-component of the velocity
 * @param[in] rho_u x-component of the momentum
 * @param[in] rho_v y-component of the momentum
 * @param[in] omega component of the momentum normal to the z-coordinate surface
 * @param[in] cellSizeInv inverse of the grid spacing
 * @param[in] mf_mx x map factor at cell centers
 * @param[in] mf_ux x map factor at x-faces
 * @param[in] mf_vx x map factor at y-faces
 * @param[in] mf_my y map factor at cell centers
 * @param[in] mf_uy y map factor at x-faces
 * @param[in] mf_vy y map factor at y-faces
 * @param[in] horiz_adv_type sets the spatial order to be used for lateral derivatives
 * @param[in] vert_adv_type  sets the spatial order to be used for vertical derivatives
 * @param[in] horiz_upw_frac horizontal upwind blending fraction
 * @param[in] vert_upw_frac vertical upwind blending fraction
 * @param[in] ebfact EB factories for cell- and face-centered variables
 * @param[in,out] flx_u_arr unweighted flux densities for x-momentum (zero on closed faces)
 * @param[in,out] flx_v_arr unweighted flux densities for y-momentum (zero on closed faces)
 * @param[in,out] flx_w_arr unweighted flux densities for z-momentum (zero on closed faces)
 * @param[in] physbnd_mask Vector of masks for flux interpolation (=1 otherwise, =0 if physbnd)
 * @param[in] already_on_centroids flag whether flux interpolation is unnecessary
 * @param[in] lo_z_face minimum z-face k-index at this level
 * @param[in] hi_z_face maximum z-face k-index at this level
 */
void
AdvectionSrcForMom_EB ( const MFIter& mfi,
                        const Box& bxx, const Box& bxy, const Box& bxz,
                        const Vector<Box>& bxx_grown,
                        const Vector<Box>& bxy_grown,
                        const Vector<Box>& bxz_grown,
                        const Array4<      Real>& rho_u_rhs,
                        const Array4<      Real>& rho_v_rhs,
                        const Array4<      Real>& rho_w_rhs,
                        const Array4<const Real>& u,
                        const Array4<const Real>& v,
                        const Array4<const Real>& w,
                        const Array4<const Real>& rho_u,
                        const Array4<const Real>& rho_v,
                        const Array4<const Real>& omega,
                        const GpuArray<Real, AMREX_SPACEDIM>& cellSizeInv,
                        const Array4<const Real>& mf_mx,
                        const Array4<const Real>& mf_ux,
                        const Array4<const Real>& mf_vx,
                        const Array4<const Real>& mf_my,
                        const Array4<const Real>& mf_uy,
                        const Array4<const Real>& mf_vy,
                        const AdvType horiz_adv_type,
                        const AdvType vert_adv_type,
                        const Real horiz_upw_frac,
                        const Real vert_upw_frac,
                        const eb_& ebfact,
                              GpuArray<Array4<Real>, AMREX_SPACEDIM>& flx_u_arr,
                              GpuArray<Array4<Real>, AMREX_SPACEDIM>& flx_v_arr,
                              GpuArray<Array4<Real>, AMREX_SPACEDIM>& flx_w_arr,
                        const Vector<iMultiFab>& physbnd_mask,
                        const bool already_on_centroids,
                        const int lo_z_face, const int hi_z_face,
                        const Box& /*domain*/)
{
    BL_PROFILE_VAR("AdvectionSrcForMom_EB", AdvectionSrcForMom_EB);

    AMREX_ALWAYS_ASSERT(bxz.smallEnd(2) > 0 || lo_z_face < 0);
    amrex::ignore_unused(physbnd_mask, already_on_centroids);

    auto dxInv = cellSizeInv[0], dyInv = cellSizeInv[1], dzInv = cellSizeInv[2];

    // compute mapfactor inverses
    Box box2d_u(bxx);   box2d_u.setRange(2,0);   box2d_u.grow({3,3,0});
    Box box2d_v(bxy);   box2d_v.setRange(2,0);   box2d_v.grow({3,3,0});

    FArrayBox mf_uy_invFAB(box2d_u,1,The_Async_Arena());
    FArrayBox mf_vx_invFAB(box2d_v,1,The_Async_Arena());
    const Array4<Real>& mf_uy_inv = mf_uy_invFAB.array();
    const Array4<Real>& mf_vx_inv = mf_vx_invFAB.array();

    ParallelFor(box2d_u, box2d_v,
    [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        mf_uy_inv(i,j,0) = one / mf_uy(i,j,0);
    },
    [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        mf_vx_inv(i,j,0) = one / mf_vx(i,j,0);
    });

    // EB u-factory
    auto const* u_factory = ebfact.get_u_const_factory();
    Array4<const EBCellFlag> u_cflag = u_factory->getMultiEBCellFlagFab()[mfi].const_array();
    Array4<const Real> u_vfrac = u_factory->getVolFrac().const_array(mfi);
    Array4<const Real> u_afrac_x{};
    Array4<const Real> u_afrac_y{};
    Array4<const Real> u_afrac_z{};
    FabType u_type = u_factory->getMultiEBCellFlagFab()[mfi].getType(bxx);

    if (u_type == FabType::singlevalued) {
        u_afrac_x = u_factory->getAreaFrac()[0]->const_array(mfi);
        u_afrac_y = u_factory->getAreaFrac()[1]->const_array(mfi);
        u_afrac_z = u_factory->getAreaFrac()[2]->const_array(mfi);
    }

    // EB v-factory
    auto const* v_factory = ebfact.get_v_const_factory();
    Array4<const EBCellFlag> v_cflag = v_factory->getMultiEBCellFlagFab()[mfi].const_array();
    Array4<const Real> v_vfrac = v_factory->getVolFrac().const_array(mfi);
    Array4<const Real> v_afrac_x{};
    Array4<const Real> v_afrac_y{};
    Array4<const Real> v_afrac_z{};
    FabType v_type = v_factory->getMultiEBCellFlagFab()[mfi].getType();
    if (v_type == FabType::singlevalued) {
        v_afrac_x = v_factory->getAreaFrac()[0]->const_array(mfi);
        v_afrac_y = v_factory->getAreaFrac()[1]->const_array(mfi);
        v_afrac_z = v_factory->getAreaFrac()[2]->const_array(mfi);
    }

    // EB w-factory
    auto const* w_factory = ebfact.get_w_const_factory();
    Array4<const EBCellFlag> w_cflag = w_factory->getMultiEBCellFlagFab()[mfi].const_array();
    Array4<const Real> w_vfrac = w_factory->getVolFrac().const_array(mfi);
    Array4<const Real> w_afrac_x{};
    Array4<const Real> w_afrac_y{};
    Array4<const Real> w_afrac_z{};
    FabType w_type = w_factory->getMultiEBCellFlagFab()[mfi].getType();
    if (w_type == FabType::singlevalued) {
        w_afrac_x = w_factory->getAreaFrac()[0]->const_array(mfi);
        w_afrac_y = w_factory->getAreaFrac()[1]->const_array(mfi);
        w_afrac_z = w_factory->getAreaFrac()[2]->const_array(mfi);
    }

    // Store unweighted flux densities on open faces.
    // Inline with 2nd order for efficiency
    if (horiz_adv_type == AdvType::Centered_2nd && vert_adv_type == AdvType::Centered_2nd)
    {
        // Fluxes for x-momentum
        ParallelFor(bxx_grown[0], bxx_grown[1], bxx_grown[2],
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (u_type != FabType::covered) {
                Real m_avg = myhalf * (rho_u(i,j,k) * mf_uy_inv(i,j,0) + rho_u(i-1,j,k) * mf_uy_inv(i-1,j,0));
                if (u_type == FabType::regular) {
                    flx_u_arr[0](i,j,k) = myhalf * m_avg * (u(i-1,j,k) + u(i,j,k));
                } else { // singlevalued
                    const bool open = u_afrac_x(i,j,k) > zero && !u_cflag(i-1,j,k).isCovered() && !u_cflag(i,j,k).isCovered();
                    const Real u_f = (!u_cflag(i-1,j,k).isRegular() || !u_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? u(i-1,j,k) : u(i,j,k))
                        : myhalf * (u(i-1,j,k) + u(i,j,k));
                    flx_u_arr[0](i,j,k) = open ? m_avg * u_f : zero;
                }
            } else {
                flx_u_arr[0](i,j,k) = zero;
            }
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (u_type != FabType::covered) {
                Real m_avg = myhalf * (rho_v(i,j,k) * mf_vx_inv(i,j,0) + rho_v(i-1,j,k) * mf_vx_inv(i-1,j,0));
                if (u_type == FabType::regular) {
                    flx_u_arr[1](i,j,k) = myhalf * m_avg * (u(i,j-1,k) + u(i,j,k));
                } else { // singlevalued
                    const bool open = u_afrac_y(i,j,k) > zero && !u_cflag(i,j-1,k).isCovered() && !u_cflag(i,j,k).isCovered();
                    const Real u_f = (!u_cflag(i,j-1,k).isRegular() || !u_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? u(i,j-1,k) : u(i,j,k))
                        : myhalf * (u(i,j-1,k) + u(i,j,k));
                    flx_u_arr[1](i,j,k) = open ? m_avg * u_f : zero;
                }
            } else {
                flx_u_arr[1](i,j,k) = zero;
            }
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (u_type != FabType::covered) {
                Real m_avg = myhalf * (omega(i,j,k) + omega(i-1,j,k));
                if (u_type == FabType::regular) {
                    flx_u_arr[2](i,j,k) = myhalf * m_avg * (u(i,j,k-1) + u(i,j,k));
                } else { // singlevalued
                    const bool open = u_afrac_z(i,j,k) > zero && !u_cflag(i,j,k-1).isCovered() && !u_cflag(i,j,k).isCovered();
                    const Real u_f = (!u_cflag(i,j,k-1).isRegular() || !u_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? u(i,j,k-1) : u(i,j,k))
                        : myhalf * (u(i,j,k-1) + u(i,j,k));
                    flx_u_arr[2](i,j,k) = open ? m_avg * u_f : zero;
                }
            } else {
                flx_u_arr[2](i,j,k) = zero;
            }
        });
        // Fluxes for y-momentum
        ParallelFor(bxy_grown[0], bxy_grown[1], bxy_grown[2],
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (v_type != FabType::covered) {
                Real m_avg = myhalf * (rho_u(i,j,k) * mf_uy_inv(i,j,0) + rho_u(i,j-1,k) * mf_uy_inv(i,j-1,0));
                if (v_type == FabType::regular) {
                    flx_v_arr[0](i,j,k) = myhalf * m_avg * (v(i-1,j,k) + v(i,j,k));
                } else { // singlevalued
                    const bool open = v_afrac_x(i,j,k) > zero && !v_cflag(i-1,j,k).isCovered() && !v_cflag(i,j,k).isCovered();
                    const Real v_f = (!v_cflag(i-1,j,k).isRegular() || !v_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? v(i-1,j,k) : v(i,j,k))
                        : myhalf * (v(i-1,j,k) + v(i,j,k));
                    flx_v_arr[0](i,j,k) = open ? m_avg * v_f : zero;
                }
            } else {
                flx_v_arr[0](i,j,k) = zero;
            }
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (v_type != FabType::covered) {
                Real m_avg = myhalf * (rho_v(i,j,k) * mf_vx_inv(i,j,0) + rho_v(i,j-1,k) * mf_vx_inv(i,j-1,0));
                if (v_type == FabType::regular) {
                    flx_v_arr[1](i,j,k) = myhalf * m_avg * (v(i,j-1,k) + v(i,j,k));
                } else { // singlevalued
                    const bool open = v_afrac_y(i,j,k) > zero && !v_cflag(i,j-1,k).isCovered() && !v_cflag(i,j,k).isCovered();
                    const Real v_f = (!v_cflag(i,j-1,k).isRegular() || !v_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? v(i,j-1,k) : v(i,j,k))
                        : myhalf * (v(i,j-1,k) + v(i,j,k));
                    flx_v_arr[1](i,j,k) = open ? m_avg * v_f : zero;
                }
            } else {
                flx_v_arr[1](i,j,k) = zero;
            }
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (v_type != FabType::covered) {
                Real m_avg = myhalf * (omega(i,j,k) + omega(i,j-1,k));
                if (v_type == FabType::regular) {
                    flx_v_arr[2](i,j,k) = myhalf * m_avg * (v(i,j,k-1) + v(i,j,k));
                } else { // singlevalued
                    const bool open = v_afrac_z(i,j,k) > zero && !v_cflag(i,j,k-1).isCovered() && !v_cflag(i,j,k).isCovered();
                    const Real v_f = (!v_cflag(i,j,k-1).isRegular() || !v_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? v(i,j,k-1) : v(i,j,k))
                        : myhalf * (v(i,j,k-1) + v(i,j,k));
                    flx_v_arr[2](i,j,k) = open ? m_avg * v_f : zero;
                }
            } else {
                flx_v_arr[2](i,j,k) = zero;
            }
        });
        // Fluxes for z-momentum
        ParallelFor(bxz_grown[0], bxz_grown[1], bxz_grown[2],
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (w_type != FabType::covered) {
                Real m_avg = myhalf * (rho_u(i,j,k) + rho_u(i,j, k-1)) * mf_uy_inv(i,j,0);
                if (w_type == FabType::regular) {
                    flx_w_arr[0](i,j,k) = myhalf * m_avg * (w(i-1,j,k) + w(i,j,k));
                } else { // singlevalued
                    const bool open = w_afrac_x(i,j,k) > zero && !w_cflag(i-1,j,k).isCovered() && !w_cflag(i,j,k).isCovered();
                    const Real w_f = (!w_cflag(i-1,j,k).isRegular() || !w_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? w(i-1,j,k) : w(i,j,k))
                        : myhalf * (w(i-1,j,k) + w(i,j,k));
                    flx_w_arr[0](i,j,k) = open ? m_avg * w_f : zero;
                }
            } else {
                flx_w_arr[0](i,j,k) = zero;
            }
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (w_type != FabType::covered) {
                Real m_avg = myhalf * (rho_v(i,j,k) + rho_v(i,j,k-1)) * mf_vx_inv(i,j,0);
                if (w_type == FabType::regular) {
                    flx_w_arr[1](i,j,k) = myhalf * m_avg * (w(i,j-1,k) + w(i,j,k));
                } else { // singlevalued
                    const bool open = w_afrac_y(i,j,k) > zero && !w_cflag(i,j-1,k).isCovered() && !w_cflag(i,j,k).isCovered();
                    const Real w_f = (!w_cflag(i,j-1,k).isRegular() || !w_cflag(i,j,k).isRegular())
                        ? ((m_avg >= zero) ? w(i,j-1,k) : w(i,j,k))
                        : myhalf * (w(i,j-1,k) + w(i,j,k));
                    flx_w_arr[1](i,j,k) = open ? m_avg * w_f : zero;
                }
            } else {
                flx_w_arr[1](i,j,k) = zero;
            }
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (w_type != FabType::covered) {
                if (w_type == FabType::regular) {
                    flx_w_arr[2](i,j,k) = (k == lo_z_face || k == hi_z_face+1)
                        ? omega(i,j,k) * w(i,j,k)
                        : fourth * (omega(i,j,k) + omega(i,j,k-1)) * (w(i,j,k) + w(i,j,k-1));
                } else { // singlevalued
                    if (k == lo_z_face || k == hi_z_face+1) {
                        flx_w_arr[2](i,j,k) = (w_afrac_z(i,j,k) > zero) ? omega(i,j,k) * w(i,j,k) : zero;
                    } else {
                        const bool open = w_afrac_z(i,j,k) > zero && !w_cflag(i,j,k-1).isCovered() && !w_cflag(i,j,k).isCovered();
                        const Real m_avg = myhalf * (omega(i,j,k) + omega(i,j,k-1));
                        const Real w_f = (!w_cflag(i,j,k-1).isRegular() || !w_cflag(i,j,k).isRegular())
                            ? ((m_avg >= zero) ? w(i,j,k-1) : w(i,j,k))
                            : myhalf * (w(i,j,k-1) + w(i,j,k));
                        flx_w_arr[2](i,j,k) = open ? m_avg * w_f : zero;
                    }
                }
            } else {
                flx_w_arr[2](i,j,k) = zero;
            }
        });

    // Template higher order methods
    } else {

        if (horiz_adv_type == AdvType::Centered_2nd) {
            EBAdvectionSrcForMomVert<CENTERED2>(bxx_grown, bxy_grown, bxz_grown,
                                                rho_u, rho_v, omega, u, v, w,
                                                u_type, v_type, w_type,
                                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                                mf_uy_inv, mf_vx_inv,
                                                horiz_upw_frac, vert_upw_frac, vert_adv_type,
                                                flx_u_arr, flx_v_arr, flx_w_arr,
                                                lo_z_face, hi_z_face);
        } else if (horiz_adv_type == AdvType::Upwind_3rd) {
            EBAdvectionSrcForMomVert<UPWIND3>(  bxx_grown, bxy_grown, bxz_grown,
                                                rho_u, rho_v, omega, u, v, w,
                                                u_type, v_type, w_type,
                                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                                mf_uy_inv, mf_vx_inv,
                                                horiz_upw_frac, vert_upw_frac, vert_adv_type,
                                                flx_u_arr, flx_v_arr, flx_w_arr,
                                                lo_z_face, hi_z_face);
        } else if (horiz_adv_type == AdvType::Centered_4th) {
            EBAdvectionSrcForMomVert<CENTERED4>(bxx_grown, bxy_grown, bxz_grown,
                                                rho_u, rho_v, omega, u, v, w,
                                                u_type, v_type, w_type,
                                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                                mf_uy_inv, mf_vx_inv,
                                                horiz_upw_frac, vert_upw_frac, vert_adv_type,
                                                flx_u_arr, flx_v_arr, flx_w_arr,
                                                lo_z_face, hi_z_face);
        } else if (horiz_adv_type == AdvType::Upwind_5th) {
            EBAdvectionSrcForMomVert<UPWIND5>(  bxx_grown, bxy_grown, bxz_grown,
                                                rho_u, rho_v, omega, u, v, w,
                                                u_type, v_type, w_type,
                                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                                mf_uy_inv, mf_vx_inv,
                                                horiz_upw_frac, vert_upw_frac, vert_adv_type,
                                                flx_u_arr, flx_v_arr, flx_w_arr,
                                                lo_z_face, hi_z_face);
        } else if (horiz_adv_type == AdvType::Centered_6th) {
            EBAdvectionSrcForMomVert<CENTERED6>(bxx_grown, bxy_grown, bxz_grown,
                                                rho_u, rho_v, omega, u, v, w,
                                                u_type, v_type, w_type,
                                                u_cflag, u_afrac_x, u_afrac_y, u_afrac_z,
                                                v_cflag, v_afrac_x, v_afrac_y, v_afrac_z,
                                                w_cflag, w_afrac_x, w_afrac_y, w_afrac_z,
                                                mf_uy_inv, mf_vx_inv,
                                                horiz_upw_frac, vert_upw_frac, vert_adv_type,
                                                flx_u_arr, flx_v_arr, flx_w_arr,
                                                lo_z_face, hi_z_face);
        } else {
            AMREX_ASSERT_WITH_MESSAGE(false, "Unknown advection scheme!");
        }
    } // horiz_adv_type

    // Update momentum RHS using advective-form divergence on EB singlevalued fabs
    // so non-solenoidal staggered dual-volume mass fluxes on 3-D curved/tilted cut
    // surfaces preserve constant states and satisfy the Discrete Maximum Principle,
    // while reducing identically to conservative flux form in regular fluid cells.
    if (u_type == FabType::covered) {

        ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            rho_u_rhs(i, j, k) = zero;
        });

    } else if (u_type == FabType::regular) {

        ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            Real mfsq = mf_ux(i,j,0) * mf_uy(i,j,0);
            rho_u_rhs(i, j, k) = - ( (flx_u_arr[0](i+1, j  , k  ) - flx_u_arr[0](i, j, k)) * dxInv * mfsq
                                    + (flx_u_arr[1](i  , j+1, k  ) - flx_u_arr[1](i, j, k)) * dyInv * mfsq
                                    + (flx_u_arr[2](i  , j  , k+1) - flx_u_arr[2](i, j, k)) * dzInv );
        });

    } else if (u_type == FabType::singlevalued) {

        ParallelFor(bxx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (u_vfrac(i,j,k) > zero && !u_cflag(i,j,k).isCovered()) {
                Real mfsq = mf_ux(i,j,0) * mf_uy(i,j,0);

                const Real axm = (u_afrac_x(i  ,j,k) > zero && !u_cflag(i-1,j,k).isCovered()) ? u_afrac_x(i  ,j,k) : zero;
                const Real axp = (u_afrac_x(i+1,j,k) > zero && !u_cflag(i+1,j,k).isCovered()) ? u_afrac_x(i+1,j,k) : zero;
                const Real aym = (u_afrac_y(i,j  ,k) > zero && !u_cflag(i,j-1,k).isCovered()) ? u_afrac_y(i,j  ,k) : zero;
                const Real ayp = (u_afrac_y(i,j+1,k) > zero && !u_cflag(i,j+1,k).isCovered()) ? u_afrac_y(i,j+1,k) : zero;
                const Real azm = (u_afrac_z(i,j,k  ) > zero && !u_cflag(i,j,k-1).isCovered()) ? u_afrac_z(i,j,k  ) : zero;
                const Real azp = (u_afrac_z(i,j,k+1) > zero && !u_cflag(i,j,k+1).isCovered()) ? u_afrac_z(i,j,k+1) : zero;

                const Real mxm = myhalf * (rho_u(i-1,j,k) * mf_uy_inv(i-1,j,0) + rho_u(i  ,j,k) * mf_uy_inv(i  ,j,0));
                const Real mxp = myhalf * (rho_u(i  ,j,k) * mf_uy_inv(i  ,j,0) + rho_u(i+1,j,k) * mf_uy_inv(i+1,j,0));
                const Real mym = myhalf * (rho_v(i,j  ,k) * mf_vx_inv(i,j  ,0) + rho_v(i-1,j  ,k) * mf_vx_inv(i-1,j  ,0));
                const Real myp = myhalf * (rho_v(i,j+1,k) * mf_vx_inv(i,j+1,0) + rho_v(i-1,j+1,k) * mf_vx_inv(i-1,j+1,0));
                const Real mzm = myhalf * (omega(i,j,k  ) + omega(i-1,j,k  ));
                const Real mzp = myhalf * (omega(i,j,k+1) + omega(i-1,j,k+1));

                const Real div_f = ( (axp * flx_u_arr[0](i+1, j  , k  ) - axm * flx_u_arr[0](i, j, k)) * dxInv * mfsq
                                   + (ayp * flx_u_arr[1](i  , j+1, k  ) - aym * flx_u_arr[1](i, j, k)) * dyInv * mfsq
                                   + (azp * flx_u_arr[2](i  , j  , k+1) - azm * flx_u_arr[2](i, j, k)) * dzInv );
                const Real div_m = ( (axp * mxp - axm * mxm) * dxInv * mfsq
                                   + (ayp * myp - aym * mym) * dyInv * mfsq
                                   + (azp * mzp - azm * mzm) * dzInv );

                rho_u_rhs(i, j, k) = -(div_f - u(i, j, k) * div_m) / u_vfrac(i, j, k);
            } else {
                rho_u_rhs(i, j, k) = zero;
            }
        });
    } // u_type

    if (v_type == FabType::covered) {

        ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            rho_v_rhs(i, j, k) = zero;
        });

    } else if (v_type == FabType::regular) {

        ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            Real mfsq = mf_vx(i,j,0) * mf_vy(i,j,0);
            rho_v_rhs(i, j, k) = - ( (flx_v_arr[0](i+1, j  , k  ) - flx_v_arr[0](i, j, k)) * dxInv * mfsq
                                    + (flx_v_arr[1](i  , j+1, k  ) - flx_v_arr[1](i, j, k)) * dyInv * mfsq
                                    + (flx_v_arr[2](i  , j  , k+1) - flx_v_arr[2](i, j, k)) * dzInv );
        });

    } else if (v_type == FabType::singlevalued) {

        ParallelFor(bxy, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (v_vfrac(i,j,k) > zero && !v_cflag(i,j,k).isCovered()) {
                Real mfsq = mf_vx(i,j,0) * mf_vy(i,j,0);

                const Real axm = (v_afrac_x(i  ,j,k) > zero && !v_cflag(i-1,j,k).isCovered()) ? v_afrac_x(i  ,j,k) : zero;
                const Real axp = (v_afrac_x(i+1,j,k) > zero && !v_cflag(i+1,j,k).isCovered()) ? v_afrac_x(i+1,j,k) : zero;
                const Real aym = (v_afrac_y(i,j  ,k) > zero && !v_cflag(i,j-1,k).isCovered()) ? v_afrac_y(i,j  ,k) : zero;
                const Real ayp = (v_afrac_y(i,j+1,k) > zero && !v_cflag(i,j+1,k).isCovered()) ? v_afrac_y(i,j+1,k) : zero;
                const Real azm = (v_afrac_z(i,j,k  ) > zero && !v_cflag(i,j,k-1).isCovered()) ? v_afrac_z(i,j,k  ) : zero;
                const Real azp = (v_afrac_z(i,j,k+1) > zero && !v_cflag(i,j,k+1).isCovered()) ? v_afrac_z(i,j,k+1) : zero;

                const Real mxm = myhalf * (rho_u(i  ,j,k) * mf_uy_inv(i  ,j,0) + rho_u(i  ,j-1,k) * mf_uy_inv(i  ,j-1,0));
                const Real mxp = myhalf * (rho_u(i+1,j,k) * mf_uy_inv(i+1,j,0) + rho_u(i+1,j-1,k) * mf_uy_inv(i+1,j-1,0));
                const Real mym = myhalf * (rho_v(i,j  ,k) * mf_vx_inv(i,j  ,0) + rho_v(i,j-1,k) * mf_vx_inv(i,j-1,0));
                const Real myp = myhalf * (rho_v(i,j+1,k) * mf_vx_inv(i,j+1,0) + rho_v(i,j  ,k) * mf_vx_inv(i,j  ,0));
                const Real mzm = myhalf * (omega(i,j,k  ) + omega(i,j-1,k  ));
                const Real mzp = myhalf * (omega(i,j,k+1) + omega(i,j-1,k+1));

                const Real div_f = ( (axp * flx_v_arr[0](i+1, j  , k  ) - axm * flx_v_arr[0](i, j, k)) * dxInv * mfsq
                                   + (ayp * flx_v_arr[1](i  , j+1, k  ) - aym * flx_v_arr[1](i, j, k)) * dyInv * mfsq
                                   + (azp * flx_v_arr[2](i  , j  , k+1) - azm * flx_v_arr[2](i, j, k)) * dzInv );
                const Real div_m = ( (axp * mxp - axm * mxm) * dxInv * mfsq
                                   + (ayp * myp - aym * mym) * dyInv * mfsq
                                   + (azp * mzp - azm * mzm) * dzInv );

                rho_v_rhs(i, j, k) = -(div_f - v(i, j, k) * div_m) / v_vfrac(i, j, k);
            } else {
                rho_v_rhs(i, j, k) = zero;
            }
        });
    } // v_type

    if (w_type == FabType::covered) {

        ParallelFor(bxz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            rho_w_rhs(i, j, k) = zero;
        });

    } else if (w_type == FabType::regular) {

        ParallelFor(bxz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            Real mfsq = mf_mx(i,j,0) * mf_my(i,j,0);
            rho_w_rhs(i, j, k) = - ( (flx_w_arr[0](i+1, j  , k  ) - flx_w_arr[0](i, j, k)) * dxInv * mfsq
                                    + (flx_w_arr[1](i  , j+1, k  ) - flx_w_arr[1](i, j, k)) * dyInv * mfsq
                                    + (flx_w_arr[2](i  , j  , k+1) - flx_w_arr[2](i, j, k)) * dzInv );
        });

    } else if (w_type == FabType::singlevalued) {

        ParallelFor(bxz, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (w_vfrac(i,j,k) > zero && !w_cflag(i,j,k).isCovered()) {
                Real mfsq = mf_mx(i,j,0) * mf_my(i,j,0);

                const Real axm = (w_afrac_x(i  ,j,k) > zero && !w_cflag(i-1,j,k).isCovered()) ? w_afrac_x(i  ,j,k) : zero;
                const Real axp = (w_afrac_x(i+1,j,k) > zero && !w_cflag(i+1,j,k).isCovered()) ? w_afrac_x(i+1,j,k) : zero;
                const Real aym = (w_afrac_y(i,j  ,k) > zero && !w_cflag(i,j-1,k).isCovered()) ? w_afrac_y(i,j  ,k) : zero;
                const Real ayp = (w_afrac_y(i,j+1,k) > zero && !w_cflag(i,j+1,k).isCovered()) ? w_afrac_y(i,j+1,k) : zero;
                const Real azm = (w_afrac_z(i,j,k  ) > zero && (k   == lo_z_face || k   == hi_z_face+1 || !w_cflag(i,j,k-1).isCovered())) ? w_afrac_z(i,j,k  ) : zero;
                const Real azp = (w_afrac_z(i,j,k+1) > zero && (k+1 == lo_z_face || k+1 == hi_z_face+1 || !w_cflag(i,j,k+1).isCovered())) ? w_afrac_z(i,j,k+1) : zero;

                const Real mxm = myhalf * (rho_u(i  ,j,k) + rho_u(i  ,j,k-1)) * mf_uy_inv(i  ,j,0);
                const Real mxp = myhalf * (rho_u(i+1,j,k) + rho_u(i+1,j,k-1)) * mf_uy_inv(i+1,j,0);
                const Real mym = myhalf * (rho_v(i,j  ,k) + rho_v(i,j  ,k-1)) * mf_vx_inv(i,j  ,0);
                const Real myp = myhalf * (rho_v(i,j+1,k) + rho_v(i,j+1,k-1)) * mf_vx_inv(i,j+1,0);
                const Real mzm = (k   == lo_z_face || k   == hi_z_face+1) ? omega(i,j,k  ) : myhalf * (omega(i,j,k  ) + omega(i,j,k-1));
                const Real mzp = (k+1 == lo_z_face || k+1 == hi_z_face+1) ? omega(i,j,k+1) : myhalf * (omega(i,j,k+1) + omega(i,j,k  ));

                const Real div_f = ( (axp * flx_w_arr[0](i+1, j  , k  ) - axm * flx_w_arr[0](i, j, k)) * dxInv * mfsq
                                   + (ayp * flx_w_arr[1](i  , j+1, k  ) - aym * flx_w_arr[1](i, j, k)) * dyInv * mfsq
                                   + (azp * flx_w_arr[2](i  , j  , k+1) - azm * flx_w_arr[2](i, j, k)) * dzInv );
                const Real div_m = ( (axp * mxp - axm * mxm) * dxInv * mfsq
                                   + (ayp * myp - aym * mym) * dyInv * mfsq
                                   + (azp * mzp - azm * mzm) * dzInv );

                rho_w_rhs(i, j, k) = -(div_f - w(i, j, k) * div_m) / w_vfrac(i, j, k);
            } else {
                rho_w_rhs(i, j, k) = zero;
            }
        });
    } // w_type

}
