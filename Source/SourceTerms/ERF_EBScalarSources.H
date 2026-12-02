#ifndef ERF_EB_SCALAR_SOURCES_H_
#define ERF_EB_SCALAR_SOURCES_H_

#include <cmath>

#include <AMReX_EBFabFactory.H>
#include <AMReX_EBCellFlag.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Reduce.H>

#include <ERF_Constants.H>
#include <ERF_DataStruct.H>
#include <ERF_EB.H>
#include <ERF_IndexDefines.H>

/**
 * Inject prescribed time-scheduled EB cut-cell scalar fluxes (theta, qv, passive scalar),
 * optional zero-net-drift composite volume sink for triply periodic domains, and
 * homogeneous background scalar gradient production (-rho * (w * dphi/dz + v * dphi/dy)).
 */
AMREX_INLINE void
AddEBScalarAndGradientSources (int level,
                               int finest_level,
                               amrex::Real stage_time,
                               amrex::MultiFab& cc_src,
                               const amrex::MultiFab& cons_lev,
                               const amrex::MultiFab& yvel_lev,
                               const amrex::MultiFab& zvel_lev,
                               const amrex::Geometry& fine_geom,
                               const SolverChoice& solverChoice,
                               const amrex::Vector<amrex::Geometry>& geom_vec,
                               const amrex::Vector<amrex::Vector<amrex::MultiFab>>& vars_new,
                               const amrex::Vector<std::unique_ptr<amrex::MultiFab>>& fine_mask,
                               const amrex::Vector<const amrex::EBFArrayBoxFactory*>& eb_fact_vec)
{
    BL_PROFILE("AddEBScalarAndGradientSources");

    const EBChoice ebChoice = solverChoice.ebChoice;
    if (!ebChoice.has_eb_scalar_or_bg_sources()) {
        return;
    }

    const bool use_eb = (solverChoice.terrain_type == TerrainType::EB) &&
                        (level < static_cast<int>(eb_fact_vec.size())) &&
                        (eb_fact_vec[level] != nullptr);
    const bool has_moisture = (solverChoice.moisture_type != MoistureType::None) &&
                              (cc_src.nComp() > RhoQ1_comp) &&
                              (cons_lev.nComp() > RhoQ1_comp);
    const bool has_scalar   = (cc_src.nComp() > RhoScalar_comp) &&
                              (cons_lev.nComp() > RhoScalar_comp);

    const amrex::Real f_th   = use_eb ? ebChoice.th_flux_at_time(stage_time)   : amrex::Real(0.0);
    const amrex::Real f_qv   = (use_eb && has_moisture) ? ebChoice.qv_flux_at_time(stage_time) : amrex::Real(0.0);
    const amrex::Real f_scal = (use_eb && has_scalar)   ? ebChoice.scal_flux_at_time(stage_time) : amrex::Real(0.0);

    const bool any_eb_flux = (f_th != amrex::Real(0.0)) ||
                             (f_qv != amrex::Real(0.0)) ||
                             (f_scal != amrex::Real(0.0));

    // Compute exact composite multi-level ratio (sum rho*A_eb) / (sum rho*dV*vfrac)
    // when zero-net-drift periodic sink is requested and at least one EB flux is active.
    amrex::Real sink_area_per_mass = amrex::Real(0.0);
    if (any_eb_flux && ebChoice.eb_zero_net_scalar_flux) {
        amrex::Real local_rho_barea = amrex::Real(0.0);
        amrex::Real local_rho_dvol  = amrex::Real(0.0);

        for (int lev = 0; lev <= finest_level; ++lev) {
            const amrex::EBFArrayBoxFactory* ebf = eb_fact_vec[lev];
            if (ebf == nullptr) { continue; }

            const amrex::MultiFab& cons_mf = (lev == level) ? cons_lev : vars_new[lev][Vars::cons];
            const amrex::MultiFab* fmask_mf = (lev < finest_level) ? fine_mask[lev+1].get() : nullptr;

            const auto dx_lev = geom_vec[lev].CellSizeArray();
            const amrex::Real dx_l = dx_lev[0];
            const amrex::Real dy_l = dx_lev[1];
            const amrex::Real dz_l = dx_lev[2];
            const amrex::Real vol_l = dx_l * dy_l * dz_l;

            const auto& flags_mf = ebf->getMultiEBCellFlagFab();
            const auto& vfrac_mf = ebf->getVolFrac();

            amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum> reduce_op;
            amrex::ReduceData<amrex::Real, amrex::Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

            for (amrex::MFIter mfi(cons_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const amrex::Box& bx = mfi.tilebox();
                const auto& flag_fab = flags_mf[mfi];
                const amrex::FabType ftype = flag_fab.getType(bx);
                if (ftype == amrex::FabType::covered) { continue; }

                const auto cons_arr  = cons_mf.const_array(mfi);
                const auto vfrac_arr = vfrac_mf.const_array(mfi);
                const auto mask_arr  = (fmask_mf != nullptr) ? fmask_mf->const_array(mfi)
                                                             : amrex::Array4<const amrex::Real>{};
                const bool has_fmask = (fmask_mf != nullptr);

                if (ftype == amrex::FabType::singlevalued) {
                    const auto cfg_arr = flag_fab.const_array();
                    const auto ax_arr  = ebf->getAreaFrac()[0]->const_array(mfi);
                    const auto ay_arr  = ebf->getAreaFrac()[1]->const_array(mfi);
                    const auto az_arr  = ebf->getAreaFrac()[2]->const_array(mfi);

                    reduce_op.eval(bx, reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                    {
                        if (cfg_arr(i,j,k).isCovered()) {
                            return {amrex::Real(0.0), amrex::Real(0.0)};
                        }
                        const amrex::Real wmask = has_fmask ? mask_arr(i,j,k) : amrex::Real(1.0);
                        if (wmask <= amrex::Real(0.0)) {
                            return {amrex::Real(0.0), amrex::Real(0.0)};
                        }
                        const amrex::Real rho = cons_arr(i,j,k,Rho_comp);
                        const amrex::Real dm  = wmask * rho * vol_l * vfrac_arr(i,j,k);
                        amrex::Real dq = amrex::Real(0.0);
                        if (cfg_arr(i,j,k).isSingleValued()) {
                            const amrex::Real adx = (ax_arr(i,j,k) - ax_arr(i+1,j,k)) * dy_l * dz_l;
                            const amrex::Real ady = (ay_arr(i,j,k) - ay_arr(i,j+1,k)) * dx_l * dz_l;
                            const amrex::Real adz = (az_arr(i,j,k) - az_arr(i,j,k+1)) * dx_l * dy_l;
                            const amrex::Real barea = std::sqrt(adx*adx + ady*ady + adz*adz);
                            dq = wmask * rho * barea;
                        }
                        return {dq, dm};
                    });
                } else {
                    reduce_op.eval(bx, reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                    {
                        const amrex::Real wmask = has_fmask ? mask_arr(i,j,k) : amrex::Real(1.0);
                        if (wmask <= amrex::Real(0.0)) {
                            return {amrex::Real(0.0), amrex::Real(0.0)};
                        }
                        const amrex::Real dm = wmask * cons_arr(i,j,k,Rho_comp) * vol_l;
                        return {amrex::Real(0.0), dm};
                    });
                }
            }

            ReduceTuple hv = reduce_data.value(reduce_op);
            local_rho_barea += amrex::get<0>(hv);
            local_rho_dvol  += amrex::get<1>(hv);
        }

        amrex::Real sums[2] = {local_rho_barea, local_rho_dvol};
        amrex::ParallelDescriptor::ReduceRealSum(sums, 2);
        if (sums[1] > amrex::Real(0.0)) {
            sink_area_per_mass = sums[0] / sums[1];
        }
    }

    const amrex::Real bg_th_dz = ebChoice.bg_dtheta_dz;
    const amrex::Real bg_th_dy = ebChoice.bg_dtheta_dy;
    const amrex::Real bg_qv_dz = has_moisture ? ebChoice.bg_dqv_dz : amrex::Real(0.0);
    const amrex::Real bg_qv_dy = has_moisture ? ebChoice.bg_dqv_dy : amrex::Real(0.0);
    const amrex::Real bg_sc_dz = has_scalar   ? ebChoice.bg_dscal_dz : amrex::Real(0.0);
    const amrex::Real bg_sc_dy = has_scalar   ? ebChoice.bg_dscal_dy : amrex::Real(0.0);

    const bool do_bg = (bg_th_dz != amrex::Real(0.0)) || (bg_th_dy != amrex::Real(0.0)) ||
                       (bg_qv_dz != amrex::Real(0.0)) || (bg_qv_dy != amrex::Real(0.0)) ||
                       (bg_sc_dz != amrex::Real(0.0)) || (bg_sc_dy != amrex::Real(0.0));

    if (!any_eb_flux && !do_bg) {
        return;
    }

    const auto dx_arr = fine_geom.CellSizeArray();
    const amrex::Real dx  = dx_arr[0];
    const amrex::Real dy  = dx_arr[1];
    const amrex::Real dz  = dx_arr[2];
    const amrex::Real vol = dx * dy * dz;

    const amrex::EBFArrayBoxFactory* ebf_cur = use_eb ? eb_fact_vec[level] : nullptr;

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (amrex::MFIter mfi(cc_src, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box& bx = mfi.tilebox();
        const auto src_arr  = cc_src.array(mfi);
        const auto cons_arr = cons_lev.const_array(mfi);
        const auto v_arr    = yvel_lev.const_array(mfi);
        const auto w_arr    = zvel_lev.const_array(mfi);

        if (use_eb) {
            const auto& flag_fab = ebf_cur->getMultiEBCellFlagFab()[mfi];
            const amrex::FabType ftype = flag_fab.getType(bx);
            if (ftype == amrex::FabType::covered) { continue; }

            if (ftype == amrex::FabType::singlevalued) {
                const auto cfg_arr   = flag_fab.const_array();
                const auto vfrac_arr = ebf_cur->getVolFrac().const_array(mfi);
                const auto ax_arr    = ebf_cur->getAreaFrac()[0]->const_array(mfi);
                const auto ay_arr    = ebf_cur->getAreaFrac()[1]->const_array(mfi);
                const auto az_arr    = ebf_cur->getAreaFrac()[2]->const_array(mfi);

                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    if (cfg_arr(i,j,k).isCovered()) { return; }
                    const amrex::Real vf = vfrac_arr(i,j,k);
                    if (vf <= amrex::Real(0.0)) { return; }

                    const amrex::Real rho  = cons_arr(i,j,k,Rho_comp);
                    const amrex::Real v_cc = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                    const amrex::Real w_cc = amrex::Real(0.5) * (w_arr(i,j,k) + w_arr(i,j,k+1));

                    amrex::Real eb_geom_fac = amrex::Real(0.0);
                    if (any_eb_flux && cfg_arr(i,j,k).isSingleValued()) {
                        const amrex::Real adx = (ax_arr(i,j,k) - ax_arr(i+1,j,k)) * dy * dz;
                        const amrex::Real ady = (ay_arr(i,j,k) - ay_arr(i,j+1,k)) * dx * dz;
                        const amrex::Real adz = (az_arr(i,j,k) - az_arr(i,j,k+1)) * dx * dy;
                        const amrex::Real barea = std::sqrt(adx*adx + ady*ady + adz*adz);
                        eb_geom_fac = barea / (vol * vf);
                    }

                    const amrex::Real net_fac = eb_geom_fac - sink_area_per_mass;

                    src_arr(i,j,k,RhoTheta_comp) += rho * (f_th * net_fac - (w_cc * bg_th_dz + v_cc * bg_th_dy));
                    if (has_scalar) {
                        src_arr(i,j,k,RhoScalar_comp) += rho * (f_scal * net_fac - (w_cc * bg_sc_dz + v_cc * bg_sc_dy));
                    }
                    if (has_moisture) {
                        src_arr(i,j,k,RhoQ1_comp) += rho * (f_qv * net_fac - (w_cc * bg_qv_dz + v_cc * bg_qv_dy));
                    }
                });
            } else {
                // Regular fluid box
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::Real rho  = cons_arr(i,j,k,Rho_comp);
                    const amrex::Real v_cc = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                    const amrex::Real w_cc = amrex::Real(0.5) * (w_arr(i,j,k) + w_arr(i,j,k+1));

                    src_arr(i,j,k,RhoTheta_comp) += rho * (-f_th * sink_area_per_mass - (w_cc * bg_th_dz + v_cc * bg_th_dy));
                    if (has_scalar) {
                        src_arr(i,j,k,RhoScalar_comp) += rho * (-f_scal * sink_area_per_mass - (w_cc * bg_sc_dz + v_cc * bg_sc_dy));
                    }
                    if (has_moisture) {
                        src_arr(i,j,k,RhoQ1_comp) += rho * (-f_qv * sink_area_per_mass - (w_cc * bg_qv_dz + v_cc * bg_qv_dy));
                    }
                });
            }
        } else {
            // Non-EB background gradient production
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const amrex::Real rho  = cons_arr(i,j,k,Rho_comp);
                const amrex::Real v_cc = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                const amrex::Real w_cc = amrex::Real(0.5) * (w_arr(i,j,k) + w_arr(i,j,k+1));

                src_arr(i,j,k,RhoTheta_comp) -= rho * (w_cc * bg_th_dz + v_cc * bg_th_dy);
                if (has_scalar) {
                    src_arr(i,j,k,RhoScalar_comp) -= rho * (w_cc * bg_sc_dz + v_cc * bg_sc_dy);
                }
                if (has_moisture) {
                    src_arr(i,j,k,RhoQ1_comp) -= rho * (w_cc * bg_qv_dz + v_cc * bg_qv_dy);
                }
            });
        }
    }
}

/**
 * Drive the composite fluid-volume-averaged horizontal velocity (<u>_fluid, <v>_fluid)
 * toward (eb_u_target, eb_v_target), plus optional periodic Kolmogorov sinusoidal vertical
 * wind shear (eb_shear_u_amp, eb_shear_v_amp) * cos(2*pi*mode*(z - z_lo)/L_z) projected
 * strictly onto the single vertical mode k_z = 2*pi*mode/L_z so all cascade modes evolve freely.
 */
AMREX_INLINE void
AddEBMeanVelDrivingSources (int level,
                            int finest_level,
                            amrex::MultiFab& xmom_src,
                            amrex::MultiFab& ymom_src,
                            const amrex::MultiFab& cons_lev,
                            const amrex::MultiFab& xvel_lev,
                            const amrex::MultiFab& yvel_lev,
                            const SolverChoice& solverChoice,
                            const amrex::Vector<amrex::Geometry>& geom_vec,
                            const amrex::Vector<amrex::Vector<amrex::MultiFab>>& vars_new,
                            const amrex::Vector<std::unique_ptr<amrex::MultiFab>>& fine_mask,
                            const amrex::Vector<const amrex::EBFArrayBoxFactory*>& eb_fact_vec)
{
    BL_PROFILE("AddEBMeanVelDrivingSources");

    const EBChoice ebChoice = solverChoice.ebChoice;
    if (!ebChoice.eb_drive_mean_vel) {
        return;
    }

    const bool has_shear = (ebChoice.eb_shear_u_amp != amrex::Real(0.0)) ||
                           (ebChoice.eb_shear_v_amp != amrex::Real(0.0));
    const amrex::Real z_lo_dom = geom_vec[0].ProbLo(2);
    const amrex::Real Lz_dom   = geom_vec[0].ProbHi(2) - z_lo_dom;
    const amrex::Real kz_shear = amrex::Real(2.0) * amrex::Real(3.14159265358979323846)
                               * static_cast<amrex::Real>(ebChoice.eb_shear_mode) / Lz_dom;

    amrex::Real local_ru  = amrex::Real(0.0);
    amrex::Real local_rv  = amrex::Real(0.0);
    amrex::Real local_rm  = amrex::Real(0.0);
    amrex::Real local_ruc = amrex::Real(0.0);
    amrex::Real local_rvc = amrex::Real(0.0);
    amrex::Real local_rc2 = amrex::Real(0.0);

    for (int lev = 0; lev <= finest_level; ++lev) {
        const amrex::EBFArrayBoxFactory* ebf = (lev < static_cast<int>(eb_fact_vec.size()))
                                             ? eb_fact_vec[lev] : nullptr;
        const amrex::MultiFab& cons_mf = (lev == level) ? cons_lev : vars_new[lev][Vars::cons];
        const amrex::MultiFab& xvel_mf = (lev == level) ? xvel_lev : vars_new[lev][Vars::xvel];
        const amrex::MultiFab& yvel_mf = (lev == level) ? yvel_lev : vars_new[lev][Vars::yvel];
        const amrex::MultiFab* fmask_mf = (lev < finest_level) ? fine_mask[lev+1].get() : nullptr;

        const auto dx_lev = geom_vec[lev].CellSizeArray();
        const amrex::Real dz_l  = dx_lev[2];
        const amrex::Real vol_l = dx_lev[0] * dx_lev[1] * dz_l;
        const amrex::Real z0_l  = geom_vec[lev].ProbLo(2);

        amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpSum,
                         amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpSum> reduce_op;
        amrex::ReduceData<amrex::Real, amrex::Real, amrex::Real,
                          amrex::Real, amrex::Real, amrex::Real> reduce_data(reduce_op);
        using ReduceTuple = typename decltype(reduce_data)::Type;

        for (amrex::MFIter mfi(cons_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const amrex::Box& bx = mfi.tilebox();
            if (ebf != nullptr && ebf->getMultiEBCellFlagFab()[mfi].getType(bx) == amrex::FabType::covered) {
                continue;
            }

            const auto cons_arr  = cons_mf.const_array(mfi);
            const auto u_arr     = xvel_mf.const_array(mfi);
            const auto v_arr     = yvel_mf.const_array(mfi);
            const auto vfrac_arr = (ebf != nullptr) ? ebf->getVolFrac().const_array(mfi)
                                                    : amrex::Array4<const amrex::Real>{};
            const auto mask_arr  = (fmask_mf != nullptr) ? fmask_mf->const_array(mfi)
                                                         : amrex::Array4<const amrex::Real>{};
            const bool has_vf    = (ebf != nullptr);
            const bool has_fmask = (fmask_mf != nullptr);

            reduce_op.eval(bx, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
            {
                const amrex::Real vf = has_vf ? vfrac_arr(i,j,k) : amrex::Real(1.0);
                if (vf <= amrex::Real(0.0)) {
                    return {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
                            amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                }
                const amrex::Real wmask = has_fmask ? mask_arr(i,j,k) : amrex::Real(1.0);
                if (wmask <= amrex::Real(0.0)) {
                    return {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0),
                            amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                }
                const amrex::Real dm   = wmask * cons_arr(i,j,k,Rho_comp) * vol_l * vf;
                const amrex::Real u_cc = amrex::Real(0.5) * (u_arr(i,j,k) + u_arr(i+1,j,k));
                const amrex::Real v_cc = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                amrex::Real cz = amrex::Real(0.0);
                if (has_shear) {
                    const amrex::Real z_cc = z0_l + (k + amrex::Real(0.5)) * dz_l;
                    cz = std::cos(kz_shear * (z_cc - z_lo_dom));
                }
                return {dm * u_cc, dm * v_cc, dm,
                        dm * u_cc * cz, dm * v_cc * cz, dm * cz * cz};
            });
        }

        ReduceTuple hv = reduce_data.value(reduce_op);
        local_ru  += amrex::get<0>(hv);
        local_rv  += amrex::get<1>(hv);
        local_rm  += amrex::get<2>(hv);
        local_ruc += amrex::get<3>(hv);
        local_rvc += amrex::get<4>(hv);
        local_rc2 += amrex::get<5>(hv);
    }

    amrex::Real sums[6] = {local_ru, local_rv, local_rm, local_ruc, local_rvc, local_rc2};
    amrex::ParallelDescriptor::ReduceRealSum(sums, 6);
    if (sums[2] <= amrex::Real(0.0)) { return; }

    const amrex::Real u_mean = sums[0] / sums[2];
    const amrex::Real v_mean = sums[1] / sums[2];
    const amrex::Real ax_mean_force = (ebChoice.eb_u_target - u_mean) / ebChoice.eb_vel_tau;
    const amrex::Real ay_mean_force = (ebChoice.eb_v_target - v_mean) / ebChoice.eb_vel_tau;

    amrex::Real ax_shear_force = amrex::Real(0.0);
    amrex::Real ay_shear_force = amrex::Real(0.0);
    if (has_shear && sums[5] > amrex::Real(0.0)) {
        const amrex::Real u_cos_amp = sums[3] / sums[5];
        const amrex::Real v_cos_amp = sums[4] / sums[5];
        ax_shear_force = (ebChoice.eb_shear_u_amp - u_cos_amp) / ebChoice.eb_shear_tau;
        ay_shear_force = (ebChoice.eb_shear_v_amp - v_cos_amp) / ebChoice.eb_shear_tau;
    }

    const amrex::Real z0_cur = geom_vec[level].ProbLo(2);
    const amrex::Real dz_cur = geom_vec[level].CellSize(2);

    const amrex::EBFArrayBoxFactory* ebf_cur =
        (solverChoice.terrain_type == TerrainType::EB && level < static_cast<int>(eb_fact_vec.size()))
        ? eb_fact_vec[level] : nullptr;

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (amrex::MFIter mfi(cons_lev, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const amrex::Box tbx = mfi.nodaltilebox(0);
        const amrex::Box tby = mfi.nodaltilebox(1);

        if (ebf_cur != nullptr &&
            ebf_cur->getMultiEBCellFlagFab()[mfi].getType(mfi.tilebox()) == amrex::FabType::covered) {
            continue;
        }

        const auto cons_arr = cons_lev.const_array(mfi);
        const auto xsrc_arr = xmom_src.array(mfi);
        const auto ysrc_arr = ymom_src.array(mfi);

        const bool is_sv = (ebf_cur != nullptr) &&
                           (ebf_cur->getMultiEBCellFlagFab()[mfi].getType(mfi.tilebox()) == amrex::FabType::singlevalued);
        const auto apx_arr = is_sv ? ebf_cur->getAreaFrac()[0]->const_array(mfi)
                                   : amrex::Array4<const amrex::Real>{};
        const auto apy_arr = is_sv ? ebf_cur->getAreaFrac()[1]->const_array(mfi)
                                   : amrex::Array4<const amrex::Real>{};

        amrex::ParallelFor(tbx, tby,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (is_sv && apx_arr(i,j,k) <= amrex::Real(0.0)) { return; }
            const amrex::Real rho_f = amrex::Real(0.5) * (cons_arr(i,j,k,Rho_comp) + cons_arr(i-1,j,k,Rho_comp));
            amrex::Real cz = amrex::Real(0.0);
            if (has_shear) {
                const amrex::Real z_cc = z0_cur + (k + amrex::Real(0.5)) * dz_cur;
                cz = std::cos(kz_shear * (z_cc - z_lo_dom));
            }
            xsrc_arr(i,j,k) += rho_f * (ax_mean_force + ax_shear_force * cz);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (is_sv && apy_arr(i,j,k) <= amrex::Real(0.0)) { return; }
            const amrex::Real rho_f = amrex::Real(0.5) * (cons_arr(i,j,k,Rho_comp) + cons_arr(i,j-1,k,Rho_comp));
            amrex::Real cz = amrex::Real(0.0);
            if (has_shear) {
                const amrex::Real z_cc = z0_cur + (k + amrex::Real(0.5)) * dz_cur;
                cz = std::cos(kz_shear * (z_cc - z_lo_dom));
            }
            ysrc_arr(i,j,k) += rho_f * (ay_mean_force + ay_shear_force * cz);
        });
    }
}

#endif
