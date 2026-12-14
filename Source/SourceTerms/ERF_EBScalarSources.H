#ifndef ERF_EB_SCALAR_SOURCES_H_
#define ERF_EB_SCALAR_SOURCES_H_

#include <cmath>
#include <string>

#include <AMReX_EBFabFactory.H>
#include <AMReX_EBCellFlag.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Reduce.H>

#include <ERF_Constants.H>
#include <ERF_DataStruct.H>
#include <ERF_EB.H>
#include <ERF_IndexDefines.H>

namespace erf_eb_floor_and_bg_detail {

struct ZloAndBgMaskConfig {
    amrex::Real zlo_th_flux   = amrex::Real(0.0);
    amrex::Real zlo_qv_flux   = amrex::Real(0.0);
    amrex::Real zlo_scal_flux = amrex::Real(0.0);

    int n_zlo_th_win   = 1;
    int n_zlo_qv_win   = 1;
    int n_zlo_scal_win = 1;

    amrex::GpuArray<amrex::Real, 16> zlo_th_win{};
    amrex::GpuArray<amrex::Real, 16> zlo_qv_win{};
    amrex::GpuArray<amrex::Real, 16> zlo_scal_win{};

    amrex::Real bg_source_z_min   = amrex::Real(-1.0e30);
    amrex::Real bg_source_z_taper = amrex::Real(0.06);

    bool any_zlo_configured = false;
};

inline const ZloAndBgMaskConfig& get_config ()
{
    static ZloAndBgMaskConfig cfg = []() {
        ZloAndBgMaskConfig c;
        amrex::ParmParse pp("erf");

        pp.query("zlo_th_flux",   c.zlo_th_flux);
        pp.query("zlo_qv_flux",   c.zlo_qv_flux);
        pp.query("zlo_scal_flux", c.zlo_scal_flux);

        auto read_win = [&](const char* key_win, const char* key_on, const char* key_off,
                            int& n_win, amrex::GpuArray<amrex::Real, 16>& win)
        {
            const int nw = pp.countval(key_win);
            if (nw > 0) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nw % 2 == 0 && nw <= 16,
                    std::string(key_win) + " must provide pairs of (t_on t_off), at most 8 pairs");
                amrex::Vector<amrex::Real> tmp(nw);
                pp.getarr(key_win, tmp, 0, nw);
                n_win = nw / 2;
                for (int m = 0; m < nw; ++m) { win[m] = tmp[m]; }
            } else {
                amrex::Real t_on  = amrex::Real(0.0);
                amrex::Real t_off = amrex::Real(1.0e30);
                pp.query(key_on,  t_on);
                pp.query(key_off, t_off);
                n_win  = 1;
                win[0] = t_on;
                win[1] = t_off;
            }
        };

        read_win("zlo_th_flux_windows",   "zlo_th_flux_t_on",   "zlo_th_flux_t_off",
                 c.n_zlo_th_win,   c.zlo_th_win);
        read_win("zlo_qv_flux_windows",   "zlo_qv_flux_t_on",   "zlo_qv_flux_t_off",
                 c.n_zlo_qv_win,   c.zlo_qv_win);
        read_win("zlo_scal_flux_windows", "zlo_scal_flux_t_on", "zlo_scal_flux_t_off",
                 c.n_zlo_scal_win, c.zlo_scal_win);

        pp.query("bg_source_z_min",   c.bg_source_z_min);
        pp.query("bg_source_z_taper", c.bg_source_z_taper);

        c.any_zlo_configured = (c.zlo_th_flux   != amrex::Real(0.0)) ||
                               (c.zlo_qv_flux   != amrex::Real(0.0)) ||
                               (c.zlo_scal_flux != amrex::Real(0.0));
        return c;
    }();
    return cfg;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real eval_bg_z_mask (amrex::Real z, amrex::Real z_min, amrex::Real z_taper) noexcept
{
    if (z_min <= amrex::Real(-1.0e20)) {
        return amrex::Real(1.0);
    }
    const amrex::Real half_t = amrex::Real(0.5) * amrex::max(z_taper, amrex::Real(1.0e-12));
    if (z <= z_min - half_t) {
        return amrex::Real(0.0);
    }
    if (z >= z_min + half_t) {
        return amrex::Real(1.0);
    }
    constexpr amrex::Real pi_val = amrex::Real(3.14159265358979323846);
    const amrex::Real s = (z - (z_min - half_t)) / (amrex::Real(2.0) * half_t);
    return amrex::Real(0.5) * (amrex::Real(1.0) - std::cos(pi_val * s));
}

} // namespace erf_eb_floor_and_bg_detail

/**
 * Inject prescribed time-scheduled EB cut-cell scalar fluxes (theta, qv, passive scalar),
 * optional time-scheduled lower-surface (zlo) scalar fluxes on open fluid floor faces,
 * optional zero-net-drift composite volume sink, and height-maskable background scalar
 * gradient production (-rho * bg_mask(z) * (w * dphi/dz + v * dphi/dy)).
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
    const auto& zcfg = erf_eb_floor_and_bg_detail::get_config();

    if (!ebChoice.has_eb_scalar_or_bg_sources() && !zcfg.any_zlo_configured) {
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
    const amrex::Real f_qv   = (use_eb && has_moisture) ? ebChoice.qv_flux_at_time(stage_time)   : amrex::Real(0.0);
    const amrex::Real f_scal = (use_eb && has_scalar)   ? ebChoice.scal_flux_at_time(stage_time) : amrex::Real(0.0);

    const amrex::Real ramp = ebChoice.eb_flux_ramp_time;
    const amrex::Real f_zlo_th = (zcfg.zlo_th_flux != amrex::Real(0.0))
        ? zcfg.zlo_th_flux * EBChoice::eval_window_weight(stage_time, zcfg.n_zlo_th_win, zcfg.zlo_th_win, ramp)
        : amrex::Real(0.0);
    const amrex::Real f_zlo_qv = (has_moisture && zcfg.zlo_qv_flux != amrex::Real(0.0))
        ? zcfg.zlo_qv_flux * EBChoice::eval_window_weight(stage_time, zcfg.n_zlo_qv_win, zcfg.zlo_qv_win, ramp)
        : amrex::Real(0.0);
    const amrex::Real f_zlo_scal = (has_scalar && zcfg.zlo_scal_flux != amrex::Real(0.0))
        ? zcfg.zlo_scal_flux * EBChoice::eval_window_weight(stage_time, zcfg.n_zlo_scal_win, zcfg.zlo_scal_win, ramp)
        : amrex::Real(0.0);

    const bool any_eb_flux  = (f_th != amrex::Real(0.0)) ||
                              (f_qv != amrex::Real(0.0)) ||
                              (f_scal != amrex::Real(0.0));
    const bool any_zlo_flux = (f_zlo_th != amrex::Real(0.0)) ||
                              (f_zlo_qv != amrex::Real(0.0)) ||
                              (f_zlo_scal != amrex::Real(0.0));

    // Compute exact composite multi-level ratios:
    //   eb_area_per_mass  = (sum rho*A_eb)    / (sum rho*dV*vfrac)
    //   zlo_area_per_mass = (sum rho*A_floor) / (sum rho*dV*vfrac)
    amrex::Real eb_area_per_mass  = amrex::Real(0.0);
    amrex::Real zlo_area_per_mass = amrex::Real(0.0);

    if ((any_eb_flux || any_zlo_flux) && ebChoice.eb_zero_net_scalar_flux) {
        amrex::Real local_rho_barea = amrex::Real(0.0);
        amrex::Real local_rho_farea = amrex::Real(0.0);
        amrex::Real local_rho_dvol  = amrex::Real(0.0);

        for (int lev = 0; lev <= finest_level; ++lev) {
            const amrex::EBFArrayBoxFactory* ebf =
                (solverChoice.terrain_type == TerrainType::EB && lev < static_cast<int>(eb_fact_vec.size()))
                ? eb_fact_vec[lev] : nullptr;

            const amrex::MultiFab& cons_mf = (lev == level) ? cons_lev : vars_new[lev][Vars::cons];
            const amrex::MultiFab* fmask_mf = (lev < finest_level) ? fine_mask[lev+1].get() : nullptr;

            const auto dx_lev = geom_vec[lev].CellSizeArray();
            const amrex::Real dx_l  = dx_lev[0];
            const amrex::Real dy_l  = dx_lev[1];
            const amrex::Real dz_l  = dx_lev[2];
            const amrex::Real vol_l = dx_l * dy_l * dz_l;
            const int klo_lev       = geom_vec[lev].Domain().smallEnd(2);

            amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpSum> reduce_op;
            amrex::ReduceData<amrex::Real, amrex::Real, amrex::Real> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

            for (amrex::MFIter mfi(cons_mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
                const amrex::Box& bx = mfi.tilebox();
                const auto cons_arr  = cons_mf.const_array(mfi);
                const auto mask_arr  = (fmask_mf != nullptr) ? fmask_mf->const_array(mfi)
                                                             : amrex::Array4<const amrex::Real>{};
                const bool has_fmask = (fmask_mf != nullptr);

                if (ebf != nullptr) {
                    const auto& flag_fab = ebf->getMultiEBCellFlagFab()[mfi];
                    const amrex::FabType ftype = flag_fab.getType(bx);
                    if (ftype == amrex::FabType::covered) { continue; }

                    if (ftype == amrex::FabType::singlevalued) {
                        const auto cfg_arr   = flag_fab.const_array();
                        const auto vfrac_arr = ebf->getVolFrac().const_array(mfi);
                        const auto ax_arr    = ebf->getAreaFrac()[0]->const_array(mfi);
                        const auto ay_arr    = ebf->getAreaFrac()[1]->const_array(mfi);
                        const auto az_arr    = ebf->getAreaFrac()[2]->const_array(mfi);

                        reduce_op.eval(bx, reduce_data,
                        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                        {
                            if (cfg_arr(i,j,k).isCovered()) {
                                return {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                            }
                            const amrex::Real wmask = has_fmask ? mask_arr(i,j,k) : amrex::Real(1.0);
                            if (wmask <= amrex::Real(0.0)) {
                                return {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                            }
                            const amrex::Real rho = cons_arr(i,j,k,Rho_comp);
                            const amrex::Real dm  = wmask * rho * vol_l * vfrac_arr(i,j,k);
                            amrex::Real dq_eb  = amrex::Real(0.0);
                            amrex::Real dq_zlo = amrex::Real(0.0);
                            if (cfg_arr(i,j,k).isSingleValued()) {
                                const amrex::Real adx = (ax_arr(i,j,k) - ax_arr(i+1,j,k)) * dy_l * dz_l;
                                const amrex::Real ady = (ay_arr(i,j,k) - ay_arr(i,j+1,k)) * dx_l * dz_l;
                                const amrex::Real adz = (az_arr(i,j,k) - az_arr(i,j,k+1)) * dx_l * dy_l;
                                const amrex::Real barea = std::sqrt(adx*adx + ady*ady + adz*adz);
                                dq_eb = wmask * rho * barea;
                            }
                            if (k == klo_lev) {
                                dq_zlo = wmask * rho * (dx_l * dy_l * az_arr(i,j,k));
                            }
                            return {dq_eb, dq_zlo, dm};
                        });
                    } else {
                        reduce_op.eval(bx, reduce_data,
                        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                        {
                            const amrex::Real wmask = has_fmask ? mask_arr(i,j,k) : amrex::Real(1.0);
                            if (wmask <= amrex::Real(0.0)) {
                                return {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                            }
                            const amrex::Real rho = cons_arr(i,j,k,Rho_comp);
                            const amrex::Real dm  = wmask * rho * vol_l;
                            const amrex::Real dq_zlo = (k == klo_lev) ? (wmask * rho * dx_l * dy_l) : amrex::Real(0.0);
                            return {amrex::Real(0.0), dq_zlo, dm};
                        });
                    }
                } else {
                    reduce_op.eval(bx, reduce_data,
                    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
                    {
                        const amrex::Real wmask = has_fmask ? mask_arr(i,j,k) : amrex::Real(1.0);
                        if (wmask <= amrex::Real(0.0)) {
                            return {amrex::Real(0.0), amrex::Real(0.0), amrex::Real(0.0)};
                        }
                        const amrex::Real rho = cons_arr(i,j,k,Rho_comp);
                        const amrex::Real dm  = wmask * rho * vol_l;
                        const amrex::Real dq_zlo = (k == klo_lev) ? (wmask * rho * dx_l * dy_l) : amrex::Real(0.0);
                        return {amrex::Real(0.0), dq_zlo, dm};
                    });
                }
            }

            ReduceTuple hv = reduce_data.value(reduce_op);
            local_rho_barea += amrex::get<0>(hv);
            local_rho_farea += amrex::get<1>(hv);
            local_rho_dvol  += amrex::get<2>(hv);
        }

        amrex::Real sums[3] = {local_rho_barea, local_rho_farea, local_rho_dvol};
        amrex::ParallelDescriptor::ReduceRealSum(sums, 3);
        if (sums[2] > amrex::Real(0.0)) {
            eb_area_per_mass  = sums[0] / sums[2];
            zlo_area_per_mass = sums[1] / sums[2];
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

    if (!any_eb_flux && !any_zlo_flux && !do_bg) {
        return;
    }

    const auto dx_arr = fine_geom.CellSizeArray();
    const amrex::Real dx  = dx_arr[0];
    const amrex::Real dy  = dx_arr[1];
    const amrex::Real dz  = dx_arr[2];
    const amrex::Real vol = dx * dy * dz;
    const amrex::Real z_lo_cur = fine_geom.ProbLo(2);
    const int klo_cur          = fine_geom.Domain().smallEnd(2);

    const amrex::Real bg_z_min   = zcfg.bg_source_z_min;
    const amrex::Real bg_z_taper = zcfg.bg_source_z_taper;

    const amrex::Real sink_th   = f_th   * eb_area_per_mass + f_zlo_th   * zlo_area_per_mass;
    const amrex::Real sink_scal = f_scal * eb_area_per_mass + f_zlo_scal * zlo_area_per_mass;
    const amrex::Real sink_qv   = f_qv   * eb_area_per_mass + f_zlo_qv   * zlo_area_per_mass;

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

                    const amrex::Real rho    = cons_arr(i,j,k,Rho_comp);
                    const amrex::Real v_cc   = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                    const amrex::Real w_cc   = amrex::Real(0.5) * (w_arr(i,j,k) + w_arr(i,j,k+1));
                    const amrex::Real z_cc   = z_lo_cur + (k + amrex::Real(0.5)) * dz;
                    const amrex::Real bg_wgt = erf_eb_floor_and_bg_detail::eval_bg_z_mask(z_cc, bg_z_min, bg_z_taper);

                    amrex::Real eb_geom_fac = amrex::Real(0.0);
                    if (any_eb_flux && cfg_arr(i,j,k).isSingleValued()) {
                        const amrex::Real adx = (ax_arr(i,j,k) - ax_arr(i+1,j,k)) * dy * dz;
                        const amrex::Real ady = (ay_arr(i,j,k) - ay_arr(i,j+1,k)) * dx * dz;
                        const amrex::Real adz = (az_arr(i,j,k) - az_arr(i,j,k+1)) * dx * dy;
                        const amrex::Real barea = std::sqrt(adx*adx + ady*ady + adz*adz);
                        eb_geom_fac = barea / (vol * vf);
                    }

                    const amrex::Real zlo_geom_fac = (any_zlo_flux && k == klo_cur)
                        ? (az_arr(i,j,k) / (dz * vf)) : amrex::Real(0.0);

                    src_arr(i,j,k,RhoTheta_comp) += rho * (
                        f_th * eb_geom_fac + f_zlo_th * zlo_geom_fac - sink_th
                        - bg_wgt * (w_cc * bg_th_dz + v_cc * bg_th_dy));
                    if (has_scalar) {
                        src_arr(i,j,k,RhoScalar_comp) += rho * (
                            f_scal * eb_geom_fac + f_zlo_scal * zlo_geom_fac - sink_scal
                            - bg_wgt * (w_cc * bg_sc_dz + v_cc * bg_sc_dy));
                    }
                    if (has_moisture) {
                        src_arr(i,j,k,RhoQ1_comp) += rho * (
                            f_qv * eb_geom_fac + f_zlo_qv * zlo_geom_fac - sink_qv
                            - bg_wgt * (w_cc * bg_qv_dz + v_cc * bg_qv_dy));
                    }
                });
            } else {
                // Regular fluid box
                amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const amrex::Real rho    = cons_arr(i,j,k,Rho_comp);
                    const amrex::Real v_cc   = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                    const amrex::Real w_cc   = amrex::Real(0.5) * (w_arr(i,j,k) + w_arr(i,j,k+1));
                    const amrex::Real z_cc   = z_lo_cur + (k + amrex::Real(0.5)) * dz;
                    const amrex::Real bg_wgt = erf_eb_floor_and_bg_detail::eval_bg_z_mask(z_cc, bg_z_min, bg_z_taper);

                    const amrex::Real zlo_geom_fac = (any_zlo_flux && k == klo_cur)
                        ? (amrex::Real(1.0) / dz) : amrex::Real(0.0);

                    src_arr(i,j,k,RhoTheta_comp) += rho * (
                        f_zlo_th * zlo_geom_fac - sink_th
                        - bg_wgt * (w_cc * bg_th_dz + v_cc * bg_th_dy));
                    if (has_scalar) {
                        src_arr(i,j,k,RhoScalar_comp) += rho * (
                            f_zlo_scal * zlo_geom_fac - sink_scal
                            - bg_wgt * (w_cc * bg_sc_dz + v_cc * bg_sc_dy));
                    }
                    if (has_moisture) {
                        src_arr(i,j,k,RhoQ1_comp) += rho * (
                            f_zlo_qv * zlo_geom_fac - sink_qv
                            - bg_wgt * (w_cc * bg_qv_dz + v_cc * bg_qv_dy));
                    }
                });
            }
        } else {
            // Non-EB background gradient production + optional zlo flux
            amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const amrex::Real rho    = cons_arr(i,j,k,Rho_comp);
                const amrex::Real v_cc   = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));
                const amrex::Real w_cc   = amrex::Real(0.5) * (w_arr(i,j,k) + w_arr(i,j,k+1));
                const amrex::Real z_cc   = z_lo_cur + (k + amrex::Real(0.5)) * dz;
                const amrex::Real bg_wgt = erf_eb_floor_and_bg_detail::eval_bg_z_mask(z_cc, bg_z_min, bg_z_taper);

                const amrex::Real zlo_geom_fac = (any_zlo_flux && k == klo_cur)
                    ? (amrex::Real(1.0) / dz) : amrex::Real(0.0);

                src_arr(i,j,k,RhoTheta_comp) += rho * (
                    f_zlo_th * zlo_geom_fac - sink_th
                    - bg_wgt * (w_cc * bg_th_dz + v_cc * bg_th_dy));
                if (has_scalar) {
                    src_arr(i,j,k,RhoScalar_comp) += rho * (
                        f_zlo_scal * zlo_geom_fac - sink_scal
                        - bg_wgt * (w_cc * bg_sc_dz + v_cc * bg_sc_dy));
                }
                if (has_moisture) {
                    src_arr(i,j,k,RhoQ1_comp) += rho * (
                        f_zlo_qv * zlo_geom_fac - sink_qv
                        - bg_wgt * (w_cc * bg_qv_dz + v_cc * bg_qv_dy));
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

                const amrex::Real rho  = cons_arr(i,j,k,Rho_comp);
                const amrex::Real dm   = wmask * rho * vol_l * vf;
                const amrex::Real u_cc = amrex::Real(0.5) * (u_arr(i,j,k) + u_arr(i+1,j,k));
                const amrex::Real v_cc = amrex::Real(0.5) * (v_arr(i,j,k) + v_arr(i,j+1,k));

                amrex::Real c_z = amrex::Real(0.0);
                if (has_shear) {
                    const amrex::Real z_cc = z0_l + (k + amrex::Real(0.5)) * dz_l;
                    c_z = std::cos(kz_shear * (z_cc - z_lo_dom));
                }

                return {dm * u_cc, dm * v_cc, dm,
                        dm * u_cc * c_z, dm * v_cc * c_z, dm * c_z * c_z};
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
    if (sums[2] <= amrex::Real(0.0)) {
        return;
    }

    const amrex::Real u_mean = sums[0] / sums[2];
    const amrex::Real v_mean = sums[1] / sums[2];
    const amrex::Real inv_tau = amrex::Real(1.0) / ebChoice.eb_vel_tau;
    const amrex::Real ax_drive = (ebChoice.eb_u_target - u_mean) * inv_tau;
    const amrex::Real ay_drive = (ebChoice.eb_v_target - v_mean) * inv_tau;

    amrex::Real ax_shear = amrex::Real(0.0);
    amrex::Real ay_shear = amrex::Real(0.0);
    if (has_shear && sums[5] > amrex::Real(0.0)) {
        const amrex::Real u_cos_amp = sums[3] / sums[5];
        const amrex::Real v_cos_amp = sums[4] / sums[5];
        const amrex::Real inv_stau  = amrex::Real(1.0) / ebChoice.eb_shear_tau;
        ax_shear = (ebChoice.eb_shear_u_amp - u_cos_amp) * inv_stau;
        ay_shear = (ebChoice.eb_shear_v_amp - v_cos_amp) * inv_stau;
    }

    const amrex::EBFArrayBoxFactory* ebf_cur =
        (solverChoice.terrain_type == TerrainType::EB && level < static_cast<int>(eb_fact_vec.size()))
        ? eb_fact_vec[level] : nullptr;
    const amrex::Real dz_cur = geom_vec[level].CellSize(2);
    const amrex::Real z0_cur = geom_vec[level].ProbLo(2);

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for (amrex::MFIter mfi(cons_lev, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        if (ebf_cur != nullptr && ebf_cur->getMultiEBCellFlagFab()[mfi].getType(mfi.tilebox()) == amrex::FabType::covered) {
            continue;
        }

        const amrex::Box& xbx = mfi.tilebox(amrex::IntVect(1,0,0));
        const amrex::Box& ybx = mfi.tilebox(amrex::IntVect(0,1,0));

        const auto cons_arr = cons_lev.const_array(mfi);
        const auto xsrc_arr = xmom_src.array(mfi);
        const auto ysrc_arr = ymom_src.array(mfi);

        const auto ax_arr = (ebf_cur != nullptr) ? ebf_cur->getAreaFrac()[0]->const_array(mfi)
                                                 : amrex::Array4<const amrex::Real>{};
        const auto ay_arr = (ebf_cur != nullptr) ? ebf_cur->getAreaFrac()[1]->const_array(mfi)
                                                 : amrex::Array4<const amrex::Real>{};
        const bool has_af = (ebf_cur != nullptr);

        amrex::ParallelFor(xbx, ybx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (has_af && ax_arr(i,j,k) <= amrex::Real(0.0)) { return; }
            const amrex::Real rho_f = amrex::Real(0.5) * (cons_arr(i-1,j,k,Rho_comp) + cons_arr(i,j,k,Rho_comp));
            amrex::Real a_tot = ax_drive;
            if (has_shear) {
                const amrex::Real z_cc = z0_cur + (k + amrex::Real(0.5)) * dz_cur;
                a_tot += ax_shear * std::cos(kz_shear * (z_cc - z_lo_dom));
            }
            xsrc_arr(i,j,k) += rho_f * a_tot;
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (has_af && ay_arr(i,j,k) <= amrex::Real(0.0)) { return; }
            const amrex::Real rho_f = amrex::Real(0.5) * (cons_arr(i,j-1,k,Rho_comp) + cons_arr(i,j,k,Rho_comp));
            amrex::Real a_tot = ay_drive;
            if (has_shear) {
                const amrex::Real z_cc = z0_cur + (k + amrex::Real(0.5)) * dz_cur;
                a_tot += ay_shear * std::cos(kz_shear * (z_cc - z_lo_dom));
            }
            ysrc_arr(i,j,k) += rho_f * a_tot;
        });
    }
}

#endif
