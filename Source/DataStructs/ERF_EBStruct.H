#ifndef ERF_EB_STRUCT_H_
#define ERF_EB_STRUCT_H_

#include <cmath>
#include <string>
#include <iostream>

#include <AMReX_Array.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_Gpu.H>
#include <AMReX_Vector.H>

/**
 * @brief Boundary condition model applied on embedded-boundary surfaces.
 */
enum struct EBBoundaryType {
    SlipWall, NoSlipWall, SurfaceLayer
};

/**
 * @brief Embedded-boundary stress component indices.
 */
enum EBTauType {
    tau_eb13, tau_eb23
};

/**
 * @brief Grid centering used for embedded-boundary data.
 */
enum EBGridType {
    xface, yface, zface
};

/**
 * Container holding EB-related choices
 */

struct EBChoice {
  public:
    /**
     * @brief Read embedded-boundary options from the input parameter database.
     * @param pp_prefix ParmParse prefix for the ERF input namespace.
     * @param requires_cover Force eb_cover_zero_area_faces on (a level projects every step: the
     *        projection does not constrain momentum on faces of zero CC area fraction).
     */
    void init_params (std::string pp_prefix, bool requires_cover)
    {
        amrex::ParmParse pp(pp_prefix);

        static std::string eb_boundary_type_string = "NoSlipWall";
        pp.queryAdd("eb_boundary_type",eb_boundary_type_string);

        if (!eb_boundary_type_string.compare("SlipWall")) {
            eb_boundary_type = EBBoundaryType::SlipWall;
        } else if (!eb_boundary_type_string.compare("NoSlipWall")) {
            eb_boundary_type = EBBoundaryType::NoSlipWall;
        } else if (!eb_boundary_type_string.compare("SurfaceLayer")) {
            eb_boundary_type = EBBoundaryType::SurfaceLayer;
        } else {
            amrex::Error("Don't know this eb_boundary_type");
        }

        const bool given = pp.query("eb_cover_zero_area_faces", eb_cover_zero_area_faces);
        if (requires_cover) {
            if (given && !eb_cover_zero_area_faces) {
                amrex::Abort("erf.eb_cover_zero_area_faces = false is not allowed with Anelastic or "
                             "PseudoIncompressible levels");
            }
            eb_cover_zero_area_faces = true;
        }

        // Prescribed time-scheduled kinematic scalar fluxes across EB cut-cell faces:
        //   eb_th_flux   [K m/s]         -> injected into RhoTheta_comp
        //   eb_qv_flux   [(kg/kg) m/s]   -> injected into RhoQ1_comp (qv)
        //   eb_scal_flux [scalar m/s]    -> injected into RhoScalar_comp
        pp.query("eb_th_flux",   eb_th_flux);
        pp.query("eb_qv_flux",   eb_qv_flux);
        pp.query("eb_scal_flux", eb_scal_flux);
        pp.query("eb_flux_ramp_time", eb_flux_ramp_time);
        pp.query("eb_zero_net_scalar_flux", eb_zero_net_scalar_flux);

        auto read_windows = [&](const char* key_win, const char* key_on, const char* key_off,
                                int& n_win, amrex::GpuArray<amrex::Real, 2*max_eb_flux_windows>& win)
        {
            const int nw = pp.countval(key_win);
            if (nw > 0) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nw % 2 == 0 && nw <= 2*max_eb_flux_windows,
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

        read_windows("eb_th_flux_windows",   "eb_th_flux_t_on",   "eb_th_flux_t_off",
                     n_th_windows,   th_windows);
        read_windows("eb_qv_flux_windows",   "eb_qv_flux_t_on",   "eb_qv_flux_t_off",
                     n_qv_windows,   qv_windows);
        read_windows("eb_scal_flux_windows", "eb_scal_flux_t_on", "eb_scal_flux_t_off",
                     n_scal_windows, scal_windows);

        // Homogeneous background scalar gradients for periodic scalar turbulence:
        // adds -rho * (w * dphi/dz + v * dphi/dy) on fluid cells so Flux-OFF windows
        // sustain a stationary -5/3 Obukhov-Corrsin baseline cascade.
        pp.query("bg_dtheta_dz", bg_dtheta_dz);
        pp.query("bg_dtheta_dy", bg_dtheta_dy);
        pp.query("bg_dqv_dz",    bg_dqv_dz);
        pp.query("bg_dqv_dy",    bg_dqv_dy);
        pp.query("bg_dscal_dz",  bg_dscal_dz);
        pp.query("bg_dscal_dy",  bg_dscal_dy);

        // Optional fluid-volume-weighted bulk velocity + periodic Kolmogorov sinusoidal
        // vertical wind shear controller: U_target(z) = eb_u_target + eb_shear_u_amp * cos(2*pi*mode*(z-z_lo)/L_z)
        pp.query("eb_drive_mean_vel", eb_drive_mean_vel);
        pp.query("eb_u_target",       eb_u_target);
        pp.query("eb_v_target",       eb_v_target);
        pp.query("eb_vel_tau",        eb_vel_tau);
        eb_shear_tau = eb_vel_tau;
        pp.query("eb_shear_u_amp",    eb_shear_u_amp);
        pp.query("eb_shear_v_amp",    eb_shear_v_amp);
        pp.query("eb_shear_mode",     eb_shear_mode);
        pp.query("eb_shear_tau",      eb_shear_tau);
        if (eb_drive_mean_vel) {
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(eb_vel_tau > amrex::Real(0.0) && eb_shear_tau > amrex::Real(0.0),
                "erf.eb_vel_tau and erf.eb_shear_tau must be positive when erf.eb_drive_mean_vel = true");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(eb_shear_mode >= 1,
                "erf.eb_shear_mode must be >= 1");
        }
    }

    [[nodiscard]] static AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real eval_window_weight (amrex::Real t, int n_win,
                                    const amrex::GpuArray<amrex::Real, 16>& win,
                                    amrex::Real ramp) noexcept
    {
        constexpr amrex::Real pi_val = amrex::Real(3.14159265358979323846);
        amrex::Real w_max = amrex::Real(0.0);
        for (int m = 0; m < n_win; ++m) {
            const amrex::Real t_on  = win[2*m];
            const amrex::Real t_off = win[2*m + 1];
            if (t_off <= t_on) { continue; }
            amrex::Real wm = amrex::Real(0.0);
            if (ramp <= amrex::Real(0.0)) {
                wm = (t >= t_on && t < t_off) ? amrex::Real(1.0) : amrex::Real(0.0);
            } else {
                const amrex::Real half_r = amrex::Real(0.5) * ramp;
                amrex::Real w_on = amrex::Real(1.0);
                if (t <= t_on - half_r) {
                    w_on = amrex::Real(0.0);
                } else if (t < t_on + half_r) {
                    const amrex::Real s = (t - (t_on - half_r)) / ramp;
                    w_on = amrex::Real(0.5) * (amrex::Real(1.0) - std::cos(pi_val * s));
                }
                amrex::Real w_off = amrex::Real(1.0);
                if (t >= t_off + half_r) {
                    w_off = amrex::Real(0.0);
                } else if (t > t_off - half_r) {
                    const amrex::Real s = (t - (t_off - half_r)) / ramp;
                    w_off = amrex::Real(0.5) * (amrex::Real(1.0) + std::cos(pi_val * s));
                }
                wm = w_on * w_off;
            }
            if (wm > w_max) { w_max = wm; }
        }
        return w_max;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real th_flux_at_time (amrex::Real t) const noexcept
    {
        if (eb_th_flux == amrex::Real(0.0)) { return amrex::Real(0.0); }
        return eb_th_flux * eval_window_weight(t, n_th_windows, th_windows, eb_flux_ramp_time);
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real qv_flux_at_time (amrex::Real t) const noexcept
    {
        if (eb_qv_flux == amrex::Real(0.0)) { return amrex::Real(0.0); }
        return eb_qv_flux * eval_window_weight(t, n_qv_windows, qv_windows, eb_flux_ramp_time);
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real scal_flux_at_time (amrex::Real t) const noexcept
    {
        if (eb_scal_flux == amrex::Real(0.0)) { return amrex::Real(0.0); }
        return eb_scal_flux * eval_window_weight(t, n_scal_windows, scal_windows, eb_flux_ramp_time);
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    bool has_eb_scalar_or_bg_sources () const noexcept
    {
        return (eb_th_flux   != amrex::Real(0.0)) ||
               (eb_qv_flux   != amrex::Real(0.0)) ||
               (eb_scal_flux != amrex::Real(0.0)) ||
               (bg_dtheta_dz != amrex::Real(0.0)) || (bg_dtheta_dy != amrex::Real(0.0)) ||
               (bg_dqv_dz    != amrex::Real(0.0)) || (bg_dqv_dy    != amrex::Real(0.0)) ||
               (bg_dscal_dz  != amrex::Real(0.0)) || (bg_dscal_dy  != amrex::Real(0.0));
    }

    /**
     * @brief Print the configured embedded-boundary options.
     */
    void display ()
    {
        amrex::Print() << "EB choices: " << std::endl;
        if (eb_boundary_type == EBBoundaryType::SlipWall) {
            amrex::Print() << "    eb_boundary_type        : SlipWall" << std::endl;
        } else if (eb_boundary_type == EBBoundaryType::NoSlipWall) {
            amrex::Print() << "    eb_boundary_type        : NoSlipWall" << std::endl;
        } else if (eb_boundary_type == EBBoundaryType::SurfaceLayer) {
            amrex::Print() << "    eb_boundary_type        : SurfaceLayer" << std::endl;
        }
        amrex::Print() << "    eb_cover_zero_area_faces: " << (eb_cover_zero_area_faces ? "true" : "false")
                       << std::endl;
        if (has_eb_scalar_or_bg_sources()) {
            amrex::Print() << "    eb_th_flux              : " << eb_th_flux << std::endl;
            amrex::Print() << "    eb_qv_flux              : " << eb_qv_flux << std::endl;
            amrex::Print() << "    eb_scal_flux            : " << eb_scal_flux << std::endl;
            amrex::Print() << "    eb_flux_ramp_time       : " << eb_flux_ramp_time << std::endl;
            amrex::Print() << "    eb_zero_net_scalar_flux : " << (eb_zero_net_scalar_flux ? "true" : "false") << std::endl;
            amrex::Print() << "    bg_dtheta_dz / dy       : " << bg_dtheta_dz << " / " << bg_dtheta_dy << std::endl;
            amrex::Print() << "    bg_dqv_dz    / dy       : " << bg_dqv_dz    << " / " << bg_dqv_dy    << std::endl;
            amrex::Print() << "    bg_dscal_dz  / dy       : " << bg_dscal_dz  << " / " << bg_dscal_dy  << std::endl;
        }
        if (eb_drive_mean_vel) {
            amrex::Print() << "    eb_drive_mean_vel       : true (U=" << eb_u_target
                           << ", V=" << eb_v_target << ", tau=" << eb_vel_tau << ")" << std::endl;
            if (eb_shear_u_amp != amrex::Real(0.0) || eb_shear_v_amp != amrex::Real(0.0)) {
                amrex::Print() << "    eb_shear_amp (U, V)     : (" << eb_shear_u_amp
                               << ", " << eb_shear_v_amp << "), mode=" << eb_shear_mode
                               << ", tau=" << eb_shear_tau << std::endl;
            }
        }
    }

    static constexpr int max_eb_flux_windows = 8;

    EBBoundaryType eb_boundary_type = EBBoundaryType::SlipWall;
    bool eb_cover_zero_area_faces = false;

    amrex::Real eb_th_flux   = amrex::Real(0.0);
    amrex::Real eb_qv_flux   = amrex::Real(0.0);
    amrex::Real eb_scal_flux = amrex::Real(0.0);
    amrex::Real eb_flux_ramp_time = amrex::Real(0.0);
    bool eb_zero_net_scalar_flux  = false;

    int n_th_windows   = 1;
    int n_qv_windows   = 1;
    int n_scal_windows = 1;
    amrex::GpuArray<amrex::Real, 2*max_eb_flux_windows> th_windows{};
    amrex::GpuArray<amrex::Real, 2*max_eb_flux_windows> qv_windows{};
    amrex::GpuArray<amrex::Real, 2*max_eb_flux_windows> scal_windows{};

    amrex::Real bg_dtheta_dz = amrex::Real(0.0);
    amrex::Real bg_dtheta_dy = amrex::Real(0.0);
    amrex::Real bg_dqv_dz    = amrex::Real(0.0);
    amrex::Real bg_dqv_dy    = amrex::Real(0.0);
    amrex::Real bg_dscal_dz  = amrex::Real(0.0);
    amrex::Real bg_dscal_dy  = amrex::Real(0.0);

    bool eb_drive_mean_vel     = false;
    amrex::Real eb_u_target    = amrex::Real(0.0);
    amrex::Real eb_v_target    = amrex::Real(0.0);
    amrex::Real eb_vel_tau     = amrex::Real(1.0);
    amrex::Real eb_shear_u_amp = amrex::Real(0.0);
    amrex::Real eb_shear_v_amp = amrex::Real(0.0);
    int         eb_shear_mode  = 1;
    amrex::Real eb_shear_tau   = amrex::Real(1.0);
};

/**
 * @var EBChoice::eb_boundary_type
 * @brief Boundary condition model applied on embedded-boundary surfaces.
 *
 * @var EBChoice::eb_cover_zero_area_faces
 * @brief Cover FC EB cells at faces with zero CC area fraction (forced on with a projection).
 */
#endif
