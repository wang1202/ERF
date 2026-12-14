    ParmParse pp_prob("prob");
    Real U_0 = sc.ebChoice.eb_u_target; pp_prob.query("U_0", U_0);
    Real V_0 = sc.ebChoice.eb_v_target; pp_prob.query("V_0", V_0);
    Real W_0 = amrex::Real(0.0);        pp_prob.query("W_0", W_0);

    Real shear_u_amp = sc.ebChoice.eb_shear_u_amp; pp_prob.query("shear_u_amp", shear_u_amp);
    Real shear_v_amp = sc.ebChoice.eb_shear_v_amp; pp_prob.query("shear_v_amp", shear_v_amp);
    int  shear_mode  = sc.ebChoice.eb_shear_mode;  pp_prob.query("shear_mode",  shear_mode);

    bool use_log_law   = false;             pp_prob.query("use_log_law",   use_log_law);
    Real z0_rough      = amrex::Real(0.004); pp_prob.query("z0_rough",      z0_rough);
    Real canopy_height = amrex::Real(0.140); pp_prob.query("canopy_height", canopy_height);
    Real canopy_atten  = amrex::Real(0.35);  pp_prob.query("canopy_atten",  canopy_atten);

    const Real speed = std::sqrt(U_0 * U_0 + V_0 * V_0 + W_0 * W_0
                               + shear_u_amp * shear_u_amp + shear_v_amp * shear_v_amp);
    Real pert_amp = amrex::Real(0.06) * speed;
    pp_prob.query("pert_amp", pert_amp);

    const Real pi_val = amrex::Real(3.14159265358979323846);
    const Real two_pi = amrex::Real(2.0) * pi_val;
    const Real s_mode = static_cast<Real>(shear_mode);

    // Precompute normalization of log-law + canopy profile so domain bulk mean equals (U_0, V_0)
    Real inv_log_norm = amrex::Real(1.0);
    if (use_log_law) {
        const Real z_lo_h = geomdata.ProbLo(2);
        const Real dz_h   = geomdata.CellSize(2);
        const int  klo_h  = geomdata.Domain().smallEnd(2);
        const int  khi_h  = geomdata.Domain().bigEnd(2);
        const Real z0_safe = amrex::max(z0_rough, amrex::Real(1.0e-6));
        const Real hc_safe = amrex::max(canopy_height, amrex::Real(1.0e-6));
        Real g_sum = amrex::Real(0.0);
        int  n_k   = 0;
        for (int kk = klo_h; kk <= khi_h; ++kk) {
            const Real zr = (z_lo_h + (kk + amrex::Real(0.5)) * dz_h) - z_lo_h;
            const Real zh = zr / hc_safe;
            const Real gz = std::log(amrex::Real(1.0) + zr / z0_safe)
                          * (amrex::Real(1.0) - canopy_atten * std::exp(-zh * zh));
            g_sum += gz;
            ++n_k;
        }
        if (n_k > 0 && g_sum > amrex::Real(1.0e-12)) {
            inv_log_norm = static_cast<Real>(n_k) / g_sum;
        }
    }

    ParallelFor(xbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real* prob_lo = geomdata.ProbLo();
        const Real* prob_hi = geomdata.ProbHi();
        const Real* dx      = geomdata.CellSize();
        const Real Lx = prob_hi[0] - prob_lo[0];
        const Real Ly = prob_hi[1] - prob_lo[1];
        const Real Lz = prob_hi[2] - prob_lo[2];

        const Real x = prob_lo[0] + i * dx[0];
        const Real y = prob_lo[1] + (j + amrex::Real(0.5)) * dx[1];
        const Real z = prob_lo[2] + (k + amrex::Real(0.5)) * dx[2];
        const Real z_rel = amrex::max(amrex::Real(0.0), z - prob_lo[2]);

        if (use_log_law) {
            const Real z0_safe = amrex::max(z0_rough, amrex::Real(1.0e-6));
            const Real hc_safe = amrex::max(canopy_height, amrex::Real(1.0e-6));
            const Real zh = z_rel / hc_safe;
            const Real prof_fac = inv_log_norm * std::log(amrex::Real(1.0) + z_rel / z0_safe)
                                * (amrex::Real(1.0) - canopy_atten * std::exp(-zh * zh));
            // Wall-compatible envelope: 0 at z=0 (no-slip) and d/dz = 0 at z=Lz (free-slip lid)
            const Real env = std::sin(amrex::Real(0.5) * pi_val * z_rel / Lz);
            const Real du = pert_amp * env * (
                  amrex::Real(0.40) * std::sin(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.4))
                                    * std::cos(two_pi * amrex::Real(1.0) * x / Lx + amrex::Real(0.7))
                + amrex::Real(0.30) * std::sin(two_pi * amrex::Real(4.0) * y / Ly + amrex::Real(1.9))
                                    * std::cos(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(1.1))
                                    * std::cos(pi_val * amrex::Real(2.0) * z_rel / Lz)
                + amrex::Real(0.20) * std::cos(two_pi * amrex::Real(6.0) * y / Ly + amrex::Real(2.6))
                                    * std::sin(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(0.3))
                                    * std::cos(pi_val * amrex::Real(3.0) * z_rel / Lz)
                + amrex::Real(0.15) * std::sin(two_pi * amrex::Real(5.0) * x / Lx + amrex::Real(2.2))
                                    * std::sin(two_pi * amrex::Real(3.0) * y / Ly + amrex::Real(1.5)) );
            x_vel_pert(i, j, k) = U_0 * prof_fac + du;
        } else {
            const Real u_shear = shear_u_amp * std::cos(two_pi * s_mode * z_rel / Lz);
            const Real du = pert_amp * (
                  amrex::Real(0.45) * std::cos(two_pi * x / Lx + amrex::Real(0.3))
                                    * std::sin(two_pi * s_mode * z_rel / Lz)
                + amrex::Real(0.35) * std::sin(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.7))
                                    * std::cos(two_pi * amrex::Real(2.0) * z_rel / Lz + amrex::Real(1.2))
                + amrex::Real(0.20) * std::sin(two_pi * amrex::Real(3.0) * y / Ly + amrex::Real(2.4))
                                    * std::cos(two_pi * amrex::Real(4.0) * z_rel / Lz + amrex::Real(0.9)) );
            x_vel_pert(i, j, k) = U_0 + u_shear + du;
        }
    });

    ParallelFor(ybx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real* prob_lo = geomdata.ProbLo();
        const Real* prob_hi = geomdata.ProbHi();
        const Real* dx      = geomdata.CellSize();
        const Real Lx = prob_hi[0] - prob_lo[0];
        const Real Ly = prob_hi[1] - prob_lo[1];
        const Real Lz = prob_hi[2] - prob_lo[2];

        const Real x = prob_lo[0] + (i + amrex::Real(0.5)) * dx[0];
        const Real y = prob_lo[1] + j * dx[1];
        const Real z = prob_lo[2] + (k + amrex::Real(0.5)) * dx[2];
        const Real z_rel = amrex::max(amrex::Real(0.0), z - prob_lo[2]);

        if (use_log_law) {
            const Real z0_safe = amrex::max(z0_rough, amrex::Real(1.0e-6));
            const Real hc_safe = amrex::max(canopy_height, amrex::Real(1.0e-6));
            const Real zh = z_rel / hc_safe;
            const Real prof_fac = inv_log_norm * std::log(amrex::Real(1.0) + z_rel / z0_safe)
                                * (amrex::Real(1.0) - canopy_atten * std::exp(-zh * zh));
            const Real env = std::sin(amrex::Real(0.5) * pi_val * z_rel / Lz);
            const Real dv = pert_amp * env * (
                  amrex::Real(0.45) * std::sin(two_pi * amrex::Real(1.0) * x / Lx + amrex::Real(0.9))
                                    * std::cos(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(1.3))
                + amrex::Real(0.30) * std::cos(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(2.1))
                                    * std::sin(two_pi * amrex::Real(3.0) * y / Ly + amrex::Real(0.5))
                                    * std::cos(pi_val * amrex::Real(2.0) * z_rel / Lz)
                + amrex::Real(0.25) * std::sin(two_pi * amrex::Real(4.0) * x / Lx + amrex::Real(1.7))
                                    * std::cos(two_pi * amrex::Real(5.0) * y / Ly + amrex::Real(2.8)) );
            y_vel_pert(i, j, k) = V_0 * prof_fac + dv;
        } else {
            const Real v_shear = shear_v_amp * std::cos(two_pi * s_mode * z_rel / Lz);
            const Real dv = pert_amp * (
                  amrex::Real(0.50) * std::sin(two_pi * x / Lx + amrex::Real(0.8))
                                    * std::cos(two_pi * y / Ly + amrex::Real(1.4))
                + amrex::Real(0.35) * std::cos(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(2.1))
                                    * std::sin(two_pi * amrex::Real(2.0) * z_rel / Lz + amrex::Real(0.2))
                + amrex::Real(0.15) * std::sin(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(1.8)) );
            y_vel_pert(i, j, k) = V_0 + v_shear + dv;
        }
    });

    ParallelFor(zbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real* prob_lo = geomdata.ProbLo();
        const Real* prob_hi = geomdata.ProbHi();
        const Real* dx      = geomdata.CellSize();
        const Real Lx = prob_hi[0] - prob_lo[0];
        const Real Ly = prob_hi[1] - prob_lo[1];
        const Real Lz = prob_hi[2] - prob_lo[2];

        const Real x = prob_lo[0] + (i + amrex::Real(0.5)) * dx[0];
        const Real y = prob_lo[1] + (j + amrex::Real(0.5)) * dx[1];
        const Real z = prob_lo[2] + k * dx[2];
        const Real z_rel = amrex::Clamp(z - prob_lo[2], amrex::Real(0.0), Lz);

        if (use_log_law) {
            // Strictly vanishes at both z = 0 (no-slip floor) and z = Lz (free-slip lid)
            const Real dw = pert_amp * (
                  amrex::Real(0.40) * std::sin(pi_val * amrex::Real(1.0) * z_rel / Lz)
                                    * std::cos(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.6))
                                    * std::sin(two_pi * amrex::Real(1.0) * x / Lx + amrex::Real(1.2))
                + amrex::Real(0.35) * std::sin(pi_val * amrex::Real(2.0) * z_rel / Lz)
                                    * std::sin(two_pi * amrex::Real(4.0) * y / Ly + amrex::Real(2.0))
                                    * std::cos(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(0.4))
                + amrex::Real(0.25) * std::sin(pi_val * amrex::Real(3.0) * z_rel / Lz)
                                    * std::cos(two_pi * amrex::Real(5.0) * y / Ly + amrex::Real(1.1))
                                    * std::sin(two_pi * amrex::Real(4.0) * x / Lx + amrex::Real(2.5)) );
            z_vel_pert(i, j, k) = dw;
        } else {
            const Real dw = pert_amp * (
                  amrex::Real(0.60) * std::sin(two_pi * x / Lx + amrex::Real(0.3))
                                    * (amrex::Real(0.7) + amrex::Real(0.3) * std::cos(two_pi * y / Ly))
                + amrex::Real(0.40) * std::cos(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(1.7))
                                    * std::sin(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.6))
                                    * std::cos(two_pi * s_mode * z_rel / Lz + amrex::Real(0.4)) );
            z_vel_pert(i, j, k) = W_0 + dw;
        }
    });
