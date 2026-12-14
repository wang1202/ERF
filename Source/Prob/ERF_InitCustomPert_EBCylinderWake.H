    ParmParse pp_prob("prob");
    Real qv_0     = amrex::Real(0.010); pp_prob.query("qv_0", qv_0);
    Real scalar_0 = amrex::Real(1.0);   pp_prob.query("scalar_0", scalar_0);
    Real theta_pert_amp = amrex::Real(0.0); pp_prob.query("theta_pert_amp", theta_pert_amp);
    Real qv_pert_amp    = amrex::Real(0.0); pp_prob.query("qv_pert_amp", qv_pert_amp);
    Real scal_pert_amp  = amrex::Real(0.0); pp_prob.query("scal_pert_amp", scal_pert_amp);
    bool wavy_random_scalars = false;       pp_prob.query("wavy_random_scalars", wavy_random_scalars);

    const bool has_moist  = (sc.moisture_type != MoistureType::None) &&
                            (state_pert.nComp() > RhoQ1_comp);
    const bool has_scalar = (state_pert.nComp() > RhoScalar_comp);
    const Real pi_val = amrex::Real(3.14159265358979323846);
    const Real two_pi = amrex::Real(2.0) * pi_val;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real* prob_lo = geomdata.ProbLo();
        const Real* prob_hi = geomdata.ProbHi();
        const Real* dx      = geomdata.CellSize();

        const Real Lx = prob_hi[0] - prob_lo[0];
        const Real Ly = prob_hi[1] - prob_lo[1];
        const Real Lz = prob_hi[2] - prob_lo[2];

        const Real x = prob_lo[0] + (i + amrex::Real(0.5)) * dx[0];
        const Real y = prob_lo[1] + (j + amrex::Real(0.5)) * dx[1];
        const Real z = prob_lo[2] + (k + amrex::Real(0.5)) * dx[2];
        const Real z_rel = amrex::Clamp(z - prob_lo[2], amrex::Real(0.0), Lz);

        const Real rho_base = state(i, j, k, Rho_comp);

        if (wavy_random_scalars) {
            // Multi-scale Kolmogorov-weighted (-5/3) 3D wavy modes satisfying d/dz = 0 at z=0, Lz
            auto eval_wavy = [&](Real phase_shift) noexcept -> Real {
                constexpr int n_modes = 8;
                const int mx[n_modes] = {1, 2, 1, 3, 2, 4, 3, 5};
                const int my[n_modes] = {1, 1, 2, 2, 3, 2, 4, 3};
                const int mz[n_modes] = {1, 1, 2, 1, 2, 3, 2, 3};
                Real acc   = amrex::Real(0.0);
                Real w2sum = amrex::Real(0.0);
                for (int m = 0; m < n_modes; ++m) {
                    const Real k2  = static_cast<Real>(mx[m]*mx[m] + my[m]*my[m] + mz[m]*mz[m]);
                    const Real amp = std::pow(k2, amrex::Real(-5.0 / 12.0));
                    const Real phx = phase_shift + amrex::Real(1.73205) * static_cast<Real>(m + 1);
                    const Real phy = amrex::Real(0.7) * phase_shift + amrex::Real(2.23607) * static_cast<Real>(m + 1);
                    const Real wav = std::sin(two_pi * static_cast<Real>(mx[m]) * x / Lx + phx)
                                   * std::cos(two_pi * static_cast<Real>(my[m]) * y / Ly + phy)
                                   * std::cos(pi_val * static_cast<Real>(mz[m]) * z_rel / Lz);
                    acc   += amp * wav;
                    w2sum += amrex::Real(0.125) * amp * amp;
                }
                return acc / std::sqrt(amrex::max(w2sum, amrex::Real(1.0e-12)));
            };

            const Real w_th = eval_wavy(amrex::Real(0.31));
            const Real w_qv = eval_wavy(amrex::Real(2.17));
            const Real w_sc = eval_wavy(amrex::Real(4.09));

            if (theta_pert_amp != amrex::Real(0.0)) {
                state_pert(i, j, k, RhoTheta_comp) = rho_base * theta_pert_amp * w_th;
            }
            if (has_scalar) {
                state_pert(i, j, k, RhoScalar_comp) = rho_base * (scalar_0 + scal_pert_amp * w_sc);
            }
            if (has_moist) {
                state_pert(i, j, k, RhoQ1_comp) = rho_base * amrex::max(amrex::Real(0.0), qv_0 + qv_pert_amp * w_qv);
            }
        } else {
            const Real mode = std::sin(two_pi * x / Lx + amrex::Real(0.4))
                            * std::cos(two_pi * y / Ly + amrex::Real(1.1))
                            * std::sin(two_pi * amrex::Real(2.0) * z / Lz + amrex::Real(2.3));

            if (theta_pert_amp != amrex::Real(0.0)) {
                state_pert(i, j, k, RhoTheta_comp) = rho_base * theta_pert_amp * mode;
            }
            if (has_scalar) {
                state_pert(i, j, k, RhoScalar_comp) = rho_base * (scalar_0 + scal_pert_amp * mode);
            }
            if (has_moist) {
                state_pert(i, j, k, RhoQ1_comp) = rho_base * (qv_0 + qv_pert_amp * mode);
            }
        }
    });
