    ParmParse pp_prob("prob");
    Real qv_0     = amrex::Real(0.010); pp_prob.query("qv_0", qv_0);
    Real scalar_0 = amrex::Real(1.0);   pp_prob.query("scalar_0", scalar_0);
    Real theta_pert_amp = amrex::Real(0.0); pp_prob.query("theta_pert_amp", theta_pert_amp);
    Real qv_pert_amp    = amrex::Real(0.0); pp_prob.query("qv_pert_amp", qv_pert_amp);
    Real scal_pert_amp  = amrex::Real(0.0); pp_prob.query("scal_pert_amp", scal_pert_amp);

    const bool has_moist  = (sc.moisture_type != MoistureType::None) &&
                            (state_pert.nComp() > RhoQ1_comp);
    const bool has_scalar = (state_pert.nComp() > RhoScalar_comp);
    const Real two_pi = amrex::Real(2.0) * amrex::Real(3.14159265358979323846);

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

        const Real mode = std::sin(two_pi * x / Lx + amrex::Real(0.4))
                        * std::cos(two_pi * y / Ly + amrex::Real(1.1))
                        * std::sin(two_pi * amrex::Real(2.0) * z / Lz + amrex::Real(2.3));

        const Real rho_base = state(i, j, k, Rho_comp);

        if (theta_pert_amp != amrex::Real(0.0)) {
            state_pert(i, j, k, RhoTheta_comp) = rho_base * theta_pert_amp * mode;
        }
        if (has_scalar) {
            state_pert(i, j, k, RhoScalar_comp) = rho_base * (scalar_0 + scal_pert_amp * mode);
        }
        if (has_moist) {
            state_pert(i, j, k, RhoQ1_comp) = rho_base * (qv_0 + qv_pert_amp * mode);
        }
    });
