    ParmParse pp_prob("prob");
    Real U_0 = amrex::Real(0.0); pp_prob.query("U_0", U_0);
    Real V_0 = amrex::Real(0.0); pp_prob.query("V_0", V_0);
    Real W_0 = amrex::Real(0.0); pp_prob.query("W_0", W_0);

    const Real speed = std::sqrt(U_0 * U_0 + V_0 * V_0 + W_0 * W_0);
    Real pert_amp = amrex::Real(0.05) * speed;
    pp_prob.query("pert_amp", pert_amp);

    const Real two_pi = amrex::Real(2.0) * amrex::Real(3.14159265358979323846);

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

        const Real du = pert_amp * (
              amrex::Real(0.50) * std::sin(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.3))
                                * std::cos(two_pi * amrex::Real(1.0) * z / Lz + amrex::Real(0.7))
            + amrex::Real(0.35) * std::cos(two_pi * amrex::Real(1.0) * x / Lx + amrex::Real(1.2))
                                * std::sin(two_pi * amrex::Real(3.0) * z / Lz + amrex::Real(2.1))
            + amrex::Real(0.15) * std::sin(two_pi * amrex::Real(3.0) * y / Ly + amrex::Real(2.8))
                                * std::cos(two_pi * amrex::Real(4.0) * z / Lz + amrex::Real(0.9)) );
        x_vel_pert(i, j, k) = U_0 + du;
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

        const Real dv = pert_amp * (
              amrex::Real(0.60) * std::sin(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(0.5))
                                * std::cos(two_pi * amrex::Real(1.0) * z / Lz + amrex::Real(1.4))
            + amrex::Real(0.40) * std::cos(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(2.4))
                                * std::sin(two_pi * amrex::Real(2.0) * z / Lz + amrex::Real(0.2))
            + amrex::Real(0.25) * std::sin(two_pi * amrex::Real(1.0) * y / Ly + amrex::Real(1.8)) );
        y_vel_pert(i, j, k) = V_0 + dv;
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

        const Real dw = pert_amp * (
              amrex::Real(0.55) * std::sin(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(1.1))
                                * std::cos(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.6))
            + amrex::Real(0.45) * std::cos(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(2.7))
                                * std::sin(two_pi * amrex::Real(3.0) * y / Ly + amrex::Real(1.9))
                                * std::cos(two_pi * amrex::Real(1.0) * z / Lz + amrex::Real(0.4)) );
        z_vel_pert(i, j, k) = W_0 + dw;
    });
