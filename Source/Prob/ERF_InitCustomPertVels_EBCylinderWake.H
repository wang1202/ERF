    ParmParse pp_prob("prob");
    Real U_0 = sc.ebChoice.eb_u_target; pp_prob.query("U_0", U_0);
    Real V_0 = sc.ebChoice.eb_v_target; pp_prob.query("V_0", V_0);
    Real W_0 = amrex::Real(0.0);        pp_prob.query("W_0", W_0);

    Real shear_u_amp = sc.ebChoice.eb_shear_u_amp; pp_prob.query("shear_u_amp", shear_u_amp);
    Real shear_v_amp = sc.ebChoice.eb_shear_v_amp; pp_prob.query("shear_v_amp", shear_v_amp);
    int  shear_mode  = sc.ebChoice.eb_shear_mode;  pp_prob.query("shear_mode",  shear_mode);

    const Real speed = std::sqrt(U_0 * U_0 + V_0 * V_0 + W_0 * W_0
                               + shear_u_amp * shear_u_amp + shear_v_amp * shear_v_amp);
    Real pert_amp = amrex::Real(0.06) * speed;
    pp_prob.query("pert_amp", pert_amp);

    const Real two_pi = amrex::Real(2.0) * amrex::Real(3.14159265358979323846);
    const Real s_mode = static_cast<Real>(shear_mode);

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
        const Real z_rel = z - prob_lo[2];

        const Real u_shear = shear_u_amp * std::cos(two_pi * s_mode * z_rel / Lz);

        // Seed both gravest K-H streamwise mode (kx = 2*pi/Lx < kz) and 3D oblique breakdown modes
        const Real du = pert_amp * (
              amrex::Real(0.45) * std::cos(two_pi * x / Lx + amrex::Real(0.3))
                                * std::sin(two_pi * s_mode * z_rel / Lz)
            + amrex::Real(0.35) * std::sin(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.7))
                                * std::cos(two_pi * amrex::Real(2.0) * z_rel / Lz + amrex::Real(1.2))
            + amrex::Real(0.20) * std::sin(two_pi * amrex::Real(3.0) * y / Ly + amrex::Real(2.4))
                                * std::cos(two_pi * amrex::Real(4.0) * z_rel / Lz + amrex::Real(0.9)) );
        x_vel_pert(i, j, k) = U_0 + u_shear + du;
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
        const Real z_rel = z - prob_lo[2];

        const Real v_shear = shear_v_amp * std::cos(two_pi * s_mode * z_rel / Lz);

        const Real dv = pert_amp * (
              amrex::Real(0.50) * std::sin(two_pi * x / Lx + amrex::Real(0.8))
                                * std::cos(two_pi * y / Ly + amrex::Real(1.4))
            + amrex::Real(0.35) * std::cos(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(2.1))
                                * std::sin(two_pi * amrex::Real(2.0) * z_rel / Lz + amrex::Real(0.2))
            + amrex::Real(0.15) * std::sin(two_pi * amrex::Real(3.0) * x / Lx + amrex::Real(1.8)) );
        y_vel_pert(i, j, k) = V_0 + v_shear + dv;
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
        const Real z_rel = z - prob_lo[2];

        // Primary K-H vertical displacement wave at kx = 2*pi/Lx plus 3D oblique modes
        const Real dw = pert_amp * (
              amrex::Real(0.60) * std::sin(two_pi * x / Lx + amrex::Real(0.3))
                                * (amrex::Real(0.7) + amrex::Real(0.3) * std::cos(two_pi * y / Ly))
            + amrex::Real(0.40) * std::cos(two_pi * amrex::Real(2.0) * x / Lx + amrex::Real(1.7))
                                * std::sin(two_pi * amrex::Real(2.0) * y / Ly + amrex::Real(0.6))
                                * std::cos(two_pi * s_mode * z_rel / Lz + amrex::Real(0.4)) );
        z_vel_pert(i, j, k) = W_0 + dw;
    });
