#ifndef ERF_MORRISON_EFFECTIVE_RADIUS_H_
#define ERF_MORRISON_EFFECTIVE_RADIUS_H_

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <cmath>

/**
 * Compute cloud-droplet effective radius [um] from Morrison's gamma size
 * distribution in constant-droplet-number mode (m_inum = 1), matching
 * ERF_AdvanceMorrison.cpp (Martin et al. 1994 dispersion pgam, slope bounds
 * [lammin, lammax] corresponding to [1 um, 60 um] volume-mean diameter, and
 * exact Gamma recurrence ratios Gamma(pgam+4)/Gamma(pgam+1) =
 * (pgam+1)*(pgam+2)*(pgam+3) and Gamma(pgam+4)/Gamma(pgam+3) = pgam+3).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
morrison_droplet_effective_radius_um (const amrex::Real qc,
                                      const amrex::Real rho_d,
                                      const amrex::Real p_pa,
                                      const amrex::Real t_k,
                                      const amrex::Real ndcnst_cm3) noexcept
{
    using amrex::Real;
    constexpr Real qsmall = Real(1.0e-14);
    if (!(qc >= qsmall) || !(rho_d > Real(0.0)) ||
        !(p_pa > Real(0.0)) || !(t_k > Real(0.0)) ||
        !(ndcnst_cm3 > Real(0.0))) {
        return Real(10.0);
    }

    const Real nc3d = ndcnst_cm3 * Real(1.0e6) / rho_d;
    const Real dum  = p_pa / (Real(287.15) * t_k);
    Real pgam = Real(0.0005714) * (nc3d / Real(1.0e6) * dum) + Real(0.2714);
    pgam = Real(1.0) / (pgam * pgam) - Real(1.0);
    pgam = amrex::min(Real(10.0), amrex::max(Real(2.0), pgam));

    constexpr Real rhow  = Real(997.0);
    const Real cons26    = amrex::Math::pi<Real>() / Real(6.0) * rhow;
    const Real gamma_4_1 = (pgam + Real(1.0)) * (pgam + Real(2.0)) * (pgam + Real(3.0));
    Real lamc = std::cbrt(cons26 * nc3d * gamma_4_1 / qc);

    const Real lammin = (pgam + Real(1.0)) / Real(60.0e-6);
    const Real lammax = (pgam + Real(1.0)) / Real(1.0e-6);
    lamc = amrex::min(lammax, amrex::max(lammin, lamc));

    return (pgam + Real(3.0)) / (Real(2.0) * lamc) * Real(1.0e6);
}

#endif
