/**
 * \file ERF_EBInit.cpp
 *
 * Construction of the embedded boundary (EB) geometry used by ERF, including
 * the terrain, plane, box and sphere implicit functions as well as the
 * STL-based building geometry.
 */

#include "ERF.H"

#include "AMReX_EB2_IF_Box.H"
#include "AMReX_EB2_IF_Cylinder.H"
#include "AMReX_EB2_IF_AllRegular.H"
#include "AMReX_EB2_IF_Sphere.H"
#include "AMReX_EB2_IF_Plane.H"
#include "AMReX_EB2_IF_Union.H"

#include "ERF_EBIFTerrain.H"
#include "ERF_EBIFBuildings.H"

#include <AMReX_ParallelDescriptor.H>

#include <cmath>
#include <cstdint>
#include <limits>

using namespace amrex;

namespace {

/**
 * GPU-compatible implicit function representing the union of up to 16 solid
 * axis-aligned cylinders (>0 inside solid body, <0 in exterior fluid).
 */
struct CylinderArrayIF : amrex::GPUable
{
    static constexpr int max_cylinders = 16;

    int n_cyl = 0;
    int direction = 2;
    amrex::Real height = amrex::Real(-1.0);
    amrex::Real sign = amrex::Real(-1.0);
    amrex::GpuArray<amrex::Real, max_cylinders> cx{};
    amrex::GpuArray<amrex::Real, max_cylinders> cy{};
    amrex::GpuArray<amrex::Real, max_cylinders> cz{};
    amrex::GpuArray<amrex::Real, max_cylinders> radius{};

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real eval_one (int m, amrex::Real x, amrex::Real y, amrex::Real z) const noexcept
    {
        const amrex::Real dx = x - cx[m];
        const amrex::Real dy = y - cy[m];
        const amrex::Real dz = z - cz[m];
        amrex::Real d2 = amrex::Real(0.0);
        amrex::Real pdir = amrex::Real(0.0);
        if (direction == 0) {
            d2 = dy * dy + dz * dz;
            pdir = dx;
        } else if (direction == 1) {
            d2 = dx * dx + dz * dz;
            pdir = dy;
        } else {
            d2 = dx * dx + dy * dy;
            pdir = dz;
        }
        d2 -= radius[m] * radius[m];
        if (height < amrex::Real(0.0)) {
            return d2 * sign;
        }
        const amrex::Real rtop =  pdir - amrex::Real(0.5) * height;
        const amrex::Real rbot = -pdir - amrex::Real(0.5) * height;
        return amrex::max(d2, amrex::max(rtop, rbot)) * sign;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (AMREX_D_DECL(amrex::Real x, amrex::Real y, amrex::Real z)) const noexcept
    {
        amrex::Real val = eval_one(0, x, y, z);
        for (int m = 1; m < n_cyl; ++m) {
            val = amrex::max(val, eval_one(m, x, y, z));
        }
        return val;
    }

    [[nodiscard]] AMREX_FORCE_INLINE
    amrex::Real operator() (const amrex::RealArray& p) const noexcept
    {
        return this->operator()(AMREX_D_DECL(p[0], p[1], p[2]));
    }
};

} // namespace

namespace erf_eb_trees {

/**
 * Deterministic SplitMix64 helper for reproducible procedural 3-D branching trees
 * across MPI ranks and post-processing scripts.
 */
struct TreeSplitMix64
{
    std::uint64_t state;
    explicit TreeSplitMix64 (std::uint64_t seed) noexcept : state(seed) {}

    [[nodiscard]] double next_unit () noexcept
    {
        std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        z = z ^ (z >> 31);
        return static_cast<double>(z >> 11) * (1.0 / 9007199254740992.0);
    }

    [[nodiscard]] amrex::Real uniform (amrex::Real lo, amrex::Real hi) noexcept
    {
        return lo + (hi - lo) * static_cast<amrex::Real>(next_unit());
    }
};

/**
 * GPU-compatible implicit function representing a stand of 3-D leafless branching
 * trees built from smooth-union (C1 polynomial smin) tapered capsules (rounded cones).
 * Returns >0 inside solid wood, <0 in exterior fluid, =0 on the bark/branch surface.
 */
struct TreeArrayIF : amrex::GPUable
{
    static constexpr int max_trees = 12;
    static constexpr int max_segs  = 240;

    int n_trees = 0;
    int n_segs  = 0;
    amrex::Real k_smooth = amrex::Real(0.0055);
    bool per_x = false;
    bool per_y = false;
    amrex::Real Lx = amrex::Real(1.0);
    amrex::Real Ly = amrex::Real(1.0);

    amrex::GpuArray<int, max_trees> seg_begin{};
    amrex::GpuArray<int, max_trees> seg_end{};
    amrex::GpuArray<amrex::Real, max_trees> t_xc{};
    amrex::GpuArray<amrex::Real, max_trees> t_yc{};
    amrex::GpuArray<amrex::Real, max_trees> t_xmin{};
    amrex::GpuArray<amrex::Real, max_trees> t_xmax{};
    amrex::GpuArray<amrex::Real, max_trees> t_ymin{};
    amrex::GpuArray<amrex::Real, max_trees> t_ymax{};
    amrex::GpuArray<amrex::Real, max_trees> t_zmin{};
    amrex::GpuArray<amrex::Real, max_trees> t_zmax{};

    amrex::GpuArray<amrex::Real, max_segs> ax{};
    amrex::GpuArray<amrex::Real, max_segs> ay{};
    amrex::GpuArray<amrex::Real, max_segs> az{};
    amrex::GpuArray<amrex::Real, max_segs> bax{};
    amrex::GpuArray<amrex::Real, max_segs> bay{};
    amrex::GpuArray<amrex::Real, max_segs> baz{};
    amrex::GpuArray<amrex::Real, max_segs> seg_len{};
    amrex::GpuArray<amrex::Real, max_segs> r1{};
    amrex::GpuArray<amrex::Real, max_segs> r2{};
    amrex::GpuArray<amrex::Real, max_segs> a_cone{};
    amrex::GpuArray<amrex::Real, max_segs> b_cone{};

    void add_segment (amrex::Real x0, amrex::Real y0, amrex::Real z0,
                      amrex::Real x1, amrex::Real y1, amrex::Real z1,
                      amrex::Real rad0, amrex::Real rad1)
    {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_segs < max_segs, "TreeArrayIF exceeded max_segs=240");
        const int m = n_segs++;
        ax[m]  = x0;
        ay[m]  = y0;
        az[m]  = z0;
        bax[m] = x1 - x0;
        bay[m] = y1 - y0;
        baz[m] = z1 - z0;
        const amrex::Real L = std::sqrt(bax[m]*bax[m] + bay[m]*bay[m] + baz[m]*baz[m]);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(L > amrex::Real(1.0e-6), "Degenerate zero-length tree capsule");
        seg_len[m] = L;
        r1[m] = rad0;
        r2[m] = rad1;
        const amrex::Real bc = (rad0 - rad1) / L;
        b_cone[m] = bc;
        a_cone[m] = std::sqrt(amrex::max(amrex::Real(1.0e-12), amrex::Real(1.0) - bc * bc));
    }

    void finalize_tree (int t_idx, amrex::Real xc_in, amrex::Real yc_in, int s_beg, int s_end)
    {
        t_xc[t_idx]      = xc_in;
        t_yc[t_idx]      = yc_in;
        seg_begin[t_idx] = s_beg;
        seg_end[t_idx]   = s_end;
        amrex::Real xlo =  amrex::Real(1.0e9), xhi = -amrex::Real(1.0e9);
        amrex::Real ylo =  amrex::Real(1.0e9), yhi = -amrex::Real(1.0e9);
        amrex::Real zlo =  amrex::Real(1.0e9), zhi = -amrex::Real(1.0e9);
        for (int m = s_beg; m < s_end; ++m) {
            const amrex::Real bx_m = ax[m] + bax[m];
            const amrex::Real by_m = ay[m] + bay[m];
            const amrex::Real bz_m = az[m] + baz[m];
            const amrex::Real pad  = amrex::max(r1[m], r2[m]) + k_smooth;
            xlo = amrex::min(xlo, amrex::min(ax[m], bx_m) - pad);
            xhi = amrex::max(xhi, amrex::max(ax[m], bx_m) + pad);
            ylo = amrex::min(ylo, amrex::min(ay[m], by_m) - pad);
            yhi = amrex::max(yhi, amrex::max(ay[m], by_m) + pad);
            zlo = amrex::min(zlo, amrex::min(az[m], bz_m) - pad);
            zhi = amrex::max(zhi, amrex::max(az[m], bz_m) + pad);
        }
        t_xmin[t_idx] = xlo; t_xmax[t_idx] = xhi;
        t_ymin[t_idx] = ylo; t_ymax[t_idx] = yhi;
        t_zmin[t_idx] = zlo; t_zmax[t_idx] = zhi;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real sd_capsule (int m, amrex::Real x, amrex::Real y, amrex::Real z) const noexcept
    {
        const amrex::Real pax = x - ax[m];
        const amrex::Real pay = y - ay[m];
        const amrex::Real paz = z - az[m];
        const amrex::Real L   = seg_len[m];
        const amrex::Real yl  = (pax * bax[m] + pay * bay[m] + paz * baz[m]) / L;
        const amrex::Real xr2 = pax*pax + pay*pay + paz*paz - yl*yl;
        const amrex::Real xr  = std::sqrt(amrex::max(amrex::Real(0.0), xr2));
        const amrex::Real ac  = a_cone[m];
        const amrex::Real bc  = b_cone[m];
        const amrex::Real kq  = -xr * bc + yl * ac;
        if (kq < amrex::Real(0.0)) {
            return std::sqrt(xr*xr + yl*yl) - r1[m];
        } else if (kq > ac * L) {
            const amrex::Real dyl = yl - L;
            return std::sqrt(xr*xr + dyl*dyl) - r2[m];
        } else {
            return xr * ac + yl * bc - r1[m];
        }
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (AMREX_D_DECL(amrex::Real x, amrex::Real y, amrex::Real z)) const noexcept
    {
        amrex::Real d_ext = amrex::Real(1.0e6);
        const amrex::Real ks = k_smooth;
        const amrex::Real inv_ks = (ks > amrex::Real(1.0e-9)) ? (amrex::Real(1.0) / ks) : amrex::Real(0.0);

        for (int t = 0; t < n_trees; ++t) {
            amrex::Real xt = x;
            amrex::Real yt = y;
            if (per_x) {
                const amrex::Real dxp = x - t_xc[t];
                xt = t_xc[t] + (dxp - Lx * std::round(dxp / Lx));
            }
            if (per_y) {
                const amrex::Real dyp = y - t_yc[t];
                yt = t_yc[t] + (dyp - Ly * std::round(dyp / Ly));
            }

            const amrex::Real qx = amrex::max(t_xmin[t] - xt, amrex::max(amrex::Real(0.0), xt - t_xmax[t]));
            const amrex::Real qy = amrex::max(t_ymin[t] - yt, amrex::max(amrex::Real(0.0), yt - t_ymax[t]));
            const amrex::Real qz = amrex::max(t_zmin[t] - z,  amrex::max(amrex::Real(0.0), z  - t_zmax[t]));
            const amrex::Real d2_box = qx*qx + qy*qy + qz*qz;
            if (d2_box > amrex::Real(6.25e-4)) {
                d_ext = amrex::min(d_ext, std::sqrt(d2_box));
                continue;
            }

            amrex::Real dt = sd_capsule(seg_begin[t], xt, yt, z);
            for (int m = seg_begin[t] + 1; m < seg_end[t]; ++m) {
                const amrex::Real ds = sd_capsule(m, xt, yt, z);
                if (ks > amrex::Real(1.0e-9)) {
                    const amrex::Real h = amrex::max(ks - amrex::Math::abs(dt - ds), amrex::Real(0.0)) * inv_ks;
                    dt = amrex::min(dt, ds) - h * h * ks * amrex::Real(0.25);
                } else {
                    dt = amrex::min(dt, ds);
                }
            }
            d_ext = amrex::min(d_ext, dt);
        }
        return -d_ext;
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (const amrex::RealArray& p) const noexcept
    {
        return this->operator()(AMREX_D_DECL(p[0], p[1], p[2]));
    }
};

[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool quad_is_saddle (amrex::Real a, amrex::Real b, amrex::Real c, amrex::Real d) noexcept
{
    return (a >= amrex::Real(0.0) && b < amrex::Real(0.0) && c >= amrex::Real(0.0) && d < amrex::Real(0.0)) ||
           (a <  amrex::Real(0.0) && b >= amrex::Real(0.0) && c <  amrex::Real(0.0) && d >= amrex::Real(0.0));
}

[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int edge_num_cuts (amrex::Real a, amrex::Real b) noexcept
{
    return static_cast<int>((a >= amrex::Real(0.0) && b < amrex::Real(0.0)) ||
                            (b >= amrex::Real(0.0) && a < amrex::Real(0.0)));
}

[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool cell_needs_clean (amrex::Array4<const amrex::Real> const& a, int ic, int jc, int kc) noexcept
{
    using amrex::Real;
    const Real c000 = a(ic,     jc,     kc    );
    const Real c100 = a(ic + 1, jc,     kc    );
    const Real c010 = a(ic,     jc + 1, kc    );
    const Real c110 = a(ic + 1, jc + 1, kc    );
    const Real c001 = a(ic,     jc,     kc + 1);
    const Real c101 = a(ic + 1, jc,     kc + 1);
    const Real c011 = a(ic,     jc + 1, kc + 1);
    const Real c111 = a(ic + 1, jc + 1, kc + 1);

    const int n_open = static_cast<int>(c000 < Real(0.0)) + static_cast<int>(c100 < Real(0.0)) +
                       static_cast<int>(c010 < Real(0.0)) + static_cast<int>(c110 < Real(0.0)) +
                       static_cast<int>(c001 < Real(0.0)) + static_cast<int>(c101 < Real(0.0)) +
                       static_cast<int>(c011 < Real(0.0)) + static_cast<int>(c111 < Real(0.0));
    if (n_open == 0 || n_open == 8) {
        return false;
    }

    // 1. Coarse cell faces: alternating + - + - saddles
    if (quad_is_saddle(c000, c100, c110, c010) ||
        quad_is_saddle(c001, c101, c111, c011) ||
        quad_is_saddle(c000, c100, c101, c001) ||
        quad_is_saddle(c010, c110, c111, c011) ||
        quad_is_saddle(c000, c010, c011, c001) ||
        quad_is_saddle(c100, c110, c111, c101)) {
        return true;
    }

    // 2. Midplane quads (guarantees zero 4-cut sub-faces at 2x BuildFC resolution)
    const Real mx00 = Real(0.5) * (c000 + c100);
    const Real mx10 = Real(0.5) * (c010 + c110);
    const Real mx01 = Real(0.5) * (c001 + c101);
    const Real mx11 = Real(0.5) * (c011 + c111);

    const Real my00 = Real(0.5) * (c000 + c010);
    const Real my10 = Real(0.5) * (c100 + c110);
    const Real my01 = Real(0.5) * (c001 + c011);
    const Real my11 = Real(0.5) * (c101 + c111);

    const Real mz00 = Real(0.5) * (c000 + c001);
    const Real mz10 = Real(0.5) * (c100 + c101);
    const Real mz01 = Real(0.5) * (c010 + c011);
    const Real mz11 = Real(0.5) * (c110 + c111);

    if (quad_is_saddle(mx00, mx10, mx11, mx01) ||
        quad_is_saddle(my00, my10, my11, my01) ||
        quad_is_saddle(mz00, mz10, mz11, mz01)) {
        return true;
    }

    // 3. Exact AMReX check_mvmc condition at 2x resolution
    const int nx00 = edge_num_cuts(c000, mx00) + edge_num_cuts(mx00, c100);
    const int nx10 = edge_num_cuts(c010, mx10) + edge_num_cuts(mx10, c110);
    const int nx01 = edge_num_cuts(c001, mx01) + edge_num_cuts(mx01, c101);
    const int nx11 = edge_num_cuts(c011, mx11) + edge_num_cuts(mx11, c111);

    const int ny00 = edge_num_cuts(c000, my00) + edge_num_cuts(my00, c010);
    const int ny10 = edge_num_cuts(c100, my10) + edge_num_cuts(my10, c110);
    const int ny01 = edge_num_cuts(c001, my01) + edge_num_cuts(my01, c011);
    const int ny11 = edge_num_cuts(c101, my11) + edge_num_cuts(my11, c111);

    const int nz00 = edge_num_cuts(c000, mz00) + edge_num_cuts(mz00, c001);
    const int nz10 = edge_num_cuts(c100, mz10) + edge_num_cuts(mz10, c101);
    const int nz01 = edge_num_cuts(c010, mz01) + edge_num_cuts(mz01, c011);
    const int nz11 = edge_num_cuts(c110, mz11) + edge_num_cuts(mz11, c111);

    const int fxm = ny00 + ny01 + nz00 + nz01;
    const int fxp = ny10 + ny11 + nz10 + nz11;
    const int fym = nx00 + nx01 + nz00 + nz10;
    const int fyp = nx10 + nx11 + nz01 + nz11;
    const int fzm = nx00 + nx10 + ny00 + ny10;
    const int fzp = nx01 + nx11 + ny01 + ny11;

    if ((fxm != 0 && fxm != 2) || (fxp != 0 && fxp != 2) ||
        (fym != 0 && fym != 2) || (fyp != 0 && fyp != 2) ||
        (fzm != 0 && fzm != 2) || (fzp != 0 && fzp != 2)) {
        return true;
    }

    if (fxm == 2 && fxp == 2 && fym == 2 && fyp == 2 && fzm == 2 && fzp == 2) {
        if (n_open != 4) {
            return true;
        }
    }

    return false;
}

/**
 * Non-owning, GPU-copyable trilinear evaluator of a pre-sampled nodal tree levelset.
 * Trilinear interpolation between 1.50 mm grid nodes guarantees linearity along every
 * coarse cell edge, preventing curved-branch grazing cuts in EB2::BuildFC().
 */
class SampledTreeLevelsetIF : public amrex::GPUable
{
public:
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (AMREX_D_DECL(amrex::Real x,
                                         amrex::Real y,
                                         amrex::Real z)) const noexcept
    {
        using namespace amrex;

        Real k_real = amrex::max(Real(0.0), (z - m_problo[2]) * m_inv_dx[2]);
        const Real k2 = std::round(Real(2.0) * k_real);
        if (amrex::Math::abs(Real(2.0) * k_real - k2) < Real(1.0e-10)) {
            k_real = Real(0.5) * k2;
        }
        const int k = static_cast<int>(std::floor(k_real));
        if (k >= m_k_hi) {
            return Real(-1.0);
        }

        Real i_real = (x - m_problo[0]) * m_inv_dx[0];
        Real j_real = (y - m_problo[1]) * m_inv_dx[1];

        const Real i2 = std::round(Real(2.0) * i_real);
        if (amrex::Math::abs(Real(2.0) * i_real - i2) < Real(1.0e-10)) {
            i_real = Real(0.5) * i2;
        }
        const Real j2 = std::round(Real(2.0) * j_real);
        if (amrex::Math::abs(Real(2.0) * j_real - j2) < Real(1.0e-10)) {
            j_real = Real(0.5) * j2;
        }

        int i = static_cast<int>(std::floor(i_real));
        int j = static_cast<int>(std::floor(j_real));
        const Real wx = i_real - static_cast<Real>(i);
        const Real wy = j_real - static_cast<Real>(j);
        const Real wz = k_real - static_cast<Real>(k);

        if (m_per_x && (i < m_data_box.smallEnd(0) || i + 1 > m_data_box.bigEnd(0))) {
            i = ((i % m_nx) + m_nx) % m_nx;
        }
        if (m_per_y && (j < m_data_box.smallEnd(1) || j + 1 > m_data_box.bigEnd(1))) {
            j = ((j % m_ny) + m_ny) % m_ny;
        }

        if (i < m_data_box.smallEnd(0) || i + 1 > m_data_box.bigEnd(0) ||
            j < m_data_box.smallEnd(1) || j + 1 > m_data_box.bigEnd(1)) {
            return Real(-1.0);
        }

        const Real p000 = m_arr(i,     j,     k    );
        const Real p100 = m_arr(i + 1, j,     k    );
        const Real p010 = m_arr(i,     j + 1, k    );
        const Real p110 = m_arr(i + 1, j + 1, k    );
        const Real p001 = m_arr(i,     j,     k + 1);
        const Real p101 = m_arr(i + 1, j,     k + 1);
        const Real p011 = m_arr(i,     j + 1, k + 1);
        const Real p111 = m_arr(i + 1, j + 1, k + 1);

        const Real p00 = p000 + wx * (p100 - p000);
        const Real p01 = p001 + wx * (p101 - p001);
        const Real p10 = p010 + wx * (p110 - p010);
        const Real p11 = p011 + wx * (p111 - p011);

        const Real p0 = p00 + wy * (p10 - p00);
        const Real p1 = p01 + wy * (p11 - p01);

        return p0 + wz * (p1 - p0);
    }

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (const amrex::RealArray& p) const noexcept
    {
        return this->operator()(AMREX_D_DECL(p[0], p[1], p[2]));
    }

private:
    friend class SampledTreeIF;

    amrex::Box m_data_box;
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> m_problo{};
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> m_inv_dx{};
    int  m_nx    = 1;
    int  m_ny    = 1;
    int  m_k_hi  = 1;
    bool m_per_x = false;
    bool m_per_y = false;
    amrex::Array4<const amrex::Real> m_arr;
};

static_assert(std::is_trivially_copyable_v<SampledTreeLevelsetIF>,
              "SampledTreeLevelsetIF must be trivially copyable into GPU kernels");

inline void
sync_periodic_nodes (amrex::Box const& data_box,
                     amrex::Array4<amrex::Real> const& arr,
                     int nx, int ny, bool per_x, bool per_y)
{
    if (!per_x && !per_y) { return; }
    amrex::ParallelFor(data_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const int ii = per_x ? (((i % nx) + nx) % nx) : i;
        const int jj = per_y ? (((j % ny) + ny) % ny) : j;
        if (ii != i || jj != j) {
            arr(i, j, k) = arr(ii, jj, k);
        }
    });
}

/**
 * Host-side owner that pre-samples TreeArrayIF onto the nodal grid of geom and
 * cleans multi-cut saddle/diagonal cells so both EB2::Build and EB2::BuildFC succeed.
 */
class SampledTreeIF
{
public:
    SampledTreeIF (TreeArrayIF const& tree_if,
                   amrex::Geometry const& geom,
                   amrex::Real max_crown_z)
    {
        build(tree_if, geom, max_crown_z);
    }

    void build (TreeArrayIF const& tree_if,
                amrex::Geometry const& geom,
                amrex::Real max_crown_z)
    {
        using namespace amrex;

        const Box domain = geom.Domain();
        const int nx = domain.length(0);
        const int ny = domain.length(1);
        const int nz = domain.length(2);
        const auto problo = geom.ProbLoArray();
        const auto dx     = geom.CellSizeArray();
        const bool per_x  = geom.isPeriodic(0);
        const bool per_y  = geom.isPeriodic(1);

        const int ng_xy = 12;
        const int k_hi  = amrex::min(nz, amrex::max(8,
            static_cast<int>(std::ceil((max_crown_z + Real(0.030) - problo[2]) / dx[2]))));

        const Box data_box(IntVect(AMREX_D_DECL(-ng_xy, -ng_xy, 0)),
                           IntVect(AMREX_D_DECL(nx + ng_xy, ny + ng_xy, k_hi)));
        const Box prim_box(IntVect(AMREX_D_DECL(per_x ? 0 : -ng_xy, per_y ? 0 : -ng_xy, 0)),
                           IntVect(AMREX_D_DECL(per_x ? (nx - 1) : (nx + ng_xy),
                                                per_y ? (ny - 1) : (ny + ng_xy), k_hi)));

        m_levelset_fab = std::make_shared<FArrayBox>(data_box, 1, The_Arena());
        FArrayBox scratch_fab(data_box, 1, The_Arena());

        Array4<Real> const& arr       = m_levelset_fab->array();
        Array4<Real> const& tmp       = scratch_fab.array();
        Array4<const Real> const& ctmp = scratch_fab.const_array();

        const Real dx_min   = amrex::min(dx[0], amrex::min(dx[1], dx[2]));
        const Real eps_node = Real(0.18) * dx_min;

        // 1. Sample exact continuous SDF on nodal grid and snap near-zero grazes away from 0
        ParallelFor(prim_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            const Real x = problo[0] + static_cast<Real>(i) * dx[0];
            const Real y = problo[1] + static_cast<Real>(j) * dx[1];
            const Real z = problo[2] + static_cast<Real>(k) * dx[2];
            Real phi = tree_if(AMREX_D_DECL(x, y, z));
            if (amrex::Math::abs(phi) < eps_node) {
                phi = eps_node;
            }
            arr(i, j, k) = phi;
        });
        sync_periodic_nodes(data_box, arr, nx, ny, per_x, per_y);

        // 2. Prune 1-node-thin grazing solid tips so every solid cross-section is >= 2 nodes thick
        ParallelFor(data_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            tmp(i, j, k) = arr(i, j, k);
        });
        const Box prune_box(IntVect(AMREX_D_DECL(per_x ? 0 : (-ng_xy + 1),
                                                 per_y ? 0 : (-ng_xy + 1), 0)),
                            IntVect(AMREX_D_DECL(per_x ? (nx - 1) : (nx + ng_xy - 1),
                                                 per_y ? (ny - 1) : (ny + ng_xy - 1), k_hi - 1)));
        ParallelFor(prune_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (ctmp(i, j, k) >= Real(0.0)) {
                const bool thin_x = (ctmp(i - 1, j, k) < Real(0.0) && ctmp(i + 1, j, k) < Real(0.0));
                const bool thin_y = (ctmp(i, j - 1, k) < Real(0.0) && ctmp(i, j + 1, k) < Real(0.0));
                const bool thin_z = (k > 0) && (ctmp(i, j, k - 1) < Real(0.0) && ctmp(i, j, k + 1) < Real(0.0));
                if (thin_x || thin_y || thin_z) {
                    arr(i, j, k) = -eps_node;
                }
            }
        });
        sync_periodic_nodes(data_box, arr, nx, ny, per_x, per_y);

        // 3. Monotonic Jacobi cleaning of saddle faces, midplane saddles, and MVMC cells
        const Box clean_box(IntVect(AMREX_D_DECL(per_x ? 0 : (-ng_xy + 1),
                                                 per_y ? 0 : (-ng_xy + 1), 0)),
                            IntVect(AMREX_D_DECL(per_x ? (nx - 1) : (nx + ng_xy - 1),
                                                 per_y ? (ny - 1) : (ny + ng_xy - 1), k_hi)));
        int clean_iters = 0;
        for (int iter = 0; iter < 16; ++iter) {
            ParallelFor(data_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                tmp(i, j, k) = arr(i, j, k);
            });

            ReduceOps<ReduceOpSum> reduce_op;
            ReduceData<int> reduce_data(reduce_op);
            using ReduceTuple = typename decltype(reduce_data)::Type;

            reduce_op.eval(clean_box, reduce_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
            {
                if (ctmp(i, j, k) >= eps_node) {
                    return {0};
                }
                bool flip = false;
                for (int dk = -1; dk <= 0 && !flip; ++dk) {
                    const int kc = k + dk;
                    if (kc < 0 || kc >= k_hi) { continue; }
                    for (int dj = -1; dj <= 0 && !flip; ++dj) {
                        const int jc = j + dj;
                        for (int di = -1; di <= 0 && !flip; ++di) {
                            const int ic = i + di;
                            if (cell_needs_clean(ctmp, ic, jc, kc)) {
                                flip = true;
                            }
                        }
                    }
                }
                if (flip) {
                    arr(i, j, k) = eps_node;
                    return {1};
                }
                return {0};
            });

            const int n_changed = amrex::get<0>(reduce_data.value(reduce_op));
            sync_periodic_nodes(data_box, arr, nx, ny, per_x, per_y);
            clean_iters = iter + 1;
            if (n_changed == 0) {
                break;
            }
        }
        Gpu::streamSynchronize();

        m_if.m_data_box = data_box;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            m_if.m_problo[d] = problo[d];
            m_if.m_inv_dx[d] = Real(1.0) / dx[d];
        }
        m_if.m_nx    = nx;
        m_if.m_ny    = ny;
        m_if.m_k_hi  = k_hi;
        m_if.m_per_x = per_x;
        m_if.m_per_y = per_y;
        m_if.m_arr   = m_levelset_fab->const_array();

        Print() << "  SampledTreeIF: nodal grid " << data_box
                << " cleaned in " << clean_iters << " pass(es)\n";
    }

    SampledTreeLevelsetIF getIF () const& noexcept { return m_if; }
    SampledTreeLevelsetIF getIF () const&& = delete;

private:
    std::shared_ptr<amrex::FArrayBox> m_levelset_fab;
    SampledTreeLevelsetIF m_if;
};

} // namespace erf_eb_trees

namespace {

std::pair<int,int>
building_table_range (const Vector<Real>& coordinates, Real lo, Real spacing,
                      int available_lo, int available_hi)
{
    // A one-coordinate table is constant in this direction, so it spans whatever part
    // of the level is available. Otherwise retain one zero-height node around the data.
    if (coordinates.size() == 1) { return {available_lo, available_hi}; }
    const int small = static_cast<int>(std::floor((coordinates.front()-lo)/spacing))-1;
    const int big   = static_cast<int>(std::ceil ((coordinates.back ()-lo)/spacing))+1;
    return {amrex::max(small,available_lo), amrex::min(big,available_hi)};
}

// Piecewise-constant prolongation of a WRF mass-grid surface field onto level lev.
std::unique_ptr<MultiFab>
prolong_surface_field (const MultiFab& coarse, int source_lev, int lev,
                       const BoxArray& fine_ba, const DistributionMapping& fine_dm,
                       const Vector<IntVect>& ratios)
{
    IntVect ratio(1);
    for (int l = source_lev; l < lev; ++l) { ratio *= ratios[l]; }
    BoxArray fine_2d(fine_ba);
    for (int ib = 0; ib < fine_2d.size(); ++ib) {
        fine_2d.set(ib, makeSlab(fine_2d[ib], 2, coarse.boxArray().minimalBox().smallEnd(2)));
    }
    auto fine = std::make_unique<MultiFab>(fine_2d, fine_dm, 1, 1);
    BoxArray cba(fine_2d); cba.coarsen(IntVect(ratio[0], ratio[1], 1));
    MultiFab ctmp(cba, fine_dm, 1, 1);
    // The nodal average below can reach one mass cell beyond a fine valid box. Copy
    // the coarse field's already-filled ghosts as well, including clamped physical
    // boundary values, so prolonged fine ghosts never read uninitialized storage.
    ctmp.ParallelCopy(coarse, 0, 0, 1, IntVect(1,1,0), IntVect(1,1,0));
    for (MFIter mfi(*fine); mfi.isValid(); ++mfi) {
        const auto f = fine->array(mfi);
        const auto c = ctmp.const_array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            f(i,j,k) = c(amrex::coarsen(i,ratio[0]), amrex::coarsen(j,ratio[1]), k);
        });
    }
    return fine;
}

} // namespace

/**
 * Keep AMReX's implicit coarse/fine interpolation independent of the per-level EB geometry.
 *
 * FillPatchTwoLevels uses the top EB2 index space to construct temporary coarse and fine patch
 * factories.  Deferred fitted-mesh buildings need a distinct index space at every level because
 * their physical heights map through that level's z_phys; none of those spaces contains both
 * domains.  Immersed forcing treats the state as regular across the building and applies the
 * solid through blanking/source terms, so an all-regular multilevel space is the appropriate
 * interpolation description.  It is deliberately pushed last while the actual per-level spaces
 * remain alive for the persistent factories that reference them.
 */
void
ERF::rebuild_fitted_building_fillpatch_index_space ()
{
    if (!defer_fitted_building_eb()) { return; }

    if (fitted_building_fillpatch_index_space != nullptr) {
        EB2::IndexSpace::erase(
            const_cast<EB2::IndexSpace*>(fitted_building_fillpatch_index_space));
        fitted_building_fillpatch_index_space = nullptr;
    }

    auto shop = EB2::makeShop(EB2::AllRegularIF());
    EB2::Build(shop, this->Geom(), 0);
    fitted_building_fillpatch_index_space = &EB2::IndexSpace::top();
}
// Initialize embedded boundary geometries
void
ERF::initializeEB ()
{
    //
    // Construct the EB data structures and store in a separate class
    //
    std::string geometry ="terrain";
    ParmParse pp_eb2("eb2");
    pp_eb2.queryAdd("geometry", geometry);
#if !USE_FC_FACTORY
    if (solverChoice.buildings_fc_factories_set &&
        solverChoice.buildings_fc_factories &&
        solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
        (solverChoice.terrain_type == TerrainType::StaticFittedMesh ||
         solverChoice.terrain_type == TerrainType::None)) {
        Abort("erf.buildings_fc_factories=true requires USE_FC_FACTORY=1");
    }
#endif
    if ( solverChoice.terrain_type == TerrainType::EB ||
         solverChoice.terrain_type == TerrainType::ImmersedForcing)
    {
        constexpr int ngrow_for_eb = 4;  // This is the default in amrex but we need to explicitly pass it here since
                               // we want to also pass the build_coarse_level_by_coarsening argument
        const bool build_eb_for_multigrid = (solverChoice.terrain_type == TerrainType::EB &&
                                            ((solverChoice.project_initial_velocity[0] == 1) ||
                                            solverChoice.compressibility_type[0] != CompressibilityType::FullyCompressible));
        // Let AMReX build the coarser EB levels supported by the geometry for MLMG.
        const int max_coarsening_level = (build_eb_for_multigrid) ? 100 : 0;
        const bool build_coarse_level_by_coarsening(false);

        // Define GeometryShop using the implicit function
        if (geometry == "terrain") {
            // Query building STL parameters upfront
            //
            // Note these live under the "erf" prefix, not "eb2", because "eb2" is amrex's own
            // namespace and amrex already reads eb2.stl_* for its own eb2.geometry = stl path.
            ParmParse pp_erf("erf");
            std::string buildings_stl_file;
            bool has_buildings_stl = pp_erf.query("buildings_stl_file", buildings_stl_file);

            Real stl_scale = 1.0;
            Array<Real,3> stl_center = {zero, zero, zero};
            int stl_reverse_normal = 0;

            if (has_buildings_stl) {
                pp_erf.query("buildings_stl_scale", stl_scale);
                pp_erf.query("buildings_stl_center", stl_center);
                pp_erf.query("buildings_stl_reverse_normal", stl_reverse_normal);
            }

            // Decide whether the terrain surface is part of the implicit function.  By default
            // we include it whenever the user has specified terrain by any of the means that
            // init_terrain_surface understands -- not just erf.terrain_file_name -- but the
            // user may also state the choice outright with erf.buildings_only.
            bool buildings_only = (has_buildings_stl && !prob->terrain_is_specified());

            bool buildings_only_in = false;
            if (pp_erf.query("buildings_only", buildings_only_in)) {
                if (buildings_only_in && !has_buildings_stl) {
                    Abort("erf.buildings_only is true but no erf.buildings_stl_file was given");
                }
                buildings_only = buildings_only_in;
            }

            // Determine geometry mode and log configuration
            std::string mode_description;
            if (buildings_only) {
                mode_description = "Buildings-only mode (no terrain)";
            } else if (has_buildings_stl) {
                mode_description = "Terrain + 3D buildings";
            } else {
                mode_description = "Terrain-only mode (no buildings)";
            }

            Print() << "Building EB geometry: " << mode_description << "\n";
            if (has_buildings_stl) {
                Print() << "  STL file: " << buildings_stl_file << "\n";
                Print() << "  STL scale: " << stl_scale << "\n";
                Print() << "  STL center: " << stl_center[0] << " " << stl_center[1] << " " << stl_center[2] << "\n";
                Print() << "  Reverse normals: " << stl_reverse_normal << "\n";
            }

            // Lambda to build EB geometry from shop
            auto build_eb = [&](auto const& gshop) {
                if (build_eb_for_multigrid) {
                    EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                                ngrow_for_eb, build_coarse_level_by_coarsening);
                } else {
                    EB2::Build(gshop, this->Geom(), ngrow_for_eb);
                }
#if USE_FC_FACTORY
                // Build while the terrain/building data referenced by gshop are alive.
                if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
            };

            // Build the appropriate implicit function and geometry
            if (buildings_only) {
                // Buildings-only
                BuildingsIF buildings_if(buildings_stl_file, stl_scale, stl_center,
                                        stl_reverse_normal, geom[max_level]);
                auto gshop = EB2::makeShop(buildings_if.getIF());
                build_eb(gshop);

            } else {
                // Load terrain (from file or custom init_my_custom_terrain)
                Box terrain_bx(surroundingNodes(geom[max_level].Domain()));
                terrain_bx.grow(3);
                FArrayBox terrain_fab(makeSlab(terrain_bx,2,0),1);
                double dummy_time = 0.0;
                prob->init_terrain_surface(geom[max_level], terrain_fab, dummy_time);
                TerrainIF terrain_if(terrain_fab, geom[max_level], stretched_dz_d[max_level],
                                     /*a_periodic_wrap=*/true);

                if (has_buildings_stl) {
                    // Terrain + Buildings
                    BuildingsIF buildings_if(buildings_stl_file, stl_scale, stl_center,
                                            stl_reverse_normal, geom[max_level]);
                    auto combined_if = EB2::makeUnion(terrain_if, buildings_if.getIF());
                    auto gshop = EB2::makeShop(combined_if);
                    build_eb(gshop);
                } else {
                    // Terrain-only
                    auto gshop = EB2::makeShop(terrain_if);
                    build_eb(gshop);
                }
            }

            Print() << "EB geometry built successfully: " << mode_description << ".\n";
        } else if (geometry == "plane") {
            RealArray plane_point{zero, zero, zero};
            RealArray plane_normal{zero, zero, -one}; // pointing into the solid region
            pp_eb2.queryAdd("plane_point", plane_point);
            pp_eb2.queryAdd("plane_normal", plane_normal);
            EB2::PlaneIF implicit_fun(plane_point, plane_normal, true);
            auto gshop = EB2::makeShop(implicit_fun);
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                            ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "box") {
            RealArray box_lo{zero, zero, zero};
            RealArray box_hi{zero, zero, zero};
            pp_eb2.queryAdd("box_lo", box_lo);
            pp_eb2.queryAdd("box_hi", box_hi);
            EB2::BoxIF implicit_fun(box_lo, box_hi, false);
            auto gshop = EB2::makeShop(implicit_fun);
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                            ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "sphere") {
            auto ProbLoArr = geom[max_level].ProbLoArray();
            auto ProbHiArr = geom[max_level].ProbHiArray();
            const Real xcen = myhalf * (ProbLoArr[0] + ProbHiArr[0]);
            const Real ycen = myhalf * (ProbLoArr[1] + ProbHiArr[1]);
            RealArray sphere_center = {xcen, ycen, zero};
            EB2::SphereIF implicit_fun(myhalf, sphere_center, false);
            auto gshop = EB2::makeShop(implicit_fun);
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                            ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "cylinder") {
            auto ProbLoArr = geom[max_level].ProbLoArray();
            auto ProbHiArr = geom[max_level].ProbHiArray();
            const Real xcen = myhalf * (ProbLoArr[0] + ProbHiArr[0]);
            const Real ycen = myhalf * (ProbLoArr[1] + ProbHiArr[1]);
            const Real zcen = myhalf * (ProbLoArr[2] + ProbHiArr[2]);

            Real cyl_radius = Real(0.15);
            Real cyl_height = Real(-1.0); // negative => infinite along axis
            int  cyl_dir    = 2;          // 0=x, 1=y, 2=z (vertical trunk)
            bool cyl_inside = false;      // false => solid interior, fluid exterior
            RealArray cyl_center = {xcen, ycen, zcen};

            pp_eb2.queryAdd("cylinder_radius", cyl_radius);
            pp_eb2.queryAdd("cylinder_height", cyl_height);
            pp_eb2.queryAdd("cylinder_direction", cyl_dir);
            pp_eb2.queryAdd("cylinder_has_fluid_inside", cyl_inside);
            pp_eb2.queryAdd("cylinder_center", cyl_center);

            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(cyl_dir >= 0 && cyl_dir < AMREX_SPACEDIM,
                "eb2.cylinder_direction must be 0, 1, or 2");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(cyl_radius > zero,
                "eb2.cylinder_radius must be positive");

            const int n_cen_vals = pp_eb2.countval("cylinder_centers");
            if (n_cen_vals > 0) {
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_cen_vals % AMREX_SPACEDIM == 0,
                    "eb2.cylinder_centers must contain 3*(number of cylinders) coordinates");
                const int n_cyl = n_cen_vals / AMREX_SPACEDIM;
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_cyl <= CylinderArrayIF::max_cylinders,
                    "eb2.cylinder_centers supports at most 16 cylinders");

                Vector<Real> centers_flat(n_cen_vals);
                pp_eb2.getarr("cylinder_centers", centers_flat, 0, n_cen_vals);

                Vector<Real> radii_vec(n_cyl, cyl_radius);
                const int n_rad = pp_eb2.countval("cylinder_radii");
                if (n_rad > 0) {
                    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_rad == n_cyl,
                        "eb2.cylinder_radii must match number of cylinders in eb2.cylinder_centers");
                    pp_eb2.getarr("cylinder_radii", radii_vec, 0, n_cyl);
                }

                CylinderArrayIF implicit_fun;
                implicit_fun.n_cyl = n_cyl;
                implicit_fun.direction = cyl_dir;
                implicit_fun.height = cyl_height;
                implicit_fun.sign = cyl_inside ? Real(1.0) : Real(-1.0);
                for (int m = 0; m < n_cyl; ++m) {
                    implicit_fun.cx[m] = centers_flat[3*m + 0];
                    implicit_fun.cy[m] = centers_flat[3*m + 1];
                    implicit_fun.cz[m] = centers_flat[3*m + 2];
                    implicit_fun.radius[m] = radii_vec[m];
                }

                Print() << "Building EB multi-cylinder geometry (" << n_cyl
                        << " cylinders, axis=" << cyl_dir << ")\n";
                auto gshop = EB2::makeShop(implicit_fun);
                if (build_eb_for_multigrid) {
                    EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                               ngrow_for_eb, build_coarse_level_by_coarsening);
                } else {
                    EB2::Build(gshop, this->Geom(), ngrow_for_eb);
                }
            } else {
                Print() << "Building EB cylinder geometry: radius=" << cyl_radius
                        << " center=(" << cyl_center[0] << ", " << cyl_center[1] << ", " << cyl_center[2]
                        << ") dir=" << cyl_dir << " height=" << cyl_height << "\n";
                EB2::CylinderIF implicit_fun(cyl_radius, cyl_height, cyl_dir, cyl_center, cyl_inside);
                auto gshop = EB2::makeShop(implicit_fun);
                if (build_eb_for_multigrid) {
                    EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                               ngrow_for_eb, build_coarse_level_by_coarsening);
                } else {
                    EB2::Build(gshop, this->Geom(), ngrow_for_eb);
                }
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "trees" || geometry == "branching_trees") {
            constexpr Real pi_val  = Real(3.14159265358979323846);
            constexpr Real deg2rad = pi_val / Real(180.0);

            Real smooth_k    = Real(0.0055);
            Real base_radius = Real(0.0260);
            Real fork_height = Real(0.1180);
            int  n_boughs    = 4;
            int  seed_offset = 100;

            pp_eb2.queryAdd("tree_smooth_k",    smooth_k);
            pp_eb2.queryAdd("tree_base_radius", base_radius);
            pp_eb2.queryAdd("tree_fork_height", fork_height);
            pp_eb2.queryAdd("tree_n_boughs",    n_boughs);
            pp_eb2.queryAdd("tree_seed_offset", seed_offset);

            const int n_tree_vals = pp_eb2.countval("tree_centers");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_tree_vals > 0 && (n_tree_vals % 3 == 0),
                "eb2.tree_centers must contain 3*(number of trees) values: x y scale ...");
            const int n_trees = n_tree_vals / 3;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_trees <= erf_eb_trees::TreeArrayIF::max_trees,
                "eb2.tree_centers supports at most 12 trees");

            Vector<Real> tcenters(n_tree_vals);
            pp_eb2.getarr("tree_centers", tcenters, 0, n_tree_vals);

            erf_eb_trees::TreeArrayIF implicit_fun;
            implicit_fun.n_trees  = n_trees;
            implicit_fun.k_smooth = smooth_k;
            implicit_fun.per_x    = geom[max_level].isPeriodic(0);
            implicit_fun.per_y    = geom[max_level].isPeriodic(1);
            implicit_fun.Lx       = geom[max_level].ProbLength(0);
            implicit_fun.Ly       = geom[max_level].ProbLength(1);

            Real max_crown_z = zero;
            Real min_tip_d   = Real(1.0e9);

            for (int t = 0; t < n_trees; ++t) {
                const Real xc = tcenters[3*t + 0];
                const Real yc = tcenters[3*t + 1];
                const Real sc = tcenters[3*t + 2];
                const int s_beg = implicit_fun.n_segs;

                erf_eb_trees::TreeSplitMix64 rng(static_cast<std::uint64_t>(seed_offset + 37 * t));

                const Real lean_ang = rng.uniform(zero, Real(2.0) * pi_val);
                const Real lean_mag = Real(0.008) * sc;
                const Real tx_top   = xc + lean_mag * std::cos(lean_ang);
                const Real ty_top   = yc + lean_mag * std::sin(lean_ang);
                const Real z_fork   = (fork_height + rng.uniform(Real(-0.008), Real(0.010))) * sc;

                // Order-0 main trunk: root flare below z=0 floor up to crown fork
                const Real r_root   = base_radius * sc;
                const Real r_collar = Real(0.827) * base_radius * sc;
                const Real r_mid    = Real(0.635) * base_radius * sc;
                const Real r_fork   = Real(0.431) * base_radius * sc;

                implicit_fun.add_segment(xc, yc, Real(-0.035),
                                         xc + Real(0.25)*(tx_top - xc), yc + Real(0.25)*(ty_top - yc), Real(0.030)*sc,
                                         r_root, r_collar);
                implicit_fun.add_segment(xc + Real(0.20)*(tx_top - xc), yc + Real(0.20)*(ty_top - yc), Real(0.024)*sc,
                                         xc + Real(0.72)*(tx_top - xc), yc + Real(0.72)*(ty_top - yc), Real(0.72)*z_fork,
                                         r_collar, r_mid);
                implicit_fun.add_segment(xc + Real(0.70)*(tx_top - xc), yc + Real(0.70)*(ty_top - yc), Real(0.70)*z_fork,
                                         tx_top, ty_top, z_fork,
                                         r_mid, r_fork);

                // Order-1 primary boughs (golden-angle phyllotaxis)
                const Real base_az = rng.uniform(zero, Real(2.0) * pi_val);
                const Real golden  = Real(137.5) * deg2rad;
                const int  nb      = amrex::max(2, n_boughs);

                for (int b = 0; b < nb; ++b) {
                    const Real fb   = static_cast<Real>(b) / static_cast<Real>(nb - 1);
                    const Real fz   = Real(0.68) + Real(0.32) * fb;
                    const Real bx0  = xc + fz * (tx_top - xc);
                    const Real by0  = yc + fz * (ty_top - yc);
                    const Real bz0  = fz * z_fork;

                    const Real az   = base_az + static_cast<Real>(b) * golden + rng.uniform(Real(-0.12), Real(0.12));
                    const Real elev = (Real(36.0) + Real(13.0) * fb + rng.uniform(Real(-2.5), Real(2.5))) * deg2rad;
                    const Real L1   = (Real(0.084) - Real(0.005) * static_cast<Real>(b) + rng.uniform(Real(-0.004), Real(0.004))) * sc;

                    const Real dx1  = L1 * std::cos(elev) * std::cos(az);
                    const Real dy1  = L1 * std::cos(elev) * std::sin(az);
                    const Real dz1  = L1 * std::sin(elev);
                    const Real bx1  = bx0 + dx1;
                    const Real by1  = by0 + dy1;
                    const Real bz1  = bz0 + dz1;

                    const Real r1_a = (Real(0.0110) - Real(0.0005) * static_cast<Real>(b)) * sc;
                    const Real r1_b = (Real(0.0066) - Real(0.0003) * static_cast<Real>(b)) * sc;
                    implicit_fun.add_segment(bx0, by0, bz0, bx1, by1, bz1, r1_a, r1_b);

                    // Order-2 lateral shoot at 55% along primary bough
                    const Real mx = bx0 + Real(0.55) * dx1;
                    const Real my = by0 + Real(0.55) * dy1;
                    const Real mz = bz0 + Real(0.55) * dz1;
                    const Real side_sgn = (b % 2 == 0) ? Real(1.0) : Real(-1.0);
                    const Real az_s = az + side_sgn * (Real(44.0) + rng.uniform(Real(-4.0), Real(4.0))) * deg2rad;
                    const Real el_s = elev + (Real(12.0) + rng.uniform(Real(-3.0), Real(3.0))) * deg2rad;
                    const Real Ls   = Real(0.050) * sc;
                    const Real r2_s = Real(0.0038) * sc;
                    implicit_fun.add_segment(mx, my, mz,
                                             mx + Ls * std::cos(el_s) * std::cos(az_s),
                                             my + Ls * std::cos(el_s) * std::sin(az_s),
                                             mz + Ls * std::sin(el_s),
                                             Real(0.0054) * sc, r2_s);
                    max_crown_z = amrex::max(max_crown_z, mz + Ls * std::sin(el_s) + r2_s);
                    min_tip_d   = amrex::min(min_tip_d, Real(2.0) * r2_s);

                    // Order-2 terminal bifurcating shoots
                    for (int k2 = 0; k2 < 2; ++k2) {
                        const Real d_az = (k2 == 0) ? Real(2.0)  : (-side_sgn * Real(34.0));
                        const Real d_el = (k2 == 0) ? Real(22.0) : Real(-4.0);
                        const Real L2   = ((k2 == 0) ? Real(0.055) : Real(0.050)) * sc;
                        const Real az2  = az + (d_az + rng.uniform(Real(-2.0), Real(2.0))) * deg2rad;
                        const Real el2  = elev + (d_el + rng.uniform(Real(-2.0), Real(2.0))) * deg2rad;
                        const Real r2_t = Real(0.0038) * sc;
                        const Real tx2  = bx1 + L2 * std::cos(el2) * std::cos(az2);
                        const Real ty2  = by1 + L2 * std::cos(el2) * std::sin(az2);
                        const Real tz2  = bz1 + L2 * std::sin(el2);
                        implicit_fun.add_segment(bx1, by1, bz1, tx2, ty2, tz2, Real(0.0056) * sc, r2_t);
                        max_crown_z = amrex::max(max_crown_z, tz2 + r2_t);
                        min_tip_d   = amrex::min(min_tip_d, Real(2.0) * r2_t);
                    }
                }

                implicit_fun.finalize_tree(t, xc, yc, s_beg, implicit_fun.n_segs);
            }

            Print() << "Building EB 3D branching-tree stand (" << n_trees << " trees, "
                    << implicit_fun.n_segs << " tapered capsules, max_z=" << max_crown_z
                    << " m, min_tip_d=" << min_tip_d * Real(1000.0) << " mm)\n";
            erf_eb_trees::SampledTreeIF sampled_trees(implicit_fun, geom[max_level], max_crown_z);
            auto gshop = EB2::makeShop(sampled_trees.getIF());
            if (build_eb_for_multigrid) {
                EB2::Build(gshop, geom[max_level], max_level, max_coarsening_level,
                           ngrow_for_eb, build_coarse_level_by_coarsening);
            } else {
                EB2::Build(gshop, this->Geom(), ngrow_for_eb);
            }
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        }
    }

    if ( solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
        constexpr int ngrow_for_eb = 4;
        Print() << "Building EB factories: "
                << (use_native_fc_factories() ? "native face-centered" : "cell-centered")
                << "\n";
        if (geometry == "terrain") {
            if (defer_fitted_building_eb()) {
                Print() << "Building EB geometry: deferred until level z_phys is available\n";
                return;
            }
            Box full_buildings_bx(surroundingNodes(geom[max_level].Domain()));
            full_buildings_bx.grow(3);
            FArrayBox buildings_fab(makeSlab(full_buildings_bx,2,0),1);
            double dummy_time = 0.0;
            prob->init_buildings_surface(geom[max_level], buildings_fab, dummy_time);
            TerrainIF implicit_fun(buildings_fab, geom[max_level], stretched_dz_d[max_level],
                                   /*a_periodic_wrap=*/false,
                                   /*a_zero_outside_data=*/false,
                                   /*a_height_is_computational=*/false,
                                   /*a_zero_height_is_regular=*/true);
            auto gshop = EB2::makeShop(implicit_fun);
            EB2::Build(gshop, this->Geom(), ngrow_for_eb);
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "plane") {
            amrex::Abort("plane geometry is not supported with ImmersedForcing for buildings");
        } else if (geometry == "box") {
            RealArray box_lo{zero, zero, zero};
            RealArray box_hi{zero, zero, zero};
            pp_eb2.queryAdd("box_lo", box_lo);
            pp_eb2.queryAdd("box_hi", box_hi);
            EB2::BoxIF implicit_fun(box_lo, box_hi, false);
            auto gshop = EB2::makeShop(implicit_fun);
            EB2::Build(gshop, this->Geom(), ngrow_for_eb);
#if USE_FC_FACTORY
            if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        } else if (geometry == "sphere") {
            amrex::Abort("sphere geometry is not supported with ImmersedForcing for buildings");
        }
    }

    if (!EB2::IndexSpace::empty()) {
        for (int lev = 0; lev <= max_level; ++lev) {
            eb_index_space[lev] = &EB2::IndexSpace::top();
        }
    }
}

/**
 * Build immersed-building EB geometry after a level's mapped nodal heights exist.
 * Physical AGL building heights are inverted through each z_phys column into computational z;
 * the resulting compact two-dimensional roof is what EB2 evaluates.
 */
void
ERF::build_fitted_building_eb (int lev)
{
    if (!defer_fitted_building_eb()) { return; }
    AMREX_ALWAYS_ASSERT(z_phys_nd[lev] != nullptr);

    // A previous life of this level (regrid) may own another mapped index space.
    eb[lev]->clear_factories();
    if (eb_index_space[lev] != nullptr) {
        EB2::IndexSpace::erase(const_cast<EB2::IndexSpace*>(eb_index_space[lev]));
        eb_index_space[lev] = nullptr;
        mapped_building_roof[lev].reset();
    }

    constexpr int ngrow_for_eb = 4;
    const bool active = building_immersed_forcing_active(lev);

    ParmParse pp_erf("erf");
    std::string text_file;
    const bool use_text = pp_erf.query("buildings_file_name", text_file);

    // WRF source at this level, or the closest coarser supplied WRF source for a fileless
    // or variable-less finer level. Piecewise-constant prolongation keeps building edges sharp.
    // Every other fitted-mesh path, including an explicit text file with WRFInput, continues
    // to obtain its heights through the problem's existing init_buildings_surface hook.
    const bool use_wrf_height = solverChoice.init_type == InitType::WRFInput && !use_text;
    const MultiFab* wrf_height = nullptr;
    int source_lev = lev;
    std::unique_ptr<MultiFab> prolonged_height;
    if (use_wrf_height) {
        for (int l = lev; l >= 0 && wrf_height == nullptr; --l) {
            wrf_height = wrf_surface_fields.get(l, WRFSurfaceFields::Field::BuildingHeights);
            if (wrf_height != nullptr) { source_lev = l; }
        }
        if (wrf_height != nullptr && source_lev < lev) {
            prolonged_height = prolong_surface_field(*wrf_height, source_lev, lev,
                                                      grids[lev], dmap[lev], refRatio());
            wrf_height = prolonged_height.get();
        }
    }

    if (!active || (use_wrf_height && wrf_height == nullptr)) {
        if (active) {
            Abort("Immersed buildings are active at level " + std::to_string(lev) +
                  ", but neither erf.buildings_file_name nor building_heights in this or a "
                  "coarser eligible wrfinput file supplies their heights");
        }
        auto shop = EB2::makeShop(EB2::AllRegularIF());
        EB2::Build(shop, geom[lev], 0, 0, ngrow_for_eb, false);
#if USE_FC_FACTORY
        if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        eb_index_space[lev] = &EB2::IndexSpace::top();
    } else {
        Box roof_box = surroundingNodes(grids[lev].minimalBox());
        roof_box.grow(1);
        Box allowed = surroundingNodes(geom[lev].Domain()); allowed.grow(3);
        roof_box &= allowed;
        roof_box.makeSlab(2, geom[lev].Domain().smallEnd(2));

        // Keep explicit text and WRF sources cropped to their building footprints.
        // A problem initializer may prescribe a height anywhere on this level, so it
        // retains the full level footprint below.
        if (use_text) {
            const auto& table = erf_terrain_file::ReadHeightTable(
                text_file, false, geom[lev].ProbLoArray(), geom[lev].ProbHiArray(),
                /*require_domain_coverage=*/false);
            const auto prob_lo = geom[lev].ProbLoArray();
            const auto dx = geom[lev].CellSizeArray();
            const auto xr = building_table_range(table.x, prob_lo[0], dx[0],
                                                 roof_box.smallEnd(0), roof_box.bigEnd(0));
            const auto yr = building_table_range(table.y, prob_lo[1], dx[1],
                                                 roof_box.smallEnd(1), roof_box.bigEnd(1));
            if (xr.first <= xr.second && yr.first <= yr.second) {
                roof_box.setSmall(0, xr.first); roof_box.setBig(0, xr.second);
                roof_box.setSmall(1, yr.first); roof_box.setBig(1, yr.second);
            } else {
                // This level does not touch the table. A single zero-height node plus
                // TerrainIF's zero-outside behavior represents an all-regular level.
                const IntVect p(grids[lev].minimalBox().smallEnd(0),
                                grids[lev].minimalBox().smallEnd(1),
                                geom[lev].Domain().smallEnd(2));
                roof_box = Box(p, p);
            }
        } else if (use_wrf_height) {
            // The WRF field itself follows this level's distributed grids.  TerrainIF holds
            // one compact slab, however, so retain only the footprint of its nonzero building
            // cells (and one zero-height nodal ring around it), not the bounding box of every
            // fine grid.  The latter can be enormous for scattered AMR patches and is otherwise
            // replicated in managed memory on every rank below.
            const int sentinel_lo = std::numeric_limits<int>::max();
            const int sentinel_hi = std::numeric_limits<int>::lowest();
            Gpu::DeviceScalar<int> d_ilo(sentinel_lo), d_ihi(sentinel_hi);
            Gpu::DeviceScalar<int> d_jlo(sentinel_lo), d_jhi(sentinel_hi);
            int* const ilo = d_ilo.dataPtr();
            int* const ihi = d_ihi.dataPtr();
            int* const jlo = d_jlo.dataPtr();
            int* const jhi = d_jhi.dataPtr();
            for (MFIter mfi(*wrf_height); mfi.isValid(); ++mfi) {
                const auto h = wrf_height->const_array(mfi);
                ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
                    if (h(i,j,k) > zero) {
                        Gpu::Atomic::Min(ilo, i); Gpu::Atomic::Max(ihi, i);
                        Gpu::Atomic::Min(jlo, j); Gpu::Atomic::Max(jhi, j);
                    }
                });
            }
            Gpu::streamSynchronize();
            int i_lo = d_ilo.dataValue(), i_hi = d_ihi.dataValue();
            int j_lo = d_jlo.dataValue(), j_hi = d_jhi.dataValue();
            ParallelDescriptor::ReduceIntMin(i_lo); ParallelDescriptor::ReduceIntMax(i_hi);
            ParallelDescriptor::ReduceIntMin(j_lo); ParallelDescriptor::ReduceIntMax(j_hi);
            if (i_lo <= i_hi && j_lo <= j_hi) {
                roof_box.setSmall(0, amrex::max(roof_box.smallEnd(0), i_lo-1));
                roof_box.setBig  (0, amrex::min(roof_box.bigEnd(0),   i_hi+2));
                roof_box.setSmall(1, amrex::max(roof_box.smallEnd(1), j_lo-1));
                roof_box.setBig  (1, amrex::min(roof_box.bigEnd(1),   j_hi+2));
            } else {
                // A valid all-zero WRF field describes no buildings.  One zero node is
                // sufficient for TerrainIF's zero-outside-data representation.
                const IntVect p(grids[lev].minimalBox().smallEnd(0),
                                grids[lev].minimalBox().smallEnd(1),
                                geom[lev].Domain().smallEnd(2));
                roof_box = Box(p, p);
            }
        }

        // Problem/text heights are evaluated directly at this level's nodes. WRF values remain
        // on the mass grid and are averaged over the cells touching each node below.
        std::unique_ptr<FArrayBox> problem_height;
        if (!use_wrf_height) {
            problem_height = std::make_unique<FArrayBox>(roof_box, 1);
            prob->init_buildings_surface(geom[lev], *problem_height, 0.0);
        }

        mapped_building_roof[lev] =
            std::make_unique<FArrayBox>(roof_box, 1, The_Managed_Arena());
        const Real missing = -std::numeric_limits<Real>::max();
        mapped_building_roof[lev]->setVal<RunOn::Device>(missing);
        // The physical roof target is assembled from the bottom FAB, then every vertically
        // split z_phys FAB gets a chance to locate it.  Keep it separate from the mapped roof:
        // the latter is filled only by the FAB that brackets the target and is reduced below.
        // Component 1 holds the highest available mapped node in the column, used when a
        // building continues above a partial-depth refined level.
        FArrayBox roof_target(roof_box, 2, The_Managed_Arena());
        roof_target.setVal<RunOn::Device>(missing);
        const auto roof = mapped_building_roof[lev]->array();
        const auto target_roof = roof_target.array();
        const auto problem_h = problem_height ? problem_height->const_array() : Array4<const Real>{};
        const Box hdom = wrf_height ? wrf_height->boxArray().minimalBox() : Box();
        const int h_k = wrf_height ? hdom.smallEnd(2) : 0;
        const int dom_klo = geom[lev].Domain().smallEnd(2);
        const Real comp_lo = geom[lev].ProbLo(2);
        const Real comp_dz = geom[lev].CellSize(2);

        // Each building height is AGL, so form its physical target from the mapped ground
        // height.  Only the FAB at the bottom of a column can do this; the resulting targets
        // are shared among ranks before the full-column search below.
        for (MFIter mfi(*z_phys_nd[lev]); mfi.isValid(); ++mfi) {
            Box nbx = mfi.validbox() & surroundingNodes(grids[lev].minimalBox()) & roof_box;
            if (nbx.isEmpty() || !mfi.validbox().contains(IntVect(nbx.smallEnd(0),
                                                                  nbx.smallEnd(1),dom_klo))) {
                continue;
            }
            nbx.makeSlab(2, dom_klo);
            const auto z = z_phys_nd[lev]->const_array(mfi);
            const auto h = wrf_height ? wrf_height->const_array(mfi) : Array4<const Real>{};
            const Dim3 hlo = wrf_height ? lbound((*wrf_height)[mfi].box()) : Dim3{};
            const Dim3 hhi = wrf_height ? ubound((*wrf_height)[mfi].box()) : Dim3{};

            ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                Real bh = zero;
                if (!use_wrf_height) {
                    bh = problem_h(i,j,dom_klo);
                } else {
                    const int i0 = amrex::min(amrex::max(i-1,hlo.x),hhi.x);
                    const int i1 = amrex::min(amrex::max(i,  hlo.x),hhi.x);
                    const int j0 = amrex::min(amrex::max(j-1,hlo.y),hhi.y);
                    const int j1 = amrex::min(amrex::max(j,  hlo.y),hhi.y);
                    bh = Real(0.25) * (h(i0,j0,h_k) + h(i1,j0,h_k) +
                                       h(i0,j1,h_k) + h(i1,j1,h_k));
                }
                if (bh > zero) { target_roof(i,j,dom_klo,0) = z(i,j,dom_klo) + bh; }
            });
        }
        Gpu::streamSynchronize();
        ParallelAllReduce::Max(roof_target.dataPtr(), roof_target.size(),
                               ParallelContext::CommunicatorAll());

        // A level may be a cuboid below the coarse domain top, but its grids may also be split
        // into several FABs in z. Search every available vertical segment instead of clamping a
        // roof to the top of the bottom FAB.
        for (MFIter mfi(*z_phys_nd[lev]); mfi.isValid(); ++mfi) {
            Box search_bx = roof_box;
            search_bx.setSmall(2, mfi.validbox().smallEnd(2));
            search_bx.setBig  (2, mfi.validbox().bigEnd(2));
            Box nbx = mfi.validbox() & search_bx;
            if (nbx.isEmpty()) { continue; }
            const int k_lo = nbx.smallEnd(2);
            const int k_hi = nbx.bigEnd(2);
            if (k_lo >= k_hi) { continue; }
            nbx.makeSlab(2, k_lo);
            const auto z = z_phys_nd[lev]->const_array(mfi);
            ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept {
                const Real target = target_roof(i,j,dom_klo,0);
                if (target == missing) { return; }
                const Real column_top = comp_lo + Real(k_hi-dom_klo)*comp_dz;
                target_roof(i,j,dom_klo,1) =
                    amrex::max(target_roof(i,j,dom_klo,1), column_top);
                for (int k = k_lo; k < k_hi; ++k) {
                    const Real z0 = z(i,j,k);
                    const Real z1 = z(i,j,k+1);
                    if (target >= z0 && target <= z1) {
                        const Real f = (z1 > z0) ?
                            amrex::Clamp((target-z0)/(z1-z0), Real(0), Real(1)) : Real(0);
                        roof(i,j,dom_klo) =
                            comp_lo + (Real(k-dom_klo)+f)*comp_dz;
                        break;
                    }
                }
            });
        }
        Gpu::streamSynchronize();
        ParallelAllReduce::Max(roof_target.dataPtr(), roof_target.size(),
                               ParallelContext::CommunicatorAll());
        ParallelAllReduce::Max(mapped_building_roof[lev]->dataPtr(),
                               mapped_building_roof[lev]->size(),
                               ParallelContext::CommunicatorAll());
        ParallelFor(roof_box, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
            if (roof(i,j,k) == missing) {
                // A partial-depth fine cuboid does not need to contain a building's actual
                // roof.  Keep its available column solid to its highest node; a coarser level
                // that reaches higher maps and represents the remaining part of the building.
                roof(i,j,k) = target_roof(i,j,k,0) == missing ? comp_lo :
                              target_roof(i,j,k,1);
            }
        });
        Gpu::streamSynchronize();

        TerrainIF mapped_if(*mapped_building_roof[lev], geom[lev], stretched_dz_d[lev],
                            geom[lev].isAnyPeriodic(), true, true, true);
        auto shop = EB2::makeShop(mapped_if);
        EB2::Build(shop, geom[lev], 0, 0, ngrow_for_eb, false);
#if USE_FC_FACTORY
        if (use_native_fc_factories()) { EB2::BuildFC(); }
#endif
        eb_index_space[lev] = &EB2::IndexSpace::top();
        Print() << "Mapped building roof at level " << lev << " from "
                << (!use_wrf_height ?
                    (use_text ? "erf.buildings_file_name" : "the problem building initializer") :
                    (source_lev == lev ? "this level's building_heights" :
                     "level " + std::to_string(source_lev) + " building_heights"))
                << " through z_phys on " << roof_box.length(0) << " x "
                << roof_box.length(1) << " nodes\n";
    }

    const EB2::Level& eb_level = eb_index_space[lev]->getLevel(geom[lev]);
    if (use_native_fc_factories()) {
        eb[lev]->make_all_factories(lev, geom[lev], grids[lev], dmap[lev], eb_level);
    } else {
        eb[lev]->make_cc_factory(lev, geom[lev], grids[lev], dmap[lev], eb_level);
    }

    // The build above left this level's one-domain space on top. Restore the multilevel
    // all-regular interpolation space before any AMReX coarse/fine fill is attempted.
    rebuild_fitted_building_fillpatch_index_space();
}
