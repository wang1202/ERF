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
#include "AMReX_EB2_IF_Sphere.H"
#include "AMReX_EB2_IF_Plane.H"
#include "AMReX_EB2_IF_Union.H"

#include "ERF_EBIFTerrain.H"
#include "ERF_EBIFBuildings.H"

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
    if (solverChoice.buildings_fc_factories &&
        solverChoice.buildings_type == BuildingsType::ImmersedForcing &&
        solverChoice.terrain_type == TerrainType::StaticFittedMesh) {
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
        }
    }

    if ( solverChoice.buildings_type == BuildingsType::ImmersedForcing) {
        constexpr int ngrow_for_eb = 4;
        Print() << "Building EB factories: "
                << (use_native_fc_factories() ? "native face-centered" : "cell-centered")
                << "\n";
        if (geometry == "terrain") {
            Box buildings_bx(surroundingNodes(geom[max_level].Domain())); buildings_bx.grow(3);
            FArrayBox buildings_fab(makeSlab(buildings_bx,2,0),1);
            double dummy_time = 0.0;
            prob->init_buildings_surface(geom[max_level], buildings_fab, dummy_time);
            TerrainIF implicit_fun(buildings_fab, geom[max_level], stretched_dz_d[max_level]);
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
}
