#include <catch2/catch.hpp>

#include "share/diagnostics/register_diagnostics.hpp"
#include "share/field/field_utils.hpp"
#include "share/grid/point_grid.hpp"
#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace scream {
namespace {

using gid_type = AbstractGrid::gid_type;

constexpr int ngcols = 24;
constexpr int nlevs = 3;
constexpr int nsteps = 4;
constexpr int dt = 10;

// The model grid is a 3x8 lattice: lat in {-60,0,60}, lon in {0,45,...,315}
double model_lat(const gid_type gid) { return -60.0 + 60.0 * (gid / 8); }
double model_lon(const gid_type gid) { return 45.0 * (gid % 8); }
Real field_value(const gid_type gid, const int lev) { return 100 * gid + lev; }

// Must stay in sync with the formulas in track_sampling.cpp: the point of this
// reference is to test selection, windows, and MPI assembly, not the formula.
double norm_lon(double lon)
{
  lon = std::fmod(lon + 180.0, 360.0);
  if (lon < 0.0) {
    lon += 360.0;
  }
  return lon - 180.0;
}

double distance(double lat1, double lon1, double lat2, double lon2)
{
  const double d2r = 0.017453292519943295769;
  const double sin_dlat = std::sin((lat2 - lat1) * d2r / 2.0);
  const double sin_dlon = std::sin(norm_lon(lon2 - lon1) * d2r / 2.0);
  const double a = sin_dlat * sin_dlat + std::cos(lat1 * d2r) *
                   std::cos(lat2 * d2r) * sin_dlon * sin_dlon;
  return 2.0 * 6371000.0 * std::asin(std::sqrt(std::min(1.0, a)));
}

struct Point {
  double time;  // seconds since the run start
  double lat;
  double lon;
};

// File reference time is 10s after the run start, so the first points
// have negative offsets from the file epoch
const double file_epoch_shift = 10.0;
const std::vector<Point> track = {
    {0.0, 0.0, 0.0},       // on the start boundary: excluded by (start,end]
    {10.0, 0.0, 22.5},     // step 1 end boundary; equidistant from two columns
    {15.0, 60.0, 350.0},   // step 2; wraps around longitude 0
    {20.0, -89.0, 100.0},  // step 2 end boundary; near the south pole
    {35.0, 5.0, -170.0},   // step 4; negative input longitude
    {70.0, 0.0, 0.0}};     // after the run

std::vector<gid_type> reference_columns(const Point& p, const int nclosest,
                                        const double max_distance)
{
  std::vector<std::pair<double, gid_type>> all;
  for (gid_type g = 0; g < ngcols; ++g) {
    all.emplace_back(distance(p.lat, norm_lon(p.lon), model_lat(g),
                              model_lon(g)),
                     g);
  }
  std::sort(all.begin(), all.end());
  std::vector<gid_type> result;
  for (const auto& [d, g] : all) {
    if (d > max_distance || static_cast<int>(result.size()) == nclosest) {
      break;
    }
    result.push_back(g);
  }
  return result;
}

void write_track_file(const std::string& filename, const std::string& calendar,
                      const ekat::Comm& comm)
{
  scorpio::register_file(filename, scorpio::FileMode::Write);
  scorpio::define_dim(filename, "obs", static_cast<int>(track.size()));
  scorpio::define_var(filename, "time", {"obs"}, "double");
  scorpio::define_var(filename, "lat", {"obs"}, "double");
  scorpio::define_var(filename, "lon", {"obs"}, "double");
  scorpio::set_attribute(filename, "time", "units",
                         std::string("seconds since 2000-01-01 00:00:10"));
  if (!calendar.empty()) {
    scorpio::set_attribute(filename, "time", "calendar", calendar);
  }
  scorpio::enddef(filename);
  std::vector<double> t, lat, lon;
  for (const auto& p : track) {
    t.push_back(p.time - file_epoch_shift);
    lat.push_back(p.lat);
    lon.push_back(p.lon);
  }
  scorpio::write_var(filename, "time", t.data());
  scorpio::write_var(filename, "lat", lat.data());
  scorpio::write_var(filename, "lon", lon.data());
  scorpio::release_file(filename);
  comm.barrier();
}

std::shared_ptr<AbstractDiagnostic> make_diag(
    const ekat::Comm& comm, const std::shared_ptr<const AbstractGrid>& grid,
    const std::string& file, const int nclosest, const double max_distance,
    const Field& f, const std::string& output = "value")
{
  ekat::ParameterList params;
  params.set("grid_name", grid->name());
  params.set<std::string>("field_name", f.name());
  params.set<std::string>("track_file", file);
  params.set<int>("nclosest", nclosest);
  if (output != "value") {
    params.set<std::string>("output", output);
  }
  if (max_distance > 0) {
    params.set<double>("max_distance", max_distance);
  }
  auto diag = DiagnosticFactory::instance().create("TrackSampling", comm,
                                                   params, grid);
  diag->set_input_field(f);
  return diag;
}

}  // namespace

TEST_CASE("track_sampling")
{
  using namespace ShortFieldTagsNames;
  using namespace ekat::units;

  ekat::Comm comm(MPI_COMM_WORLD);
  scorpio::init_subsystem(comm);
  register_diagnostics();

  auto deg = ekat::units::none.rename("degrees");
  auto grid = create_point_grid("physics", ngcols, nlevs, comm);
  auto lat = grid->create_geometry_data("lat", grid->get_2d_scalar_layout(), deg);
  auto lon = grid->create_geometry_data("lon", grid->get_2d_scalar_layout(), deg);
  const int nlcols = grid->get_num_local_dofs();
  const auto gids = grid->get_dofs_gids().get_view<const gid_type*, Host>();
  {
    auto lat_h = lat.get_view<Real*, Host>();
    auto lon_h = lon.get_view<Real*, Host>();
    for (int i = 0; i < nlcols; ++i) {
      lat_h(i) = model_lat(gids(i));
      lon_h(i) = model_lon(gids(i));
    }
    lat.sync_to_dev();
    lon.sync_to_dev();
  }

  const std::string file = "track_sampling_test_track.nc";
  const std::string noleap_file = "track_sampling_test_noleap.nc";
  write_track_file(file, "", comm);
  write_track_file(noleap_file, "noleap", comm);

  Field f3d(FieldIdentifier("f3d", grid->get_3d_scalar_layout(LEV), K,
                            grid->name()));
  f3d.allocate_view();
  Field f2d(FieldIdentifier("f2d", grid->get_2d_scalar_layout(), K,
                            grid->name()));
  f2d.allocate_view();
  {
    auto f3_h = f3d.get_view<Real**, Host>();
    auto f2_h = f2d.get_view<Real*, Host>();
    for (int i = 0; i < nlcols; ++i) {
      f2_h(i) = field_value(gids(i), 0);
      for (int k = 0; k < nlevs; ++k) {
        f3_h(i, k) = field_value(gids(i), k);
      }
    }
    f3d.sync_to_dev();
    f2d.sync_to_dev();
  }

  SECTION("rejects invalid configuration") {
    auto bad_calendar = make_diag(comm, grid, noleap_file, 1, -1, f2d);
    REQUIRE_THROWS(bad_calendar->initialize());

    ekat::ParameterList params;
    params.set("grid_name", grid->name());
    params.set<std::string>("field_name", "f2d");
    params.set<std::string>("track_file", file);
    params.set<int>("nclosest", 0);
    REQUIRE_THROWS(DiagnosticFactory::instance().create("TrackSampling", comm,
                                                        params, grid));
    params.set<int>("nclosest", ngcols + 1);
    REQUIRE_THROWS(DiagnosticFactory::instance().create("TrackSampling", comm,
                                                        params, grid));
    params.set<int>("nclosest", 1);
    params.set<double>("max_distance", -1.0);
    REQUIRE_THROWS(DiagnosticFactory::instance().create("TrackSampling", comm,
                                                        params, grid));
  }

  struct Config {
    int nclosest;
    double max_distance;
  };
  // The max distance only keeps the neighbors within ~25 degrees at the equator
  for (const auto cfg : {Config{1, -1}, Config{3, -1}, Config{4, 3.0e6}}) {
    SECTION("nclosest=" + std::to_string(cfg.nclosest) +
            " max_distance=" + std::to_string(cfg.max_distance)) {
      auto diag3 = make_diag(comm, grid, file, cfg.nclosest, cfg.max_distance, f3d);
      auto diag2 = make_diag(comm, grid, file, cfg.nclosest, cfg.max_distance, f2d);
      diag3->initialize();
      diag2->initialize();

      auto out3 = diag3->get();
      auto out2 = diag2->get();
      const int nslots = static_cast<int>(track.size()) * cfg.nclosest;
      REQUIRE(out3.get_header().get_identifier().get_layout().dim(0) == nslots);
      REQUIRE(out3.get_header().get_identifier().get_layout().dim(1) == nlevs);
      REQUIRE(out2.get_header().get_identifier().get_layout().dim(0) == nslots);
      REQUIRE(out3.has_valid_mask());

      // Both diags share the same track dimension (same file/layout rules)
      REQUIRE(out3.get_header().get_identifier().get_layout().name(0) ==
              out2.get_header().get_identifier().get_layout().name(0));

      std::vector<int> times_sampled(track.size(), 0);
      util::TimeStamp start({2000, 1, 1}, {0, 0, 0});
      for (int step = 0; step < nsteps; ++step) {
        auto end = start + dt;
        diag3->init_timestep(start);
        diag2->init_timestep(start);
        f3d.get_header().get_tracking().update_time_stamp(end);
        f2d.get_header().get_tracking().update_time_stamp(end);
        diag3->compute(end);
        diag2->compute(end);

        out3.sync_to_host();
        out2.sync_to_host();
        out3.get_valid_mask().sync_to_host();
        out2.get_valid_mask().sync_to_host();
        const auto v3 = out3.get_view<const Real**, Host>();
        const auto m3 = out3.get_valid_mask().get_view<const int**, Host>();
        const auto v2 = out2.get_view<const Real*, Host>();
        const auto m2 = out2.get_valid_mask().get_view<const int*, Host>();

        const double t0 = step * dt;
        const double t1 = t0 + dt;
        for (int ip = 0; ip < static_cast<int>(track.size()); ++ip) {
          const auto& p = track[ip];
          const bool active = t0 < p.time && p.time <= t1;
          times_sampled[ip] += active ? 1 : 0;
          const auto expected = reference_columns(
              p, cfg.nclosest, cfg.max_distance > 0
                                   ? cfg.max_distance
                                   : std::numeric_limits<double>::infinity());
          for (int n = 0; n < cfg.nclosest; ++n) {
            const int slot = ip * cfg.nclosest + n;
            const bool valid = active && n < static_cast<int>(expected.size());
            REQUIRE(m2(slot) == (valid ? 1 : 0));
            if (valid) {
              REQUIRE(v2(slot) == field_value(expected[n], 0));
            }
            for (int k = 0; k < nlevs; ++k) {
              REQUIRE(m3(slot, k) == (valid ? 1 : 0));
              if (valid) {
                REQUIRE(v3(slot, k) == field_value(expected[n], k));
              }
            }
          }
        }
        start = end;
      }
      // Every in-run point is sampled exactly once, the others never
      REQUIRE(times_sampled == std::vector<int>({0, 1, 1, 1, 1, 0}));
    }
  }

  for (const auto cfg : {Config{2, -1}, Config{4, 3.0e6}}) {
    SECTION("companion outputs nclosest=" + std::to_string(cfg.nclosest) +
            " max_distance=" + std::to_string(cfg.max_distance)) {
      REQUIRE_THROWS(make_diag(comm, grid, file, cfg.nclosest,
                               cfg.max_distance, f2d, "bogus"));

      const std::vector<std::string> kinds = {"obs_lat",   "obs_lon",
                                              "model_lat", "model_lon",
                                              "distance",  "gid"};
      std::vector<std::shared_ptr<AbstractDiagnostic>> diags;
      for (const auto& kind : kinds) {
        diags.push_back(make_diag(comm, grid, file, cfg.nclosest,
                                  cfg.max_distance, f2d, kind));
        diags.back()->initialize();
        REQUIRE(diags.back()->get().name() == "f2d_track_" + kind);
        REQUIRE(diags.back()->get().get_header().get_identifier()
                    .get_layout().dim(0) ==
                static_cast<int>(track.size()) * cfg.nclosest);
      }
      REQUIRE(diags[4]->get().get_header().get_identifier().get_units() ==
              ekat::units::m);

      util::TimeStamp start({2000, 1, 1}, {0, 0, 0});
      for (int step = 0; step < nsteps; ++step) {
        auto end = start + dt;
        f2d.get_header().get_tracking().update_time_stamp(end);
        for (auto& d : diags) {
          d->init_timestep(start);
          d->compute(end);
          d->get().sync_to_host();
          d->get().get_valid_mask().sync_to_host();
        }
        for (int ip = 0; ip < static_cast<int>(track.size()); ++ip) {
          const auto& p = track[ip];
          const bool active = step * dt < p.time && p.time <= (step + 1) * dt;
          const auto expected = reference_columns(
              p, cfg.nclosest, cfg.max_distance > 0
                                   ? cfg.max_distance
                                   : std::numeric_limits<double>::infinity());
          for (int n = 0; n < cfg.nclosest; ++n) {
            const int slot = ip * cfg.nclosest + n;
            const bool valid = active && n < static_cast<int>(expected.size());
            const auto g = valid ? expected[n] : gid_type{0};
            const std::vector<double> truth = {
                p.lat, p.lon, model_lat(g), model_lon(g),
                distance(p.lat, norm_lon(p.lon), model_lat(g), model_lon(g)),
                static_cast<double>(g)};
            for (size_t i = 0; i < kinds.size(); ++i) {
              const auto v = diags[i]->get().get_view<const Real*, Host>();
              const auto m =
                  diags[i]->get().get_valid_mask().get_view<const int*, Host>();
              REQUIRE(m(slot) == (valid ? 1 : 0));
              if (valid) {
                REQUIRE(v(slot) == Approx(truth[i]).margin(1e-6));
              }
            }
          }
        }
        start = end;
      }
    }
  }



  scorpio::finalize_subsystem();
}

}  // namespace scream
