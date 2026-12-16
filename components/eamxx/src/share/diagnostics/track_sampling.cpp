#include "track_sampling.hpp"

#include "share/scorpio_interface/eamxx_scorpio_interface.hpp"

#include <ekat_comm.hpp>
#include <ekat_string_utils.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace scream {
namespace {

constexpr double earth_radius_m = 6371000.0;
constexpr double deg_to_rad = 0.017453292519943295769;

// Accepted spellings of the track coordinate units, as CF writers use them
const std::vector<std::string> degrees_north_units = {
    "degrees_north", "degree_north", "degrees_N", "degree_N"};
const std::vector<std::string> degrees_east_units = {
    "degrees_east", "degree_east", "degrees_E", "degree_E"};

void check_degree_units(const std::string& filename, const std::string& var,
                        const std::vector<std::string>& accepted)
{
  using namespace scorpio;
  const bool present = has_attribute(filename, var, "units");
  const std::string units =
      present ? get_attribute<std::string>(filename, var, "units") : "";
  const bool ok = present && std::find(accepted.begin(), accepted.end(),
                                       units) != accepted.end();
  EKAT_REQUIRE_MSG(ok,
      "TrackSampling requires degrees for the track coordinates.\n"
      " - track file: " + filename + "\n"
      " - variable: " + var + "\n"
      " - attribute: units\n"
      " - found: " + (present ? "'" + units + "'" : std::string("(missing)")) + "\n"
      " - accepted: " + ekat::join(accepted, ", ") + "\n");
}

struct Candidate {
  double distance;
  AbstractGrid::gid_type gid;
};

bool candidate_less(const Candidate& a, const Candidate& b)
{
  return a.distance < b.distance ||
         (a.distance == b.distance && a.gid < b.gid);
}

double normalize_lon(double lon)
{
  lon = std::fmod(lon + 180.0, 360.0);
  if (lon < 0.0) {
    lon += 360.0;
  }
  return lon - 180.0;
}

std::string track_dimension_name(const std::string& track_dimension,
                                 const std::string& track_file,
                                 const int nclosest)
{
  std::uint64_t hash = 14695981039346656037ull;
  for (const auto c : track_file) {
    hash ^= static_cast<unsigned char>(c);
    hash *= 1099511628211ull;
  }

  std::string sanitized_dimension;
  sanitized_dimension.reserve(track_dimension.size());
  for (const auto c : track_dimension) {
    sanitized_dimension.push_back(
        std::isalnum(static_cast<unsigned char>(c)) || c == '_'
            ? c
            : '_');
  }

  // nclosest is written in decimal: std::hex below must not apply to it
  std::ostringstream name;
  name << "dim_track_" << sanitized_dimension << "_" << nclosest << "_"
       << std::hex << hash;
  return name.str();
}

double haversine_distance(double lat1, double lon1, double lat2, double lon2)
{
  const double lat1_rad = lat1 * deg_to_rad;
  const double lat2_rad = lat2 * deg_to_rad;
  const double dlat = (lat2 - lat1) * deg_to_rad;
  const double dlon = normalize_lon(lon2 - lon1) * deg_to_rad;
  const double sin_dlat = std::sin(dlat / 2.0);
  const double sin_dlon = std::sin(dlon / 2.0);
  const double a = sin_dlat * sin_dlat +
                   std::cos(lat1_rad) * std::cos(lat2_rad) *
                       sin_dlon * sin_dlon;
  return 2.0 * earth_radius_m * std::asin(std::sqrt(std::min(1.0, a)));
}

util::TimeStamp apply_time_offset(const util::TimeStamp& reference,
                                  const double offset)
{
  EKAT_REQUIRE_MSG(std::isfinite(offset),
      "TrackSampling time offset is outside the supported range.\n");
  auto result = reference;
  if (offset >= 0.0) {
    result += offset;
  } else {
    const double seconds_back = std::ceil(-offset);
    EKAT_REQUIRE_MSG(seconds_back <= std::numeric_limits<int>::max(),
        "TrackSampling time offset is outside the supported range.\n");
    const auto whole_seconds = static_cast<int>(seconds_back);
    result = result - whole_seconds;
    const double remainder = seconds_back + offset;
    if (remainder > 0.0) {
      result += remainder;
    }
  }
  return result;
}

void read_track_file(const std::string& filename,
                     TrackSampling::TrackContext& context)
{
  using namespace scorpio;

  register_file(filename, FileMode::Read);
  struct FileGuard {
    const std::string& name;
    ~FileGuard() { scorpio::release_file(name); }
  } file_guard{filename};
  EKAT_REQUIRE_MSG(has_var(filename, "time") &&
                       has_var(filename, "lat") &&
                       has_var(filename, "lon"),
      "TrackSampling requires 'time', 'lat', and 'lon' variables.\n"
      " - track file: " + filename + "\n");

  const auto lat_var = get_var(filename, "lat");
  const auto lon_var = get_var(filename, "lon");
  const auto lat_dims = lat_var.dim_names();
  const auto lon_dims = lon_var.dim_names();
  const auto time_var = get_var(filename, "time");
  const bool record_track =
      lat_dims.empty() && lon_dims.empty() && lat_var.time_dep &&
      lon_var.time_dep && time_var.time_dep && has_time_dim(filename) &&
      get_time_name(filename) == "time";
  EKAT_REQUIRE_MSG((lat_dims.size() == 1 && lat_dims == lon_dims) ||
                       record_track,
      "TrackSampling expects one-dimensional 'lat' and 'lon' variables "
      "on the same track dimension.\n"
      " - track file: " + filename + "\n");
  context.dimension_name = record_track ? "time" : lat_dims.front();

  const auto time_dims = time_var.dim_names();
  EKAT_REQUIRE_MSG((time_dims.size() == 1 &&
                    time_dims.front() == context.dimension_name) ||
                       (time_var.time_dep && context.dimension_name == "time"),
      "TrackSampling expects 'time', 'lat', and 'lon' on the same "
      "one-dimensional track coordinate.\n"
      " - track file: " + filename + "\n");

  const int npoints = get_dimlen(filename, context.dimension_name);
  EKAT_REQUIRE_MSG(npoints > 0,
      "TrackSampling track dimension must not be empty.\n"
      " - track file: " + filename + "\n");

  const auto time_units = get_attribute<std::string>(filename, "time", "units");
  const auto calendar = has_attribute(filename, "time", "calendar")
                            ? get_attribute<std::string>(filename, "time", "calendar")
                            : "standard";
  EKAT_REQUIRE_MSG(calendar == "standard" || calendar == "gregorian" ||
                       calendar == "proleptic_gregorian",
      "TrackSampling supports Gregorian CF calendars only. Files using "
      "noleap/365_day, 360_day, or other calendars are not supported.\n"
      " - calendar: " + calendar + "\n"
      " - track file: " + filename + "\n");
  check_degree_units(filename, "lat", degrees_north_units);
  check_degree_units(filename, "lon", degrees_east_units);
  context.time_units = time_units;

  util::TimeStamp reference_time;
  int time_multiplier = 0;
  std::tie(reference_time, time_multiplier) = parse_cf_time_units(time_units);

  std::vector<double> raw_times(npoints);
  std::vector<double> latitudes(npoints);
  std::vector<double> longitudes(npoints);
  if (time_var.time_dep || lat_var.time_dep || lon_var.time_dep) {
    for (int i = 0; i < npoints; ++i) {
      read_var(filename, "time", &raw_times[i], i);
      read_var(filename, "lat", &latitudes[i], i);
      read_var(filename, "lon", &longitudes[i], i);
    }
  } else {
    read_var(filename, "time", raw_times.data());
    read_var(filename, "lat", latitudes.data());
    read_var(filename, "lon", longitudes.data());
  }

  context.points.clear();
  context.points.reserve(npoints);
  for (int i = 0; i < npoints; ++i) {
    EKAT_REQUIRE_MSG(std::isfinite(raw_times[i]) &&
                         std::isfinite(latitudes[i]) &&
                         std::isfinite(longitudes[i]),
        "TrackSampling found a non-finite track coordinate.\n"
        " - track file: " + filename + "\n"
        " - index: " + std::to_string(i) + "\n");
    EKAT_REQUIRE_MSG(latitudes[i] >= -90.0 && latitudes[i] <= 90.0,
        "TrackSampling latitude is outside [-90, 90].\n"
        " - track file: " + filename + "\n"
        " - index: " + std::to_string(i) + "\n"
        " - latitude: " + std::to_string(latitudes[i]) + "\n");

    TrackSampling::TrackPoint point;
    const double file_seconds = raw_times[i] * time_multiplier;
    point.time = apply_time_offset(reference_time, file_seconds);
    point.file_time_seconds = file_seconds;
    point.lat = latitudes[i];
    point.lon = longitudes[i];
    if (!context.points.empty()) {
      EKAT_REQUIRE_MSG(context.points.back().time <= point.time,
          "TrackSampling track times must be nondecreasing.\n"
          " - track file: " + filename + "\n"
          " - index: " + std::to_string(i) + "\n");
    }
    context.points.push_back(point);
  }
}

// Model geometry, synced to host once per compute call
struct HostGeometry {
  Field lat;
  Field lon;
  Field gids;
  int ncols;
};

// Select the neighbors of every point in 'batch' (identical on all ranks), in
// one collective. Each point's list is committed only once its merge succeeds.
// Every rank must call this with the same batch, or none, or MPI hangs.
void compute_track_selections(TrackSampling::TrackContext& context,
                              const std::vector<int>& batch,
                              const std::string& track_file,
                              const int nclosest, const bool has_max_distance,
                              const double max_distance,
                              const HostGeometry& geo,
                              const ekat::Comm& comm)
{
  if (batch.empty()) {
    return;
  }

  const auto lat = geo.lat.get_view<const Real*, Host>();
  const auto lon = geo.lon.get_view<const Real*, Host>();
  const auto gids = geo.gids.get_view<const AbstractGrid::gid_type*, Host>();
  const int ncols = geo.ncols;

  // Invalid coordinates are detected on every rank before any collective, so
  // no rank throws while the others wait in MPI
  int local_bad = 0;
  for (int col = 0; col < ncols; ++col) {
    if (!(std::isfinite(lat(col)) && std::isfinite(lon(col)) &&
          lat(col) >= -90.0 && lat(col) <= 90.0)) {
      local_bad = 1;
      break;
    }
  }
  int any_bad = 0;
  comm.all_reduce(&local_bad, &any_bad, 1, MPI_MAX);
  EKAT_REQUIRE_MSG(any_bad == 0,
      "TrackSampling encountered invalid model grid coordinates.\n"
      " - track file: " + track_file + "\n");

  const auto batch_size = batch.size();
  const auto slots_per_rank = batch_size * static_cast<size_t>(nclosest);
  std::vector<double> local_distances(slots_per_rank,
      std::numeric_limits<double>::infinity());
  std::vector<AbstractGrid::gid_type> local_gids(slots_per_rank,
      std::numeric_limits<AbstractGrid::gid_type>::max());

  // Local top nclosest per point, by (distance, gid). Padding stays +inf / max.
  std::vector<Candidate> local_candidates;
  local_candidates.reserve(ncols);
  for (size_t b = 0; b < batch_size; ++b) {
    const auto& point = context.points[batch[b]];
    local_candidates.clear();
    for (int col = 0; col < ncols; ++col) {
      const auto distance = haversine_distance(
          point.lat, point.lon, lat(col), lon(col));
      local_candidates.push_back({distance, gids(col)});
    }
    const int keep = std::min(ncols, nclosest);
    std::nth_element(local_candidates.begin(),
                     local_candidates.begin() + keep - 1,
                     local_candidates.end(), candidate_less);
    std::sort(local_candidates.begin(), local_candidates.begin() + keep,
              candidate_less);
    for (int k = 0; k < keep; ++k) {
      local_distances[b * nclosest + k] = local_candidates[k].distance;
      local_gids[b * nclosest + k] = local_candidates[k].gid;
    }
  }

  // One collective for the whole batch
  const auto total = static_cast<size_t>(comm.size()) * slots_per_rank;
  std::vector<double> all_distances(total);
  std::vector<AbstractGrid::gid_type> all_gids(total);
  MPI_Allgather(local_distances.data(), static_cast<int>(slots_per_rank),
                MPI_DOUBLE, all_distances.data(),
                static_cast<int>(slots_per_rank), MPI_DOUBLE, comm.mpi_comm());
  MPI_Allgather(local_gids.data(), static_cast<int>(slots_per_rank),
                ekat::get_mpi_type<AbstractGrid::gid_type>(), all_gids.data(),
                static_cast<int>(slots_per_rank),
                ekat::get_mpi_type<AbstractGrid::gid_type>(), comm.mpi_comm());

  // Merge each point from the gathered candidates of all ranks
  std::unordered_map<AbstractGrid::gid_type, int> local_col_by_gid;
  local_col_by_gid.reserve(ncols);
  for (int col = 0; col < ncols; ++col) {
    local_col_by_gid.emplace(gids(col), col);
  }
  for (size_t b = 0; b < batch_size; ++b) {
    const int point_idx = batch[b];
    std::vector<Candidate> candidates;
    candidates.reserve(static_cast<size_t>(comm.size()) * nclosest);
    for (int r = 0; r < comm.size(); ++r) {
      for (int k = 0; k < nclosest; ++k) {
        const size_t i = static_cast<size_t>(r) * slots_per_rank +
                         b * nclosest + k;
        if (all_gids[i] != std::numeric_limits<AbstractGrid::gid_type>::max()) {
          candidates.push_back({all_distances[i], all_gids[i]});
        }
      }
    }
    std::sort(candidates.begin(), candidates.end(), candidate_less);
    candidates.erase(
        std::unique(candidates.begin(), candidates.end(),
                    [](const Candidate& a, const Candidate& b) {
                      return a.gid == b.gid;
                    }),
        candidates.end());

    // Build the list in locals and commit it only once it is complete
    std::vector<double> distances;
    std::vector<AbstractGrid::gid_type> gids_out;
    std::vector<std::pair<int, int>> columns;
    for (const auto& candidate : candidates) {
      if (has_max_distance && candidate.distance > max_distance) {
        break;
      }
      const int neighbor = static_cast<int>(distances.size());
      distances.push_back(candidate.distance);
      gids_out.push_back(candidate.gid);
      const auto local_it = local_col_by_gid.find(candidate.gid);
      if (local_it != local_col_by_gid.end()) {
        columns.emplace_back(local_it->second, neighbor);
      }
      if (static_cast<int>(distances.size()) == nclosest) {
        break;
      }
    }

    context.selected_distance[point_idx] = std::move(distances);
    context.selected_gid[point_idx] = std::move(gids_out);
    context.selected_columns[point_idx] = std::move(columns);
    context.selection_ready[point_idx] = true;
  }
}

template<typename InputView, typename OutputView,
         typename InputMaskView, typename OutputMaskView>
void copy_selected(const std::vector<std::pair<int, int>>& selected,
                   const InputView& input, const InputMaskView& input_mask,
                   const bool has_input_mask, const OutputView& output,
                   const OutputMaskView& output_mask)
{
  for (const auto& [col, slot] : selected) {
    output(slot) = input(col);
    output_mask(slot) = has_input_mask && input_mask(col) == 0 ? 0 : 1;
  }
}

} // namespace

TrackSampling::TrackSampling(const ekat::Comm& comm,
                             const ekat::ParameterList& params,
                             const std::shared_ptr<const AbstractGrid>& grid)
  : AbstractDiagnostic(comm, params, grid)
  , m_nclosest(params.isParameter("nclosest")
                   ? params.get<int>("nclosest") : 1)
  , m_max_distance(params.isParameter("max_distance")
                       ? params.get<double>("max_distance") : 0.0)
  , m_has_max_distance(params.isParameter("max_distance"))
{
  m_field_name = m_params.get<std::string>("field_name");
  m_track_file = m_params.get<std::string>("track_file");
  m_output_kind = params.isParameter("output")
                      ? params.get<std::string>("output") : "value";
  const std::vector<std::string> kinds = {
      "value", "obs_lat", "obs_lon", "obs_time",
      "model_lat", "model_lon", "distance", "gid"};
  EKAT_REQUIRE_MSG(std::find(kinds.begin(), kinds.end(), m_output_kind) != kinds.end(),
      "TrackSampling 'output' must be one of: value, obs_lat, obs_lon, "
      "obs_time, model_lat, model_lon, distance, gid.\n"
      " - output: " + m_output_kind + "\n");
  EKAT_REQUIRE_MSG(!m_track_file.empty(),
      "TrackSampling requires a non-empty 'track_file'.\n");
  EKAT_REQUIRE_MSG(m_nclosest > 0,
      "TrackSampling requires a positive 'nclosest'.\n");
  EKAT_REQUIRE_MSG(m_nclosest <= m_grid->get_num_global_dofs(),
      "TrackSampling 'nclosest' cannot exceed the number of global columns.\n"
      " - nclosest: " + std::to_string(m_nclosest) + "\n"
      " - global columns: " +
          std::to_string(m_grid->get_num_global_dofs()) + "\n");
  EKAT_REQUIRE_MSG(!m_has_max_distance ||
                       (std::isfinite(m_max_distance) && m_max_distance > 0.0),
      "TrackSampling 'max_distance' must be a positive finite distance in meters.\n");

  m_field_in_names.push_back(m_field_name);
}

void TrackSampling::init_timestep(const util::TimeStamp& start_of_step)
{
  m_start_of_step = start_of_step;
}

void TrackSampling::initialize_impl()
{
  using namespace ShortFieldTagsNames;
  EKAT_REQUIRE_MSG(m_grid->is_unique(),
      "TrackSampling requires a grid with unique column ownership.\n"
      " - grid: " + m_grid->name() + "\n");
  std::ostringstream cache_key_stream;
  cache_key_stream.precision(std::numeric_limits<double>::max_digits10);
  cache_key_stream << m_track_file << '\n'
                   << m_nclosest << '\n'
                   << m_has_max_distance << '\n'
                   << m_max_distance << '\n'
                   << static_cast<const void*>(m_grid.get());
  const auto cache_key = cache_key_stream.str();
  static std::mutex cache_mutex;
  static std::map<std::string, std::weak_ptr<TrackContext>> cache;
  {
    std::lock_guard<std::mutex> lock(cache_mutex);
    m_track_context = cache[cache_key].lock();
    if (!m_track_context) {
      m_track_context = std::make_shared<TrackContext>();
      read_track_file(m_track_file, *m_track_context);
      m_track_context->selected_columns.resize(
          m_track_context->points.size());
      m_track_context->selected_distance.resize(
          m_track_context->points.size());
      m_track_context->selected_gid.resize(m_track_context->points.size());
      m_track_context->selection_ready.assign(
          m_track_context->points.size(), false);
      cache[cache_key] = m_track_context;
    }
  }

  const auto& field = m_fields_in.at(m_field_name);
  const auto& field_id = field.get_header().get_identifier();
  const auto& field_layout = field_id.get_layout();
  EKAT_REQUIRE_MSG(field_layout.rank() >= 1 && field_layout.rank() <= 3 &&
                       field_layout.tags().front() == COL,
      "TrackSampling expects a rank-1 to rank-3 input field whose first "
      "dimension is 'COL'.\n"
      " - field name: " + field.name() + "\n"
      " - field layout: " + field_layout.to_string() + "\n");
  EKAT_REQUIRE_MSG(field.data_type() == DataType::RealType,
      "TrackSampling requires a real-valued input field.\n"
      " - field name: " + field.name() + "\n");
  EKAT_REQUIRE_MSG(field_layout.dim(COL) == m_grid->get_num_local_dofs(),
      "TrackSampling input field and grid have different local column counts.\n");

  const long long nslots =
      static_cast<long long>(m_track_context->points.size()) * m_nclosest;
  EKAT_REQUIRE_MSG(nslots <= std::numeric_limits<int>::max(),
      "TrackSampling output dimension exceeds the supported field extent.\n");

  const auto track_dim = track_dimension_name(
      m_track_context->dimension_name, m_track_file, m_nclosest);
  const bool is_value = m_output_kind == "value";
  auto output_layout =
      (is_value ? field_layout : m_grid->get_2d_scalar_layout())
          .clone()
          .strip_dim(COL)
          .prepend_dim(CMP, static_cast<int>(nslots), track_dim);
  if (is_value) {
    const auto output_name = m_field_name + "_track_sampling";
    add_output(field_id.clone(output_name).reset_layout(output_layout));
  } else {
    ekat::units::Units units = ekat::units::none;
    if (m_output_kind == "obs_lat" || m_output_kind == "model_lat") {
      units = ekat::units::none.rename("degrees_north");
    } else if (m_output_kind == "obs_lon" || m_output_kind == "model_lon") {
      units = ekat::units::none.rename("degrees_east");
    } else if (m_output_kind == "distance") {
      units = ekat::units::m;
    } else if (m_output_kind == "obs_time") {
      // Seconds from the file's CF reference time. Units strings are fixed-size.
      const std::string time_units =
          "s since " + m_track_context->time_units.substr(
              m_track_context->time_units.find(" since ") + 7);
      EKAT_REQUIRE_MSG(time_units.size() < ekat::units::UNITS_MAX_STR_LEN,
          "TrackSampling time units are too long to name the obs_time output.\n"
          " - time units: " + m_track_context->time_units + "\n");
      units = ekat::units::s.rename(time_units);
    }
    add_output(FieldIdentifier(m_field_name + "_track_" + m_output_kind,
                               output_layout, units, m_grid->name()));
  }
  get().create_valid_mask(Field::MaskInit::None);
}

void TrackSampling::compute_impl()
{
  using namespace ShortFieldTagsNames;
  const auto& field = m_fields_in.at(m_field_name);
  const auto& field_layout = field.get_header().get_identifier().get_layout();
  // The step end is the time of this compute call, not the input stamp: an input
  // that was not updated this step would otherwise shrink the window.
  const auto end_of_step = m_last_eval_ts;
  EKAT_REQUIRE_MSG(m_start_of_step.is_valid() && end_of_step.is_valid(),
      "TrackSampling requires valid timestep start and end timestamps.\n");

  auto output = get();
  auto output_mask = output.get_valid_mask();
  // The reduces below sum the raw allocation, so it must be exactly the logical
  // layout. A padded allocation would otherwise mix levels across the padding.
  EKAT_REQUIRE_MSG(output.get_header().get_alloc_properties().contiguous() &&
                       output.get_header().get_alloc_properties().get_padding() == 0 &&
                       output_mask.get_header().get_alloc_properties().contiguous() &&
                       output_mask.get_header().get_alloc_properties().get_padding() == 0,
      "TrackSampling requires an unpadded, contiguous output allocation.\n"
      " - output name: " + output.name() + "\n"
      " - output layout: " + output.get_header().get_identifier().get_layout().to_string() + "\n");
  output.deep_copy(0);
  output_mask.deep_copy(0);

  field.sync_to_host();
  if (field.has_valid_mask()) {
    field.get_valid_mask().sync_to_host();
  }
  output.sync_to_host();
  output_mask.sync_to_host();

  // Active points are the same on every rank, since they depend only on the times
  std::vector<int> active_points;
  for (int point_idx = 0;
       point_idx < static_cast<int>(m_track_context->points.size());
       ++point_idx) {
    const auto& point = m_track_context->points[point_idx];
    if (m_start_of_step < point.time && point.time <= end_of_step) {
      active_points.push_back(point_idx);
    }
  }

  // Model geometry, synced once per call and shared by selection and companions.
  // Every rank runs the same collectives in the same order, so no rank can skip
  // the sync on its own.
  const auto geo_lat = m_grid->get_geometry_data("lat");
  const auto geo_lon = m_grid->get_geometry_data("lon");
  const auto geo_gids = m_grid->get_dofs_gids();
  const int ncols_local = m_grid->get_num_local_dofs();
  // Local copies only: no MPI, so this cannot desynchronize the ranks
  geo_lat.sync_to_host();
  geo_lon.sync_to_host();
  geo_gids.sync_to_host();

  std::vector<std::pair<int, int>> selected;
  {
    std::lock_guard<std::mutex> lock(m_track_context->selection_mutex);
    // Only points that are active now and have no selection yet need a
    // collective. The batch is identical on every rank.
    std::vector<int> batch;
    for (const auto point_idx : active_points) {
      if (!m_track_context->selection_ready[point_idx]) {
        batch.push_back(point_idx);
      }
    }
    if (!batch.empty()) {
      HostGeometry geo{geo_lat, geo_lon, geo_gids, ncols_local};
      compute_track_selections(*m_track_context, batch, m_track_file,
                               m_nclosest, m_has_max_distance, m_max_distance,
                               geo, m_comm);
    }
    for (const auto point_idx : active_points) {
      for (const auto& [col, neighbor] :
           m_track_context->selected_columns[point_idx]) {
        selected.emplace_back(col, point_idx * m_nclosest + neighbor);
      }
    }
  }

  if (m_output_kind != "value") {
    auto result = output.get_view<Real*, Host>();
    auto result_mask = output_mask.get_view<int*, Host>();
    const bool is_obs = m_output_kind.rfind("obs_", 0) == 0;
    if (is_obs) {
      // Every rank holds the full track, so no reduction is needed. Slots are
      // valid exactly where a neighbor was selected, matching the value output.
      for (const auto point_idx : active_points) {
        const auto& point = m_track_context->points[point_idx];
        const auto nvalid = m_track_context->selected_distance[point_idx].size();
        for (size_t n = 0; n < nvalid; ++n) {
          const int slot = point_idx * m_nclosest + static_cast<int>(n);
          if (m_output_kind == "obs_lat") {
            result(slot) = point.lat;
          } else if (m_output_kind == "obs_lon") {
            result(slot) = point.lon;
          } else if (m_output_kind == "obs_time") {
            result(slot) = point.file_time_seconds;
          }
          result_mask(slot) = 1;
        }
      }
    } else {
      const auto lat = geo_lat.get_view<const Real*, Host>();
      const auto lon = geo_lon.get_view<const Real*, Host>();
      for (const auto& [col, slot] : selected) {
        const int point_idx = slot / m_nclosest;
        const int neighbor = slot % m_nclosest;
        if (m_output_kind == "model_lat") {
          result(slot) = lat(col);
        } else if (m_output_kind == "model_lon") {
          result(slot) = lon(col);
        } else if (m_output_kind == "distance") {
          result(slot) = m_track_context->selected_distance[point_idx][neighbor];
        } else {
          result(slot) = static_cast<Real>(
              m_track_context->selected_gid[point_idx][neighbor]);
        }
        result_mask(slot) = 1;
      }
      const auto size =
          output.get_header().get_identifier().get_layout().size();
      m_comm.all_reduce(output.get_internal_view_data<Real, Host>(), size,
                        MPI_SUM);
      m_comm.all_reduce(output_mask.get_internal_view_data<int, Host>(), size,
                        MPI_SUM);
    }
    output.sync_to_dev();
    output_mask.sync_to_dev();
    return;
  }

  const bool has_input_mask = field.has_valid_mask();
  auto output_mask_data = output_mask.get_internal_view_data<int, Host>();
  auto output_data = output.get_internal_view_data<Real, Host>();
  const auto output_size =
      output.get_header().get_identifier().get_layout().size();
  if (field_layout.rank() == 1) {
    const auto input = field.get_strided_view<const Real*, Host>();
    auto result = output.get_view<Real*, Host>();
    auto result_mask = output_mask.get_view<int*, Host>();
    if (has_input_mask) {
      const auto input_mask =
          field.get_valid_mask().get_strided_view<const int*, Host>();
      copy_selected(selected, input, input_mask, true, result, result_mask);
    } else {
      Field::strided_view_host_t<const int*> input_mask;
      copy_selected(selected, input, input_mask, false, result, result_mask);
    }
  } else if (field_layout.rank() == 2) {
    const int d1 = field_layout.dim(1);
    const auto input = field.get_strided_view<const Real**, Host>();
    auto result = output.get_view<Real**, Host>();
    auto result_mask = output_mask.get_view<int**, Host>();
    Field::strided_view_host_t<const int**> input_mask;
    if (has_input_mask) {
      input_mask =
          field.get_valid_mask().get_strided_view<const int**, Host>();
    }
    for (const auto& [col, slot] : selected) {
      for (int i = 0; i < d1; ++i) {
        result(slot, i) = input(col, i);
        result_mask(slot, i) =
            !has_input_mask || input_mask(col, i) ? 1 : 0;
      }
    }
  } else {
    const int d1 = field_layout.dim(1);
    const int d2 = field_layout.dim(2);
    const auto input = field.get_strided_view<const Real***, Host>();
    auto result = output.get_view<Real***, Host>();
    auto result_mask = output_mask.get_view<int***, Host>();
    Field::strided_view_host_t<const int***> input_mask;
    if (has_input_mask) {
      input_mask =
          field.get_valid_mask().get_strided_view<const int***, Host>();
    }
    for (const auto& [col, slot] : selected) {
      for (int i = 0; i < d1; ++i) {
        for (int j = 0; j < d2; ++j) {
          result(slot, i, j) = input(col, i, j);
          result_mask(slot, i, j) =
              !has_input_mask || input_mask(col, i, j) ? 1 : 0;
        }
      }
    }
  }

  m_comm.all_reduce(output_data, output_size, MPI_SUM);
  m_comm.all_reduce(output_mask_data, output_size, MPI_SUM);
  output.sync_to_dev();
  output_mask.sync_to_dev();
}

} // namespace scream
