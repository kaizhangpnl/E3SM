#ifndef EAMXX_TRACK_SAMPLING_HPP
#define EAMXX_TRACK_SAMPLING_HPP

#include "share/diagnostics/abstract_diagnostic.hpp"

#include <mutex>
#include <string>
#include <utility>
#include <vector>

namespace scream {

class TrackSampling : public AbstractDiagnostic {
public:
  struct TrackPoint {
    util::TimeStamp time;
    Real lat;
    Real lon;
  };

  struct TrackContext {
    std::string dimension_name;
    std::vector<TrackPoint> points;
    std::vector<std::vector<std::pair<int, int>>> selected_columns;
    // Global neighbors of each point sorted by (distance, gid); same on all ranks
    std::vector<std::vector<double>> selected_distance;
    std::vector<std::vector<AbstractGrid::gid_type>> selected_gid;
    std::vector<bool> selection_ready;
    std::mutex selection_mutex;
  };

  TrackSampling(const ekat::Comm& comm, const ekat::ParameterList& params,
                const std::shared_ptr<const AbstractGrid>& grid);

  std::string name() const { return "TrackSampling"; }

  void init_timestep(const util::TimeStamp& start_of_step) override;

protected:
#ifdef KOKKOS_ENABLE_CUDA
public:
#endif
  void initialize_impl();
  void compute_impl();

protected:
  std::string m_field_name;
  std::string m_track_file;
  std::string m_output_kind;
  int m_nclosest;
  double m_max_distance;
  bool m_has_max_distance;
  util::TimeStamp m_start_of_step;

  std::shared_ptr<TrackContext> m_track_context;
};

} // namespace scream

#endif // EAMXX_TRACK_SAMPLING_HPP
