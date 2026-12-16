# Sampling fields along tracks

The `track()` diagnostic samples the nearest model columns at the track points
whose times fall in the current model step. The input must be a real-valued
field whose first dimension is `COL`. Give the expression an output name:

```yaml
field_names:
  - T_track := T_mid.track(file='/path/to/track.nc', nclosest=1)
```

## Track file

The track file must contain one-dimensional `time`, `lat`, and `lon` variables
on the same dimension.

- `time` must have CF units `<unit> since <reference>`, where `<unit>` is
  `seconds`, `minutes`, `hours`, or `days`. Times must be nondecreasing.
- `lat` must have units `degrees_north`, `degree_north`, `degrees_N`, or
  `degree_N`, and values in `[-90, 90]`.
- `lon` must have units `degrees_east`, `degree_east`, `degrees_E`, or
  `degree_E`. Either the 0-360 or the -180-180 convention is accepted.

A missing units attribute, `radians`, or any other unit is a hard error that
names the file, the variable, and the attribute.

The calendar must be Gregorian (`standard`, `gregorian`, or
`proleptic_gregorian`); February 29 is valid. `noleap`, `365_day`, `360_day`,
and other calendars are rejected.

## Window and selection

- `nclosest` is the number of nearest columns stored per track point. It
  defaults to `1`.
- Distance is great-circle distance in meters on a sphere of radius
  6371000 m, computed from the wrapped longitude difference.
- Ties are resolved by exact distance, then by the smaller global column ID.
- `max_distance` is an optional positive distance in meters. A neighbor at
  exactly `max_distance` qualifies; farther neighbors do not.
- A track point is active in the window `(step_start, step_end]`. A point equal
  to the step end is sampled in that step, once. A point equal to the step
  start is not sampled in that step.
- The step end is the time the diagnostic is computed for. It does not depend
  on the input field's timestamp. The step start comes from the output
  stream's `init_timestep`.
- Track points that are never active in a run are never sampled.

Each point's neighbors are selected once and cached. Fields that share a track
file, `nclosest`, `max_distance`, and grid share one parsed track and one
selection.

## Output

The output replaces the input `COL` dimension with a fixed track dimension.
Its length is `number_of_track_points * nclosest`. The slot index is
`point_index * nclosest + k`, where `k = 0` is the closest column.

The dimension name is `dim_track_<dim>_<nclosest>_<hash>`, where `<dim>` is the
sanitized track coordinate name (e.g. `obs` or `time`), `<nclosest>` is the
decimal `nclosest`, and `<hash>` is a hash of the full track file path. Two
tracks of the same file with different `nclosest` therefore get different
dimension names. `max_distance` is not part of the name.

Output field names:

- The value output is named `<field>_track_sampling` when no output name is
  given. With dexpr, the output is named by the expression (`T_track := ...`),
  which is the usual case.
- A companion output is named `<field>_track_<kind>` when no output name is
  given.

Two tracks of the same field must be given different output names, so that
they do not publish under one name.

## Companion outputs

Set `output` to write metadata for the same selection instead of the sampled
values. Each companion is a separate output, so give it a name:

```yaml
field_names:
  - T_track := T_mid.track(file='/path/to/track.nc', nclosest=1)
  - dist_track := T_mid.track(file='/path/to/track.nc', nclosest=1,
                              output='distance')
```

| `output`                 | Contents                                         | Units                           |
|--------------------------|--------------------------------------------------|---------------------------------|
| `value` (default)        | sampled field values, per level                  | field units                     |
| `obs_lat`, `obs_lon`     | track latitude and longitude, as in the file     | `degrees_north`, `degrees_east` |
| `obs_time`               | track time, in seconds from the file's reference | `s since <reference>`           |
| `model_lat`, `model_lon` | latitude and longitude of the selected column    | `degrees_north`, `degrees_east` |
| `distance`               | great-circle distance to the selected column     | `m`                             |
| `gid`                    | global column ID of the selected column          | none                            |

Companions are 1D over the track dimension, with no level dimension. `gid` is
a real-valued integer, which is what output streams accept.

Fill values:

- `value`: inactive points, unselected slots, and slots whose input is masked.
- `obs_*`, `model_*`, `distance`, `gid`: inactive points and unselected slots.
  A companion slot is valid wherever a neighbor was selected, and does not
  read the input field's mask.

The `obs_*` outputs are the track's own values. Every rank writes them, with
no reduction. `model_*`, `distance`, and `gid` are written by the rank that
owns the selected column and summed across ranks, so each slot has one
contributing value.

## Output stream requirements

Configure the output stream as `INSTANT` and every model step, so that no
active track point is skipped.

ERS/ERP tests coarsen `INSTANT` streams to `HIST_N`/`HIST_OPTION`. EAMxx does
not apply that coarsening to a stream whose YAML contains `.track(`, so a track
stream keeps writing every step. Other streams are unchanged.

## CIME input data

If the track file is under `DIN_LOC_ROOT`, the file is added to CIME's
input-data download list. This applies to a `file=` keyword at any position in
a `.track(...)` call, in `field_names` or in `aliases`, and to every `.track(`
call in an entry.

```yaml
field_names:
  - T_nearby := T_mid.track(file='/path/to/track.nc',
                            nclosest=3, max_distance=50000)
```
