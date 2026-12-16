# Sampling fields along tracks

The `track()` diagnostic samples the nearest model columns at the track points
whose times fall in the current model step. The input must be a real-valued
field whose first dimension is `COL`. Give the expression an output name:

```yaml
field_names:
  - T_track := T_mid.track(file='/path/to/track.nc', nclosest=1)
```

Track files must contain one-dimensional `time`, `lat`, and `lon` variables
along the same dimension. The time variable must have CF-compliant units such
as `seconds since 2024-01-01 00:00:00`; latitude is in degrees north and
longitude is in degrees east. The `time` values must be nondecreasing and
latitudes must be in `[-90, 90]`. Longitudes are normalized before distance
calculation. Gregorian CF calendars (`standard`, `gregorian`, and
`proleptic_gregorian`) are supported; February 29 is valid. `noleap`,
`365_day`, `360_day`, and other calendars are rejected.

`nclosest` is the number of nearest columns stored for every track point and
defaults to `1`. Ties are resolved by global column ID. Optionally, set
`max_distance` to a positive distance in meters; points with no column within
that distance remain fill-valued. Track points are active in `(step_start,
step_end]`, so a point on a step boundary is sampled exactly once. Inactive
points and unselected columns are written as fill values. Configure the output
stream as instant and every model step to avoid skipping active track points.

The output replaces the input `COL` dimension with a fixed track dimension
whose name includes the track coordinate dimension and a file-specific suffix.
Its length is `number_of_track_points * nclosest`. Columns are selected and
output values are assembled collectively, so the layout is independent of the
MPI decomposition. Fields sampling the same track file, options, and grid
share the parsed track data and cached column selection. If the track file is
under `DIN_LOC_ROOT`, EAMxx adds it to CIME's input-data download list.

```yaml
field_names:
  - T_nearby := T_mid.track(file='/path/to/track.nc',
                            nclosest=3, max_distance=50000)
```
