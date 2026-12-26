# Changelog

## [0.2.0]

### Fixed
- `fractional_to_cartesian` was wrong for every cell, cubic included.
- `spacing`, `normal` and `angle_with` ignored the cell angles.
- `is_parallel_to` called (010) and (001) parallel.
- `surface_area` assumed right angles.
- Large indices no longer overflow.

### Changed (breaking)
- `volume`, `surface_area`, `fractional_to_cartesian`, `spacing` and `zone_axis` return `Option`.
- `normal` and `angle_with` take the unit cell and return `Option`.
- `sum` returns `i64`, `magnitude_squared` returns `u64`.
