# PyGMT maps for run.ipynb — design

Date: 2026-12-17
Status: approved in conversation, awaiting spec review

## Goal

Replace every matplotlib map in `run.ipynb` with publication-quality PyGMT maps in
the author's existing GMT style (taken from the GRL figure code, `utils.py`). Maps are
shown inline and saved as PDF (300 dpi).

## Decisions

| Topic | Decision |
|---|---|
| Purpose | Publication figures: PDF at 300 dpi to `output_data/figures/`, also shown inline |
| Per-triangle values | Each mesh triangle filled with its own value (no gridding/interpolation) |
| Code location | New module `gmt_plots.py`; the notebook only calls it |
| Layout | Single-map functions **and** a panel helper; the notebook uses panels |
| Strain units | Default nanostrain/yr (10⁻⁹/yr, i.e. ×1000 of the native µstrain/yr) with log₁₀ for max shear; µstrain available via a flag |
| Topography | Shaded `@earth_relief_01m` background only on velocity maps |
| Matplotlib methods | `Mesh.plot` / `Mesh.plot_vels` stay unchanged |
| Color convention | Extension red, shortening/contraction blue — for principal-strain crosses and dilatation |
| Principal directions | Crosses thinned to a regular lon/lat spacing, drawn over the dilatation map, each on a gray bowtie showing the 95 % spread of the axis direction |

## Style (shared `STYLE` dict, overridable per call)

- Projection `M11c`, `frame='af'`, `FONT_ANNOT_PRIMARY=FONT_LABEL='8p'`,
  `MAP_FRAME_PEN=MAP_TICK_PEN='0.3p,black'`.
- Coast: `water='white'`, `shorelines='0.4p,black'`, `area_thresh=4000`,
  `resolution='h'`, `borders='2/0.2p,darkgray,solid'`.
- Colorbar: `position='JMR+o0.5c/0c+w{width}c+v+e'`.
- Map scale: `g{lon}/{lat}+w{km}k+f+lkm` on a white box at 30 % transparency.
- Velocity arrows: `v0.1c+e+n0.3/0.2`, gray25 (data), red (model); black E/N
  reference arrows with a "N mm/yr" label (7p).
- Topography: `geo` CPT over ±5000 m, `shading=True`, transparency 70.
- Region from `params.lon_range` / `params.lat_range`.

## Module `gmt_plots.py`

Does not get imported by `bForStrain.py` or `tools.py` (inversion runs without PyGMT).

- `triangles_to_segments(mesh, values) -> str`: GMT multi-segment text, one closed
  lon/lat polygon per triangle with a `> -Z<value>` header; NaN triangles skipped.
  Coordinates from `tools.local2llh`. Pure Python (testable without GMT).
- `to_strain_units(values, unit='nano', log=False, floor=1e-6)`: unit conversion and
  optional log₁₀ with a floor. Pure Python.
- `map_field(mesh, values, fig=None, cmap, series, log, cbar_label, edges, creep, save, name, ...)`:
  basemap, filled triangles via one `fig.plot(data=..., cmap=True, close=True)`,
  optional mesh edges, coast, creep traces, colorbar, scale bar.
- `map_mask(mesh, mask, ...)`: two-class map (not significant = light gray,
  significant = colored) built on `map_field` with a categorical CPT.
- `map_velocities(mesh, Ve, Vn, model=None, ...)`: topography, centroid data arrows,
  optional model arrows, reference arrows.
- `map_residuals(mesh, Ve, Vn, ...)`: data − model arrows.
- `principal_axes(Exx, Exy, Eyy) -> (e1, e2, az_short)`: principal rates (e1 ≥ e2,
  extension positive) and azimuth of the shortening (e2) axis in degrees clockwise
  from north, in [0, 180). Pure Python.
- `axis_spread(az_realizations, q=95) -> (mean_az, half_angle)`: axial statistics
  over realizations — mean axis from doubled angles (`arg(mean(exp(2iθ)))/2`), and
  half-angle = q-th percentile of the absolute axial deviation from that mean, capped
  at 90°. Pure Python.
- `thin_sites(mesh, spacing_deg=0.5) -> indices`: for each lon/lat cell of the given
  spacing that contains triangle centroids, the triangle whose centroid is closest to
  the cell centre. Pure Python.
- `map_principal(mesh, results, spacing_deg=0.5, fig=None, ...)`: dilatation map
  (`polar`, extension red) underneath; at each thinned site the mean-tensor cross
  (`fig.velo` with an `x` spec: extension arms red, shortening arms blue, length ∝
  rate) drawn on top of a gray semi-transparent bowtie — two opposite wedges centred on
  the shortening axis with half-angle from `axis_spread`, fixed radius. Reference cross
  labelled in nanostrain/yr. Bowties need realizations (`params.uncertainty = True`);
  without them only the crosses are drawn and a note is printed. Because the two axes
  are perpendicular in 2-D, one bowtie describes the direction uncertainty of both.
- `panels(fig, n, gap='3c')`: generator over panel indices `0..n-1`; before each panel
  after the first it calls `fig.shift_origin(xshift=<map width + gap>)`, and after the
  caller draws it adds the label a), b), … in the top-left corner. Usage:
  `fig = pygmt.Figure(); for i in panels(fig, 2): map_field(mesh, vals[i], fig=fig, ...)`,
  then `save(fig, name)`.
- `save(fig, name, prefix='WUS', folder='output_data/figures')`: creates the folder and
  writes `<prefix>_<name>.pdf` at 300 dpi.
- Saving rule: a map function called **without** `fig` creates its own figure, shows
  it, and saves it if `name` is given; called **with** `fig` it only draws (the caller
  saves the composed figure).

## Notebook figures

| # | Current figure | New figure | CPT / scale |
|---|---|---|---|
| 1 | Mesh quality score | `map_field`, edges on | `hot`, 0–1 |
| 2 | Observations per cell \| mean velocity | 2 panels | `turbo`; mm/yr |
| 3 | Observed velocities | `map_velocities` | — |
| 4 | Fit \| residuals (duplicate cell removed) | 2 panels | — |
| 5 | Max shear mean \| 2σ | 2 panels | `turbo`, log₁₀ nanostrain/yr |
| 6 | Dilatation mean \| 2σ | 2 panels | `polar` (contraction blue, extension red); 2σ `turbo` |
| 7 | Max shear > 2σ \| > 1σ | 2 panels, `map_mask` | two-class |
| 8 | \|mean\|/σ for shear \| dilatation (titles corrected) | 2 panels | `viridis`, 0–5 |
| 9 | Dilatation > 2σ \| > 1σ | 2 panels, `map_mask` | two-class |
| 10 | Any strain component > 2σ \| > 1σ | 2 panels, `map_mask` | two-class |
| 11 | Principal strain > 2σ \| > 1.5σ \| > 1σ | 3 panels, `map_mask` | two-class |
| 12 | *New:* principal directions | `map_principal`, single map | dilatation (`polar`) underneath; crosses + bowties |

## Dependency

Add `pygmt` to `environment.yml` (conda-forge, which also installs GMT).

## Testing

`tests/test_gmt_plots.py`, written test-first:

- `triangles_to_segments`: polygon count, closure, `-Z` values, lon/lat coordinates,
  NaN triangles skipped.
- `to_strain_units`: ×1000 conversion, log₁₀ with floor, µstrain passthrough.
- `principal_axes`: pure shear / uniaxial cases give the expected rates and azimuths;
  azimuth convention (clockwise from north) and extension-positive sign.
- `axis_spread`: tight realizations around a known axis → small half-angle and correct
  mean; realizations straddling 0°/180° handled (axial wrap); isotropic noise → wide
  half-angle capped at 90°.
- `thin_sites`: one site per occupied cell, nearest-to-centre choice.
- Smoke tests (skipped when PyGMT is missing): each map function and `panels` writes a
  non-empty PDF for a tiny synthetic mesh.
- Visual check: a scratch script runs the notebook's figure cells on the small
  California mesh and renders PNGs for inspection. The full West US notebook run
  (~1 h) is left to the user.

## Out of scope

Other new map types, gridded rendering,
changes to the matplotlib methods.
