# PyGMT Maps for run.ipynb Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace every matplotlib map in `run.ipynb` with publication-quality PyGMT maps in the author's GMT style, and add a principal-direction map with uncertainty bowties.

**Architecture:** A new module `gmt_plots.py` holds a shared `STYLE` dict, pure-Python helpers (triangle polygons, unit conversion, principal axes, axial statistics, site thinning) and PyGMT drawing functions (`map_field`, `map_mask`, `map_velocities`, `map_residuals`, `map_principal`, `panels`, `save`). Per-triangle values are drawn as one multi-segment polygon file with `-Z` values. The notebook only calls these functions; `bForStrain.py` and `tools.py` never import PyGMT.

**Tech Stack:** Python 3.11, numpy, PyGMT ≥ 0.12 (GMT 6.x), pytest.

**Spec:** `docs/superpowers/specs/2026-12-17-pygmt-maps-design.md`

## Global Constraints

- `bForStrain.py` and `tools.py` must not import `gmt_plots` or `pygmt`; the pure helpers in `gmt_plots.py` must import without PyGMT installed.
- PyGMT ≥ 0.12 (needed for `Figure.shift_origin`); `environment.yml` moves from `python=3.9` to `python=3.11` and adds `pygmt` and `pytest`.
- Style values (from the spec, verbatim): projection `M11c`, `frame='af'`, `FONT_ANNOT_PRIMARY=FONT_LABEL='8p'`, `MAP_FRAME_PEN=MAP_TICK_PEN='0.3p,black'`; coast `shorelines='0.4p,black'`, `area_thresh=4000`, `resolution='h'`, `borders='2/0.2p,darkgray,solid'`; colorbar `position='JMR+o0.5c/0c+w{length}c+v+e'`; vectors `v0.1c+e+n0.3/0.2` gray25 (data) / red (model); topography `geo` CPT over ±5000 m, `shading=True`, transparency 70; scale bar `g{lon}/{lat}+w{km}k+f+lkm` on a white box at 30 % transparency.
- Output: `output_data/figures/<prefix>_<name>.pdf` at 300 dpi, default prefix `WUS`.
- Strain maps default to nanostrain/yr (×1000 of the native µstrain/yr); max shear on a log₁₀ scale.
- Colour convention: extension red, shortening/contraction blue — crosses and dilatation (`polar`, not reversed).
- Topography (`@earth_relief_01m`, needs internet on first use) only on velocity maps.
- Deviations from the spec, approved at plan review: default map region is the mesh's own lon/lat extent (`region_of(mesh)`) instead of `params.lon_range/lat_range`, because the mesh box is rectangular in local km, not in lon/lat; triangle maps draw shorelines **without** water fill (white water hid offshore triangles in a probe), velocity maps keep `water='white'`; map functions take `show=` (tests pass `False`) and `title=`.
- Every commit message ends with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

- Non-finite per-triangle values (NaN from empty cells, ±inf from |mean|/σ with σ = 0) — those triangles are left empty and the automatic colour range uses finite values only (tests in Tasks 1 and 3).
- Logarithm of zero or negative strain rates — values are floored before log₁₀, never `-inf` (test in Task 1).
- Results without realizations (`params.uncertainty = False`, rows are betas) — `map_principal` draws crosses without bowties and prints a note instead of computing a meaningless spread (test in Task 5).
- Mesh without creeping faults (Alpides configuration, `creeping_file = []`) — creep traces are skipped without error (test in Task 3).
- Boolean masks, and masks containing NaN — the categorical map accepts `bool` arrays and leaves NaN cells empty (tests in Tasks 1 and 3).

---

## File Structure

- Create `gmt_plots.py` — style, pure helpers, PyGMT map functions (one responsibility: maps of a `Mesh` and its results).
- Create `tests/test_gmt_plots.py` — pure tests always; PyGMT smoke tests skipped when PyGMT is missing. Uses `make_tiny_mesh` from the existing `tests/conftest.py`.
- Modify `environment.yml` — Python 3.11, `pygmt`, `pytest`.
- Modify `run.ipynb` — plotting cells call `gmt_plots`; duplicate cell removed; new principal-direction cell.
- Create `.gitignore` — ignore `output_data/`.

The test environment used while planning is the venv at
`/private/tmp/claude-501/-Users-nicolas-Documents-PhD-IU-software-kaj-codes-PyBforStrain/d32ecaed-45e8-4b36-8de2-8ec409c5b8b0/scratchpad/venv` (Python 3.11, PyGMT 0.17, GMT 6.7). Below, `PY` stands for `<that venv>/bin/python`; run commands from the repo root.

---

### Task 1: Module skeleton, style, triangle polygons, strain units

**Files:**
- Modify: `environment.yml`
- Create: `gmt_plots.py`
- Test: `tests/test_gmt_plots.py`

**Interfaces:**
- Consumes: `tools.local2llh(xs, ys) -> (n, 2) lon/lat`; `mesh.nodes (n, 2)`, `mesh.tri (m, 3)`, `mesh.tri_centroids (m, 2)` in local km.
- Produces: `gmt_plots.STYLE: dict`; `strain_label(unit='nano') -> str`; `to_strain_units(values, unit='nano', log=False, floor=1e-6) -> ndarray`; `node_lonlat(mesh) -> (n, 2)`; `centroid_lonlat(mesh) -> (m, 2)`; `region_of(mesh, pad=0.02) -> [w, e, s, n]`; `triangles_to_segments(mesh, values) -> str`.

- [ ] **Step 1: Update `environment.yml`**

Replace the file with:

```yaml
name: BforStrain
channels:
  - conda-forge
  - defaults
dependencies:
  - python=3.11
  - ipykernel
  - numpy
  - pandas
  - matplotlib
  - pyvista
  - scipy
  - pyproj
  - geopandas
  - pygmt>=0.12
  - pytest
  - pip
  - pip:
    - triangle
    - ismember
```

- [ ] **Step 2: Write the failing tests**

Create `tests/test_gmt_plots.py`:

```python
"""Tests for gmt_plots: pure helpers always, PyGMT smoke tests when PyGMT is installed."""
import importlib.util
import os
import types

import numpy as np
import pytest

import gmt_plots as gp
import params
import tools
from conftest import make_tiny_mesh

needs_pygmt = pytest.mark.skipif(importlib.util.find_spec("pygmt") is None,
                                 reason="PyGMT not installed")


def parse_segments(text):
    """[(z, (k, 2) lon/lat array), ...] from GMT multi-segment text."""
    out = []
    for block in text.strip().split(">")[1:]:
        lines = block.strip().splitlines()
        z = float(lines[0].split("-Z")[1])
        out.append((z, np.array([[float(t) for t in ln.split()] for ln in lines[1:]])))
    return out


def test_segments_one_closed_polygon_per_triangle():
    mesh = make_tiny_mesh()
    vals = np.arange(mesh.tri.shape[0], dtype=float)
    segs = parse_segments(gp.triangles_to_segments(mesh, vals))
    assert len(segs) == mesh.tri.shape[0]
    assert [z for z, _ in segs] == list(vals)
    ll = tools.local2llh(mesh.nodes[:, 0], mesh.nodes[:, 1])
    for (z, poly), tri in zip(segs, mesh.tri):
        assert poly.shape == (4, 2)
        np.testing.assert_allclose(poly[0], poly[-1])
        np.testing.assert_allclose(poly[:3], ll[tri], atol=1e-6)


def test_segments_skip_non_finite_values():
    mesh = make_tiny_mesh()
    vals = np.ones(mesh.tri.shape[0])
    vals[[0, 3]] = np.nan
    vals[5] = np.inf
    assert len(parse_segments(gp.triangles_to_segments(mesh, vals))) == mesh.tri.shape[0] - 3


def test_segments_accept_boolean_masks():
    mesh = make_tiny_mesh()
    mask = np.zeros(mesh.tri.shape[0], dtype=bool)
    mask[2] = True
    zs = [z for z, _ in parse_segments(gp.triangles_to_segments(mesh, mask))]
    assert zs.count(1.0) == 1 and zs.count(0.0) == len(zs) - 1


def test_segments_reject_wrong_length():
    mesh = make_tiny_mesh()
    with pytest.raises(ValueError):
        gp.triangles_to_segments(mesh, np.ones(3))


def test_strain_units_nano_and_micro():
    np.testing.assert_allclose(gp.to_strain_units([0.01, -0.002]), [10.0, -2.0])
    np.testing.assert_allclose(gp.to_strain_units([0.01], unit="micro"), [0.01])
    assert gp.strain_label() == "10@+-9@+/yr" and gp.strain_label("micro") == "10@+-6@+/yr"


def test_strain_units_log_floors_non_positive():
    out = gp.to_strain_units([0.1, 0.0, -1.0, np.nan], log=True, floor=1e-6)
    np.testing.assert_allclose(out[:3], [2.0, -6.0, -6.0])
    assert np.isnan(out[3])


def test_region_covers_mesh():
    mesh = make_tiny_mesh()
    w, e, s, n = gp.region_of(mesh)
    ll = tools.local2llh(mesh.nodes[:, 0], mesh.nodes[:, 1])
    assert w < ll[:, 0].min() and e > ll[:, 0].max() and s < ll[:, 1].min() and n > ll[:, 1].max()
```

- [ ] **Step 3: Run the tests to verify they fail**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: collection error `ModuleNotFoundError: No module named 'gmt_plots'`.

- [ ] **Step 4: Write `gmt_plots.py`**

```python
"""PyGMT maps for BforStrain meshes and inversion results.

Style follows the author's GMT figures: Mercator 11 cm, 8p fonts, vertical colorbars on
the right, a scale bar on a white box, PDFs at 300 dpi. bForStrain strain rates are in
micro-strain/yr; maps use nanostrain/yr by default. Colour convention: extension red,
shortening/contraction blue.
"""
import os
import tempfile

import numpy as np

import params
import tools

try:
    import pygmt
except ImportError:  # the pure helpers below still work without PyGMT
    pygmt = None

STYLE = {
    "projection": "M11c",
    "frame": "af",
    "config": {"FONT_ANNOT_PRIMARY": "8p", "FONT_LABEL": "8p", "FONT_TITLE": "10p",
               "MAP_FRAME_PEN": "0.3p,black", "MAP_TICK_PEN": "0.3p,black"},
    "coast": {"shorelines": "0.4p,black", "area_thresh": 4000, "resolution": "h",
              "borders": "2/0.2p,darkgray,solid"},
    "water": "white",                 # velocity maps only; would hide offshore triangles
    "edge_pen": "0.05p,gray30",       # mesh edges when edges=True
    "seam_pen": "0.1p+z",             # hairline in the fill colour, hides seams between triangles
    "creep_pen": "0.6p,black",
    "mask_off": "lightgray",
    "data_vec": {"style": "v0.1c+e+n0.3/0.2", "fill": "gray25", "pen": "gray25"},
    "model_vec": {"style": "v0.1c+e+n0.3/0.2", "fill": "red", "pen": "red"},
    "resid_vec": {"style": "v0.1c+e+n0.3/0.2", "fill": "black", "pen": "black"},
    "ref_vec": {"style": "v0.2c+e+n0.3/0.2", "fill": "black", "pen": "0.5p,black"},
    "ref_font": "7p,black",
    "topo_grid": "@earth_relief_01m",
    "topo_cpt": {"cmap": "geo", "series": [-5000, 5000, 100]},
    "topo_transparency": 70,
    "scalebar_box": "r2.8/1.2",       # white box (cm) behind the map scale
    "ext_pen": "1p,red",
    "short_pen": "1p,blue",
    "bowtie": {"fill": "gray60", "pen": "0.2p,gray30", "transparency": 40},
    "panel_gap": 3.0,                 # cm between panels (room for the colorbar)
    "panel_font": "10p,Helvetica-Bold",
    "folder": "output_data/figures",
    "prefix": "WUS",
    "dpi": 300,
}

STRAIN_FACTOR = {"micro": 1.0, "nano": 1000.0}
STRAIN_LABEL = {"micro": "10@+-6@+/yr", "nano": "10@+-9@+/yr"}


def strain_label(unit="nano"):
    """Colorbar unit label for strain rates."""
    return STRAIN_LABEL[unit]


def to_strain_units(values, unit="nano", log=False, floor=1e-6):
    """Convert bForStrain strain rates (micro-strain/yr) to `unit`; optionally log10 with a floor."""
    v = np.asarray(values, dtype=float) * STRAIN_FACTOR[unit]
    if log:
        v = np.log10(np.maximum(v, floor))
    return v


def node_lonlat(mesh):
    """Mesh nodes as (lon, lat)."""
    return tools.local2llh(mesh.nodes[:, 0], mesh.nodes[:, 1])


def centroid_lonlat(mesh):
    """Triangle centroids as (lon, lat)."""
    return tools.local2llh(mesh.tri_centroids[:, 0], mesh.tri_centroids[:, 1])


def region_of(mesh, pad=0.02):
    """Lon/lat extent of the mesh, padded by a fraction of its size."""
    ll = node_lonlat(mesh)
    (lo0, la0), (lo1, la1) = ll.min(axis=0), ll.max(axis=0)
    dx, dy = (lo1 - lo0) * pad, (la1 - la0) * pad
    return [lo0 - dx, lo1 + dx, la0 - dy, la1 + dy]


def triangles_to_segments(mesh, values):
    """GMT multi-segment text: one closed lon/lat polygon per triangle with a -Z value.
    Triangles with non-finite values are skipped."""
    values = np.asarray(values, dtype=float)
    if values.shape != (mesh.tri.shape[0],):
        raise ValueError(f"expected {mesh.tri.shape[0]} values (one per triangle), got shape {values.shape}")
    ll = node_lonlat(mesh)
    lines = []
    for tri, v in zip(mesh.tri, values):
        if not np.isfinite(v):
            continue
        lines.append(f"> -Z{v:.10g}")
        lines.extend(f"{lon:.6f} {lat:.6f}" for lon, lat in ll[np.append(tri, tri[0])])
    return "\n".join(lines) + "\n"
```

- [ ] **Step 5: Run the tests to verify they pass**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: `7 passed`.

- [ ] **Step 6: Check the pure helpers import without PyGMT**

Run: `$PY -c "import sys; sys.modules['pygmt'] = None; import gmt_plots as gp; print(gp.pygmt, gp.to_strain_units([1.0]))"`
Expected: `None [1000.]`

- [ ] **Step 7: Commit**

```bash
git add environment.yml gmt_plots.py tests/test_gmt_plots.py
git commit -m "Add gmt_plots module: style, triangle polygons, strain units

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 2: Principal axes, axial spread, site thinning

**Files:**
- Modify: `gmt_plots.py` (append after `triangles_to_segments`)
- Test: `tests/test_gmt_plots.py` (append)

**Interfaces:**
- Consumes: `centroid_lonlat(mesh)` from Task 1.
- Produces: `principal_axes(Exx, Exy, Eyy) -> (e1, e2, az_short)` (arrays broadcast like the inputs; `e1 >= e2`, extension positive; `az_short` in degrees clockwise from north in `[0, 180)`); `axis_spread(az, q=95) -> (mean_az, half_angle)` (statistics over the **last** axis); `thin_sites(mesh, spacing_deg=0.5) -> sorted int index array`.

- [ ] **Step 1: Write the failing tests** (append to `tests/test_gmt_plots.py`)

```python
def axial_diff(a, b):
    """Smallest difference between two axes (degrees), in [-90, 90)."""
    return (np.asarray(a) - np.asarray(b) + 90.0) % 180.0 - 90.0


def test_principal_axes_north_shortening():
    e1, e2, az = gp.principal_axes(0.0, 0.0, -1.0)
    assert e1 == pytest.approx(0.0) and e2 == pytest.approx(-1.0) and az == pytest.approx(0.0)


def test_principal_axes_east_shortening():
    e1, e2, az = gp.principal_axes(-1.0, 0.0, 0.0)
    assert e2 == pytest.approx(-1.0) and az == pytest.approx(90.0)


def test_principal_axes_pure_shear():
    # Exy only: extension along azimuth 45, shortening along azimuth 135
    e1, e2, az = gp.principal_axes(0.0, 1.0, 0.0)
    assert e1 == pytest.approx(1.0) and e2 == pytest.approx(-1.0) and az == pytest.approx(135.0)


def test_principal_axes_match_eigendecomposition():
    rng = np.random.default_rng(0)
    E = rng.normal(size=(50, 3))
    e1, e2, az = gp.principal_axes(E[:, 0], E[:, 1], E[:, 2])
    for (exx, exy, eyy), a, b, t in zip(E, e1, e2, az):
        w, v = np.linalg.eigh([[exx, exy], [exy, eyy]])
        assert b == pytest.approx(w[0]) and a == pytest.approx(w[1])
        east, north = v[:, 0]                       # axis of the smaller (shortening) rate
        assert abs(axial_diff(np.degrees(np.arctan2(east, north)), t)) < 1e-6
        assert 0.0 <= t < 180.0


def test_axis_spread_tight_cluster():
    rng = np.random.default_rng(1)
    mean, half = gp.axis_spread(40.0 + rng.normal(0.0, 2.0, 2000))
    assert mean == pytest.approx(40.0, abs=0.3) and 2.5 < half < 5.5


def test_axis_spread_wraps_at_0_and_180():
    mean, half = gp.axis_spread(np.array([178.0, 179.0, 1.0, 2.0, 0.5, 179.5]))
    assert abs(axial_diff(mean, 0.0)) < 0.5 and half < 3.0


def test_axis_spread_isotropic_is_wide_and_capped():
    rng = np.random.default_rng(2)
    _, half = gp.axis_spread(rng.uniform(0.0, 180.0, 5000))
    assert 80.0 < half <= 90.0


def test_axis_spread_per_site_along_last_axis():
    mean, half = gp.axis_spread(np.array([[10.0, 12.0, 8.0], [100.0, 101.0, 99.0]]))
    np.testing.assert_allclose(mean, [10.0, 100.0], atol=0.1)
    assert half.shape == (2,)


def test_thin_sites_one_per_occupied_cell_nearest_centre():
    mesh = make_tiny_mesh()
    spacing = 0.2
    idx = gp.thin_sites(mesh, spacing)
    c = tools.local2llh(mesh.tri_centroids[:, 0], mesh.tri_centroids[:, 1])
    cells = np.floor(c / spacing).astype(int)
    assert len(idx) == len(np.unique(cells, axis=0))
    assert len(np.unique(cells[idx], axis=0)) == len(idx)
    for i in idx:
        same = np.all(cells == cells[i], axis=1)
        centre = (cells[i] + 0.5) * spacing
        assert np.hypot(*(c[i] - centre)) == pytest.approx(np.hypot(*(c[same] - centre).T).min())


def test_thin_sites_coarse_spacing_gives_single_site():
    # the tiny mesh spans ~0.6 deg around (-120, 34); one 7-degree cell holds it all
    assert len(gp.thin_sites(make_tiny_mesh(), 7.0)) == 1
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: 10 new tests FAIL with `AttributeError: module 'gmt_plots' has no attribute 'principal_axes'` (and `axis_spread`, `thin_sites`); the 7 Task 1 tests pass.

- [ ] **Step 3: Implement** (append to `gmt_plots.py`)

```python
def principal_axes(Exx, Exy, Eyy):
    """Principal rates e1 >= e2 (extension positive) and the azimuth of the e2 (shortening)
    axis in degrees clockwise from north, in [0, 180). x is east, y is north."""
    Exx, Exy, Eyy = (np.asarray(a, dtype=float) for a in (Exx, Exy, Eyy))
    mean = (Exx + Eyy) / 2
    radius = np.sqrt(((Exx - Eyy) / 2) ** 2 + Exy ** 2)
    phi1 = 0.5 * np.degrees(np.arctan2(2 * Exy, Exx - Eyy))   # e1 axis, counter-clockwise from east
    az_short = (-phi1) % 180.0                                 # e2 axis = phi1 + 90, as an azimuth
    return mean + radius, mean - radius, az_short


def axis_spread(az, q=95):
    """Axial statistics of azimuths (degrees) along the last axis: the mean axis in [0, 180)
    from doubled angles, and half-angle = q-th percentile of |deviation| from it (max 90)."""
    az = np.asarray(az, dtype=float)
    mean = np.asarray((np.degrees(np.angle(np.exp(2j * np.radians(az)).mean(axis=-1))) / 2) % 180.0)
    dev = np.abs((az - mean[..., None] + 90.0) % 180.0 - 90.0)
    return mean, np.minimum(np.percentile(dev, q, axis=-1), 90.0)


def thin_sites(mesh, spacing_deg=0.5):
    """One triangle per occupied lon/lat cell of size spacing_deg: the one whose centroid is
    closest to the cell centre. Returns sorted triangle indices."""
    c = centroid_lonlat(mesh)
    cells = np.floor(c / spacing_deg).astype(int)
    dist = np.hypot(*(c - (cells + 0.5) * spacing_deg).T)
    order = np.lexsort((dist, cells[:, 1], cells[:, 0]))
    _, first = np.unique(cells[order], axis=0, return_index=True)
    return np.sort(order[first])
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: `17 passed`.

- [ ] **Step 5: Commit**

```bash
git add gmt_plots.py tests/test_gmt_plots.py
git commit -m "gmt_plots: principal axes, axial spread and site thinning

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 3: Drawing core — `map_field`, `map_mask`, `panels`, `save`

**Files:**
- Modify: `gmt_plots.py` (append)
- Test: `tests/test_gmt_plots.py` (append)

**Interfaces:**
- Consumes: `STYLE`, `region_of`, `triangles_to_segments` (Task 1).
- Produces:
  - `save(fig, name, prefix=None, folder=None, dpi=None) -> str` (path of the PDF).
  - `panels(fig, n, style=None)` — generator over `0..n-1`; shifts the origin before every panel after the first and labels each panel `a)`, `b)`, … after the caller draws it.
  - `map_field(mesh, values, fig=None, cmap='turbo', series=None, reverse=False, label='', unit='', title=None, edges=False, creep=True, region=None, name=None, show=True, style=None) -> pygmt.Figure`.
  - `map_mask(mesh, mask, fig=None, color='firebrick', labels=('not significant', 'significant'), title=None, creep=True, region=None, name=None, show=True, style=None) -> pygmt.Figure`.
  - Private helpers later tasks reuse: `_require_pygmt()`, `_style(style) -> dict`, `_width_cm(s)`, `_height_cm(region, s)`, `_frame(s, title)`, `_plot_text(fig, text, **kw)`, `_plot_creep(fig, mesh, s)`, `_nice(x) -> float`, `_scale_bar(fig, region, s)`, `_finish(fig, name, show)`.
  - Saving rule: without `fig` a map function makes its own figure, shows it if `show`, and saves it if `name`; with `fig` it only draws.

- [ ] **Step 1: Write the failing tests** (append)

```python
def pdf_ok(path):
    return os.path.isfile(path) and os.path.getsize(path) > 1000


@pytest.fixture
def figdir(tmp_path, monkeypatch):
    monkeypatch.setitem(gp.STYLE, "folder", str(tmp_path))
    return tmp_path


@needs_pygmt
def test_map_field_saves_pdf(figdir):
    mesh = make_tiny_mesh()
    gp.map_field(mesh, np.arange(mesh.tri.shape[0], dtype=float), label="test", unit="mm/yr",
                 title="Field", edges=True, name="field", show=False)
    assert pdf_ok(figdir / "WUS_field.pdf")


@needs_pygmt
def test_map_field_handles_non_finite_and_constant_values(figdir):
    mesh = make_tiny_mesh()
    vals = np.full(mesh.tri.shape[0], 5.0)
    vals[:4] = [np.nan, np.inf, -np.inf, np.nan]
    gp.map_field(mesh, vals, name="const", show=False)
    gp.map_field(mesh, np.full(mesh.tri.shape[0], np.nan), name="allnan", show=False)
    assert pdf_ok(figdir / "WUS_const.pdf") and pdf_ok(figdir / "WUS_allnan.pdf")


@needs_pygmt
def test_map_field_draws_creep_traces_when_present(figdir):
    mesh = make_tiny_mesh(patch_ends=[[-10, 5, 10, 5]], patch_ids=[1], rates=[1.0])
    mesh.SegEnds = mesh.PatchEnds
    gp.map_field(mesh, np.ones(mesh.tri.shape[0]), name="creep", show=False)
    assert pdf_ok(figdir / "WUS_creep.pdf")


@needs_pygmt
def test_map_mask_accepts_bool_and_nan(figdir):
    mesh = make_tiny_mesh()
    mask = np.arange(mesh.tri.shape[0]) % 2 == 0
    gp.map_mask(mesh, mask, name="mask_bool", show=False)
    m = mask.astype(float)
    m[:3] = np.nan
    gp.map_mask(mesh, m, name="mask_nan", show=False)
    assert pdf_ok(figdir / "WUS_mask_bool.pdf") and pdf_ok(figdir / "WUS_mask_nan.pdf")


@needs_pygmt
def test_panels_compose_and_save(figdir):
    import pygmt
    mesh = make_tiny_mesh()
    fig = pygmt.Figure()
    seen = []
    for i in gp.panels(fig, 2):
        seen.append(i)
        gp.map_field(mesh, np.full(mesh.tri.shape[0], float(i)), fig=fig, title=f"panel {i}")
    path = gp.save(fig, "two_panels")
    assert seen == [0, 1] and pdf_ok(path) and path.endswith("WUS_two_panels.pdf")


def test_nice_numbers():
    assert [gp._nice(x) for x in (0.37, 7.0, 180.0, 260.0, 4900.0)] == [0.25, 5.0, 100.0, 250.0, 2500.0]
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: the 6 new tests FAIL with `AttributeError: module 'gmt_plots' has no attribute 'map_field'` / `'_nice'` / `'map_mask'` / `'panels'`.

- [ ] **Step 3: Implement** (append to `gmt_plots.py`)

```python
# ----------------------------------------------------------------------------- drawing core

def _require_pygmt():
    if pygmt is None:
        raise ImportError("gmt_plots maps need PyGMT: conda install -c conda-forge pygmt")


def _style(style):
    s = dict(STYLE)
    s.update(style or {})
    return s


def _width_cm(s):
    return float(s["projection"][1:-1])


def _height_cm(region, s):
    """Height (cm) of a Mercator map of width _width_cm(s) over region."""
    y = lambda lat: np.log(np.tan(np.pi / 4 + np.radians(lat) / 2))
    return _width_cm(s) * (y(region[3]) - y(region[2])) / np.radians(region[1] - region[0])


def _frame(s, title):
    return [s["frame"], f"+t{title}"] if title else s["frame"]


def _plot_text(fig, text, **kwargs):
    """Plot GMT-format text data through a temporary file."""
    with tempfile.NamedTemporaryFile("w", suffix=".gmt", delete=False) as f:
        f.write(text)
    try:
        fig.plot(data=f.name, **kwargs)
    finally:
        os.remove(f.name)


def _plot_triangles(fig, mesh, values, edges, s):
    if np.isfinite(np.asarray(values, dtype=float)).any():
        _plot_text(fig, triangles_to_segments(mesh, values), cmap=True, close=True,
                   pen=s["edge_pen"] if edges else s["seam_pen"])


def _plot_creep(fig, mesh, s):
    seg = np.asarray(getattr(mesh, "SegEnds", []), dtype=float)
    if not getattr(mesh, "creeping", False) or seg.size == 0:
        return
    a = tools.local2llh(seg[:, 0], seg[:, 1])
    b = tools.local2llh(seg[:, 2], seg[:, 3])
    _plot_text(fig, "".join(f">\n{p[0]:.6f} {p[1]:.6f}\n{q[0]:.6f} {q[1]:.6f}\n" for p, q in zip(a, b)),
               pen=s["creep_pen"])


def _nice(x, steps=(1.0, 2.0, 2.5, 5.0)):
    """Largest 'nice' number (1, 2, 2.5 or 5 x 10^n) not above x."""
    exp = 10.0 ** np.floor(np.log10(x))
    return max(m * exp for m in steps if m * exp <= x)


def _scale_bar(fig, region, s):
    lon = region[0] + 0.16 * (region[1] - region[0])
    lat = region[2] + 0.07 * (region[3] - region[2])
    km = _nice(0.2 * (region[1] - region[0]) * 111.2 * np.cos(np.radians(lat)))
    fig.plot(x=[lon], y=[lat], style=s["scalebar_box"], fill="white", transparency=30)
    fig.basemap(map_scale=f"g{lon}/{lat}+w{km:g}k+f+lkm")


def save(fig, name, prefix=None, folder=None, dpi=None):
    """Write fig to <folder>/<prefix>_<name>.pdf and return the path."""
    folder = folder or STYLE["folder"]
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, f"{prefix or STYLE['prefix']}_{name}.pdf")
    fig.savefig(path, dpi=dpi or STYLE["dpi"])
    return path


def _finish(fig, name, show):
    if name:
        save(fig, name)
    if show:
        fig.show()


def panels(fig, n, style=None):
    """Iterate over n side-by-side panels of fig, labelling them a), b), ... after drawing."""
    _require_pygmt()
    s = _style(style)
    for i in range(n):
        if i:
            fig.shift_origin(xshift=f"{_width_cm(s) + s['panel_gap']}c")
        yield i
        with pygmt.config(**s["config"]):
            fig.text(position="TL", text=f"{'abcdefghij'[i]})", font=s["panel_font"],
                     offset="0.15c/-0.15c", justify="TL", fill="white")


def _auto_series(values):
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return [0.0, 1.0]
    lo, hi = np.percentile(v, [2, 98])
    return [lo - 0.5, hi + 0.5] if lo == hi else [float(lo), float(hi)]


def _draw_field(fig, mesh, values, region, s, edges, creep, title, colorbar):
    with pygmt.config(**s["config"]):
        fig.basemap(region=region, projection=s["projection"], frame=_frame(s, title))
        _plot_triangles(fig, mesh, values, edges, s)
        fig.coast(**s["coast"])
        if creep:
            _plot_creep(fig, mesh, s)
        _scale_bar(fig, region, s)
        fig.colorbar(**colorbar)


def map_field(mesh, values, fig=None, cmap="turbo", series=None, reverse=False, label="", unit="",
              title=None, edges=False, creep=True, region=None, name=None, show=True, style=None):
    """Fill each mesh triangle with its value (non-finite values left empty)."""
    _require_pygmt()
    s = _style(style)
    own = fig is None
    fig = pygmt.Figure() if own else fig
    region = region or region_of(mesh)
    pygmt.makecpt(cmap=cmap, series=series or _auto_series(values), reverse=reverse, background="o")
    frame = [f"xaf+l{label}" if label else "xaf"] + ([f"y+l{unit}"] if unit else [])
    length = 0.8 * _height_cm(region, s)
    _draw_field(fig, mesh, values, region, s, edges, creep, title,
                dict(frame=frame, position=f"JMR+o0.5c/0c+w{length:.2f}c+v+e"))
    if own:
        _finish(fig, name, show)
    return fig


def map_mask(mesh, mask, fig=None, color="firebrick", labels=("not significant", "significant"),
             title=None, creep=True, region=None, name=None, show=True, style=None):
    """Two-class map of a boolean (or 0/1) per-triangle mask; NaN cells are left empty."""
    _require_pygmt()
    s = _style(style)
    own = fig is None
    fig = pygmt.Figure() if own else fig
    region = region or region_of(mesh)
    pygmt.makecpt(cmap=f"{s['mask_off']},{color}", series=[0, 1, 1], color_model="+c" + ",".join(labels))
    _draw_field(fig, mesh, np.asarray(mask, dtype=float), region, s, False, creep, title,
                dict(position="JMR+o0.5c/0c+w3c+v", equalsize=0.3))
    if own:
        _finish(fig, name, show)
    return fig
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: `23 passed`. If GMT rejects the seam pen `0.1p+z`, set `STYLE["seam_pen"] = None` (no outline) and rerun — the visual check in Task 6 decides whether seams show.

- [ ] **Step 5: Commit**

```bash
git add gmt_plots.py tests/test_gmt_plots.py
git commit -m "gmt_plots: map_field, map_mask, panels and save

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 4: Velocity and residual maps

**Files:**
- Modify: `gmt_plots.py` (append)
- Test: `tests/test_gmt_plots.py` (append)

**Interfaces:**
- Consumes: from Task 3 `_require_pygmt`, `_style`, `_frame`, `_plot_creep`, `_nice`, `_scale_bar`, `_finish`; from Task 1 `centroid_lonlat`, `region_of`. Mesh attributes `vel_centroids.Ve/Vn/mag()`, `ind` (cells with data).
- Produces: `velocity_scale(mesh, length_cm=1.0) -> float` (cm per mm/yr); `map_velocities(mesh, Ve=None, Vn=None, fig=None, scale=None, ref=None, title=None, topography=True, creep=True, region=None, name=None, show=True, style=None)`; `map_residuals(mesh, Ve, Vn, fig=None, scale=None, ref=None, title=None, topography=True, creep=True, region=None, name=None, show=True, style=None)`. Both default `scale`/`ref` from the **observed** speeds, so fit and residual panels share one scale.

- [ ] **Step 1: Write the failing tests** (append)

```python
def test_velocity_scale_maps_p95_speed_to_length():
    mesh = make_tiny_mesh()
    v = mesh.vel_centroids.mag()[mesh.ind]
    assert gp.velocity_scale(mesh, 2.0) * np.nanpercentile(v, 95) == pytest.approx(2.0)


def test_vectors_direction_and_length():
    rows = gp._vectors(np.array([[0.0, 0.0], [1.0, 1.0]]), np.array([3.0, 0.0]), np.array([0.0, -2.0]), 0.5)
    np.testing.assert_allclose(rows, [[0, 0, 0, 1.5], [1, 1, -90, 1.0]])


@needs_pygmt
def test_map_velocities_data_and_model(figdir):
    mesh = make_tiny_mesh()
    model = mesh.vel_centroids.Ve * 0.9, mesh.vel_centroids.Vn * 0.9
    gp.map_velocities(mesh, topography=False, name="obs", show=False)
    gp.map_velocities(mesh, *model, topography=False, name="fit", show=False)
    assert pdf_ok(figdir / "WUS_obs.pdf") and pdf_ok(figdir / "WUS_fit.pdf")


@needs_pygmt
def test_map_residuals_in_panels(figdir):
    import pygmt
    mesh = make_tiny_mesh()
    Ve, Vn = mesh.vel_centroids.Ve * 0.9, mesh.vel_centroids.Vn * 0.9
    fig = pygmt.Figure()
    for i in gp.panels(fig, 2):
        if i == 0:
            gp.map_velocities(mesh, Ve, Vn, fig=fig, topography=False)
        else:
            gp.map_residuals(mesh, Ve, Vn, fig=fig, topography=False)
    assert pdf_ok(gp.save(fig, "fit_resid"))
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: the 4 new tests FAIL with `AttributeError: module 'gmt_plots' has no attribute 'velocity_scale'` / `'_vectors'` / `'map_velocities'`.

- [ ] **Step 3: Implement** (append)

```python
# ----------------------------------------------------------------------------- velocities

def _vectors(lonlat, Ve, Vn, scale):
    """Rows (lon, lat, direction counter-clockwise from east, length in cm) for GMT 'v' vectors."""
    return np.column_stack((lonlat[:, 0], lonlat[:, 1],
                            np.degrees(np.arctan2(Vn, Ve)), np.hypot(Ve, Vn) * scale))


def velocity_scale(mesh, length_cm=1.0):
    """cm per mm/yr such that the 95th-percentile observed speed is length_cm long."""
    return length_cm / np.nanpercentile(mesh.vel_centroids.mag()[mesh.ind], 95)


def _velocity_defaults(mesh, scale, ref):
    p95 = np.nanpercentile(mesh.vel_centroids.mag()[mesh.ind], 95)
    return scale or velocity_scale(mesh), ref or _nice(p95)


def _velocity_base(fig, region, s, title, topography):
    fig.basemap(region=region, projection=s["projection"], frame=_frame(s, title))
    if topography:
        pygmt.makecpt(**s["topo_cpt"])
        fig.grdimage(grid=s["topo_grid"], region=region, cmap=True, shading=True,
                     transparency=s["topo_transparency"])
    fig.coast(water=s["water"], **s["coast"])


def _reference_arrows(fig, region, scale, ref, s):
    lon = region[0] + 0.06 * (region[1] - region[0])
    lat = region[3] - 0.10 * (region[3] - region[2])
    fig.plot(data=[[lon, lat, 0.0, ref * scale], [lon, lat, 90.0, ref * scale]], **s["ref_vec"])
    fig.text(x=lon, y=lat, text=f"{ref:g} mm/yr", font=s["ref_font"], justify="TL", offset="0.1c/-0.15c")


def _velocity_map(mesh, layers, fig, scale, ref, title, topography, creep, region, name, show, style):
    """Shared body: layers is a list of (Ve, Vn, vector-style key) drawn in order."""
    _require_pygmt()
    s = _style(style)
    own = fig is None
    fig = pygmt.Figure() if own else fig
    region = region or region_of(mesh)
    scale, ref = _velocity_defaults(mesh, scale, ref)
    ll = centroid_lonlat(mesh)[mesh.ind]
    with pygmt.config(**s["config"]):
        _velocity_base(fig, region, s, title, topography)
        if creep:
            _plot_creep(fig, mesh, s)
        for Ve, Vn, key in layers:
            fig.plot(data=_vectors(ll, np.asarray(Ve)[mesh.ind], np.asarray(Vn)[mesh.ind], scale), **s[key])
        _scale_bar(fig, region, s)
        _reference_arrows(fig, region, scale, ref, s)
    if own:
        _finish(fig, name, show)
    return fig


def map_velocities(mesh, Ve=None, Vn=None, fig=None, scale=None, ref=None, title=None, topography=True,
                   creep=True, region=None, name=None, show=True, style=None):
    """Observed centroid velocities (gray) on shaded topography; model velocities (red) if Ve/Vn given."""
    layers = [(mesh.vel_centroids.Ve, mesh.vel_centroids.Vn, "data_vec")]
    if Ve is not None:
        layers.append((Ve, Vn, "model_vec"))
    return _velocity_map(mesh, layers, fig, scale, ref, title, topography, creep, region, name, show, style)


def map_residuals(mesh, Ve, Vn, fig=None, scale=None, ref=None, title=None, topography=True,
                  creep=True, region=None, name=None, show=True, style=None):
    """Residual velocities: observed centroid velocities minus the model (Ve, Vn)."""
    layers = [(mesh.vel_centroids.Ve - np.asarray(Ve), mesh.vel_centroids.Vn - np.asarray(Vn), "resid_vec")]
    return _velocity_map(mesh, layers, fig, scale, ref, title, topography, creep, region, name, show, style)
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: `27 passed`.

- [ ] **Step 5: Commit**

```bash
git add gmt_plots.py tests/test_gmt_plots.py
git commit -m "gmt_plots: velocity and residual maps

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 5: Principal-direction map with bowties

**Files:**
- Modify: `gmt_plots.py` (append)
- Test: `tests/test_gmt_plots.py` (append)

**Interfaces:**
- Consumes: `principal_axes`, `axis_spread`, `thin_sites` (Task 2); `map_field`, `_nice`, `_finish`, `_style`, `_require_pygmt` (Task 3); `to_strain_units`, `strain_label`, `centroid_lonlat`, `region_of` (Task 1); `params.uncertainty`. `results` after `post_process()`: `Exx`, `Exy`, `Eyy`, `dilatation` as `(rows, ntri)` arrays in µstrain/yr — rows are realizations when `params.uncertainty` is True, betas otherwise.
- Produces: `map_principal(mesh, results, spacing_deg=0.5, fig=None, unit='nano', cross_scale=None, ref=None, bowtie_size=0.8, q=95, title=None, creep=True, region=None, name=None, show=True, style=None) -> pygmt.Figure`.

- [ ] **Step 1: Write the failing tests** (append)

```python
def fake_results(mesh, rows, seed=0):
    """post_process()-shaped results: (rows, ntri) arrays in micro-strain/yr."""
    rng = np.random.default_rng(seed)
    n = mesh.tri.shape[0]
    E = rng.normal(0.0, 0.05, (3, 1, n)) + rng.normal(0.0, 0.005, (3, rows, n))
    return types.SimpleNamespace(Exx=E[0], Exy=E[1], Eyy=E[2], dilatation=E[0] + E[2])


@needs_pygmt
def test_map_principal_with_realizations(figdir, monkeypatch, capsys):
    monkeypatch.setattr(params, "uncertainty", True)
    mesh = make_tiny_mesh()
    gp.map_principal(mesh, fake_results(mesh, 20), spacing_deg=0.1, name="principal", show=False)
    assert pdf_ok(figdir / "WUS_principal.pdf")
    assert "without bowties" not in capsys.readouterr().out


@needs_pygmt
def test_map_principal_without_realizations_skips_bowties(figdir, monkeypatch, capsys):
    monkeypatch.setattr(params, "uncertainty", False)
    mesh = make_tiny_mesh()
    gp.map_principal(mesh, fake_results(mesh, 3), spacing_deg=0.1, name="principal_nb", show=False)
    assert pdf_ok(figdir / "WUS_principal_nb.pdf")
    assert "without bowties" in capsys.readouterr().out
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: the 2 new tests FAIL with `AttributeError: module 'gmt_plots' has no attribute 'map_principal'`.

- [ ] **Step 3: Implement** (append)

```python
# ----------------------------------------------------------------------------- principal directions

def _plot_bowties(fig, lonlat, az, half, size, s):
    """Two opposite geographic wedges per site, centred on the axis az with half-angle half."""
    rows = [[lon, lat, c - h, c + h]
            for (lon, lat), a, h in zip(lonlat, az, half) for c in (a, a + 180.0)]
    fig.plot(data=np.array(rows), style=f"W{size}c", **s["bowtie"])


def _plot_crosses(fig, lonlat, e1, e2, az, scale, s):
    """Principal-rate crosses: positive (extension) arms red, negative (shortening) arms blue."""
    for sign, pen in ((1.0, s["ext_pen"]), (-1.0, s["short_pen"])):
        data = np.column_stack((lonlat, np.where(sign * e1 > 0, e1, 0.0),
                                np.where(sign * e2 > 0, e2, 0.0), az))
        fig.velo(data=data, spec=f"x{scale:.6g}c", pen=pen)


def _reference_cross(fig, region, ref, scale, unit, s):
    lon = region[0] + 0.08 * (region[1] - region[0])
    lat = region[3] - 0.10 * (region[3] - region[2])
    fig.velo(data=[[lon, lat, ref, 0.0, 0.0]], spec=f"x{scale:.6g}c", pen=s["ext_pen"])
    fig.velo(data=[[lon, lat, 0.0, -ref, 0.0]], spec=f"x{scale:.6g}c", pen=s["short_pen"])
    fig.text(x=lon, y=lat, text=f"{ref:g} {unit}strain/yr", font=s["ref_font"], justify="ML", offset="0.7c/0c")


def map_principal(mesh, results, spacing_deg=0.5, fig=None, unit="nano", cross_scale=None, ref=None,
                  bowtie_size=0.8, q=95, title=None, creep=True, region=None, name=None, show=True,
                  style=None):
    """Principal strain-rate crosses (extension red, shortening blue) over the dilatation map,
    each on a gray bowtie showing the q % spread of the shortening axis across realizations
    (needs params.uncertainty = True; otherwise crosses only)."""
    _require_pygmt()
    s = _style(style)
    own = fig is None
    fig = pygmt.Figure() if own else fig
    region = region or region_of(mesh)

    dil = to_strain_units(np.mean(results.dilatation, axis=0), unit)
    lim = float(np.nanpercentile(np.abs(dil), 98)) or 1.0
    map_field(mesh, dil, fig=fig, cmap="polar", series=[-lim, lim], label="Dilatation rate",
              unit=strain_label(unit), title=title, creep=creep, region=region, style=style)

    sites = thin_sites(mesh, spacing_deg)
    ll = centroid_lonlat(mesh)[sites]
    mean_tensor = [to_strain_units(np.mean(getattr(results, k), axis=0)[sites], unit) for k in ("Exx", "Exy", "Eyy")]
    e1, e2, az = principal_axes(*mean_tensor)
    big = np.nanpercentile(np.abs(np.r_[e1, e2]), 95)
    cross_scale = cross_scale or 0.4 / big
    ref = ref or _nice(big)

    with pygmt.config(**s["config"]):
        if params.uncertainty:
            az_r = principal_axes(results.Exx[:, sites], results.Exy[:, sites], results.Eyy[:, sites])[2]
            _, half = axis_spread(az_r.T, q)
            _plot_bowties(fig, ll, az, half, bowtie_size, s)
        else:
            print("map_principal: params.uncertainty is False (no realizations); drawing crosses without bowties.")
        _plot_crosses(fig, ll, e1, e2, az, cross_scale, s)
        _reference_cross(fig, region, ref, cross_scale, unit, s)
    if own:
        _finish(fig, name, show)
    return fig
```

- [ ] **Step 4: Run the tests to verify they pass**

Run: `$PY -m pytest tests/test_gmt_plots.py -q -p no:cacheprovider`
Expected: `29 passed`.

- [ ] **Step 5: Commit**

```bash
git add gmt_plots.py tests/test_gmt_plots.py
git commit -m "gmt_plots: principal-direction map with uncertainty bowties

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 6: Notebook conversion and visual verification

**Files:**
- Modify: `run.ipynb`
- Create: `.gitignore`

**Interfaces:**
- Consumes: everything public from Tasks 1–5.
- Produces: a notebook whose map cells call `gmt_plots` and write PDFs to `output_data/figures/WUS_*.pdf`.

- [ ] **Step 1: Rewrite the notebook cells**

Run this script from the repo root (`$PY - <<'EOF' ... EOF`). It checks each target cell's first line before replacing it, clears outputs of every changed cell, deletes the duplicate fit cell (index 15) and appends the principal-direction cells.

```python
import json

nb = json.load(open("run.ipynb"))
cells = nb["cells"]

def code(src):
    return {"cell_type": "code", "execution_count": None, "metadata": {}, "outputs": [],
            "source": src.strip("\n").splitlines(keepends=True)}

def md(src):
    return {"cell_type": "markdown", "metadata": {}, "source": src.strip("\n").splitlines(keepends=True)}

new = {
    0: ("import bForStrain as bFS", """
import numpy as np
import pygmt
import bForStrain as bFS
import gmt_plots as gp

gp.STYLE["prefix"] = "WUS"   # PDFs go to output_data/figures/WUS_<name>.pdf
"""),
    5: ("ax=mesh.plot(", """
gp.map_field(mesh, mesh.score, cmap="hot", series=[0, 1], edges=True,
             label="Normalized element area to length ratio", name="mesh_quality")
"""),
    7: ("values=[mesh.num_data_tri,", """
fig = pygmt.Figure()
vals = [mesh.num_data_tri, mesh.vel_centroids.mag()]
titles = ["Number of observations in each cell", "Mean velocity in cell"]
units = ["", "mm/yr"]
for i in gp.panels(fig, 2):
    gp.map_field(mesh, vals[i], fig=fig, edges=True, title=titles[i], unit=units[i])
gp.save(fig, "data_per_cell")
fig.show()
"""),
    9: ("ax=mesh.plot_vels(", """
gp.map_velocities(mesh, title="Observed velocity (mm/yr)", name="observed_velocities")
"""),
    14: ("Ve_mean = results.Ve.mean(axis=0)", """
Ve_mean = results.Ve.mean(axis=0)
Vn_mean = results.Vn.mean(axis=0)

fig = pygmt.Figure()
for i in gp.panels(fig, 2):
    if i == 0:
        gp.map_velocities(mesh, Ve_mean, Vn_mean, fig=fig, title="Fit to velocities")
    else:
        gp.map_residuals(mesh, Ve_mean, Vn_mean, fig=fig, title="Residual velocities (data - model)")
gp.save(fig, "fit_and_residuals")
fig.show()
"""),
    16: ("mean_maxshear = results.max_shear.mean(axis=0)", """
mean_maxshear = results.max_shear.mean(axis=0)
std_maxshear = results.max_shear.std(axis=0)

fig = pygmt.Figure()
vals = [mean_maxshear, 2 * std_maxshear]
titles = ["Mean maximum shear strain rate", "Two standard deviations"]
for i in gp.panels(fig, 2):
    gp.map_field(mesh, gp.to_strain_units(vals[i], log=True), fig=fig, cmap="turbo", title=titles[i],
                 label="log@-10@-(maximum shear strain rate)", unit=gp.strain_label())
gp.save(fig, "max_shear")
fig.show()
"""),
    17: ("mean_dilatation = results.dilatation.mean(axis=0)", """
mean_dilatation = results.dilatation.mean(axis=0)
std_dilatation = results.dilatation.std(axis=0)

dil = gp.to_strain_units(mean_dilatation)
lim = np.nanpercentile(np.abs(dil), 98)
fig = pygmt.Figure()
for i in gp.panels(fig, 2):
    if i == 0:   # extension red, contraction blue
        gp.map_field(mesh, dil, fig=fig, cmap="polar", series=[-lim, lim], title="Mean dilatation rate",
                     label="Dilatation rate", unit=gp.strain_label())
    else:
        gp.map_field(mesh, gp.to_strain_units(2 * std_dilatation), fig=fig, cmap="turbo",
                     title="Two standard deviations", label="2@~s@~ dilatation rate", unit=gp.strain_label())
gp.save(fig, "dilatation")
fig.show()
"""),
    18: ("ind2sig = mean_maxshear > 2 * std_maxshear", """
masks = [mean_maxshear > 2 * std_maxshear, mean_maxshear > 1 * std_maxshear]
titles = ["Maximum shear strain rate exceeds 2@~s@~", "Maximum shear strain rate exceeds 1@~s@~"]
fig = pygmt.Figure()
for i in gp.panels(fig, 2):
    gp.map_mask(mesh, masks[i], fig=fig, title=titles[i])
gp.save(fig, "max_shear_significance")
fig.show()
"""),
    19: ("shear_rat = abs(mean_maxshear)/std_maxshear", """
shear_rat = abs(mean_maxshear) / std_maxshear
dil_rat = abs(mean_dilatation) / std_dilatation

fig = pygmt.Figure()
vals = [shear_rat, dil_rat]
titles = ["|mean| / @~s@~, maximum shear", "|mean| / @~s@~, dilatation"]
for i in gp.panels(fig, 2):
    gp.map_field(mesh, vals[i], fig=fig, cmap="viridis", series=[0, 5], title=titles[i], label="|mean| / @~s@~")
gp.save(fig, "signal_to_noise")
fig.show()
"""),
    20: ("ind2sig = abs(mean_dilatation) > 2 * std_dilatation", """
masks = [abs(mean_dilatation) > 2 * std_dilatation, abs(mean_dilatation) > 1 * std_dilatation]
titles = ["Dilatation rate exceeds 2@~s@~", "Dilatation rate exceeds 1@~s@~"]
fig = pygmt.Figure()
for i in gp.panels(fig, 2):
    gp.map_mask(mesh, masks[i], fig=fig, title=titles[i])
gp.save(fig, "dilatation_significance")
fig.show()
"""),
    21: ("Exx_mean = results.Exx.mean(axis=0)", """
Exx_mean = results.Exx.mean(axis=0)
Exy_mean = results.Exy.mean(axis=0)
Eyy_mean = results.Eyy.mean(axis=0)

Exx_std = results.Exx.std(axis=0)
Exy_std = results.Exy.std(axis=0)
Eyy_std = results.Eyy.std(axis=0)

ind2sig = (abs(Exx_mean) > 2 * Exx_std) | (abs(Exy_mean) > 2 * Exy_std) | (abs(Eyy_mean) > 2 * Eyy_std)
ind1sig = (abs(Exx_mean) > 1 * Exx_std) | (abs(Exy_mean) > 1 * Exy_std) | (abs(Eyy_mean) > 1 * Eyy_std)

masks = [ind2sig, ind1sig]
titles = ["One strain rate component exceeds 2@~s@~", "One strain rate component exceeds 1@~s@~"]
fig = pygmt.Figure()
for i in gp.panels(fig, 2):
    gp.map_mask(mesh, masks[i], fig=fig, title=titles[i])
gp.save(fig, "component_significance")
fig.show()
"""),
    22: ("results.compute_Eeig()", """
results.compute_Eeig()

mean_minvals = results.minvals.mean(axis = 0)
std_minvals  = results.minvals.std(axis = 0)

mean_maxvals = results.maxvals.mean(axis = 0)
std_maxvals  = results.maxvals.std(axis = 0)

masks = [(abs(mean_minvals) > k * std_minvals) | (abs(mean_maxvals) > k * std_maxvals) for k in (2.0, 1.5, 1.0)]
titles = [f"One principal strain rate exceeds {k}@~s@~" for k in ("2", "1.5", "1")]
fig = pygmt.Figure()
for i in gp.panels(fig, 3):
    gp.map_mask(mesh, masks[i], fig=fig, title=titles[i])
gp.save(fig, "principal_significance")
fig.show()
"""),
}

for i, (first, src) in new.items():
    head = "".join(cells[i]["source"]).lstrip().splitlines()[0]
    assert head.startswith(first), (i, head)
    cells[i] = code(src)

dup = "".join(cells[15]["source"]).lstrip()
assert dup.startswith("Ve_mean = results.Ve.mean(axis=0)"), dup[:40]
del cells[15]

cells.append(md("""
Principal strain-rate directions over the dilatation rate (extension red, shortening blue).
Gray bowties show the 95% spread of the shortening axis across realizations; they need
`params.uncertainty = True`. `spacing_deg` sets how densely crosses are drawn.
"""))
cells.append(code("""
gp.map_principal(mesh, results, spacing_deg=0.5, title="Principal strain rates", name="principal_directions")
"""))

json.dump(nb, open("run.ipynb", "w"), indent=1, ensure_ascii=False)
open("run.ipynb", "a").write("\n")
print("cells:", len(cells))
```

Expected output: `cells: 24`.

- [ ] **Step 2: Add `.gitignore`**

```gitignore
output_data/
```

- [ ] **Step 3: Execute the notebook on a small California domain**

The full West US run takes about an hour; verify on a copy with a small domain instead. Install the runner into the test venv once: `$PY -m pip install -q nbconvert ipykernel`.

```bash
S=/private/tmp/claude-501/-Users-nicolas-Documents-PhD-IU-software-kaj-codes-PyBforStrain/d32ecaed-45e8-4b36-8de2-8ec409c5b8b0/scratchpad
rm -rf $S/nbrun && mkdir -p $S/nbrun
cp *.py run.ipynb $S/nbrun/ && ln -s "$PWD/data" $S/nbrun/data
cat >> $S/nbrun/params.py <<'P'

# --- California verification overrides
lon_range = [-123, -115]
lat_range = [32, 38]
nom_node_spacing = 50.
decimate = 2
betas = [35, 45]
uncertainty = True
num = 20
P
cd $S/nbrun && $PY -m jupyter nbconvert --to notebook --execute run.ipynb --output run_executed.ipynb \
  --ExecutePreprocessor.timeout=1800 --ExecutePreprocessor.kernel_name=python3
ls -1 output_data/figures/
```

The first run downloads `@earth_relief_01m` tiles from the GMT data server; if a sandbox blocks the network, run this step with network access (the tiles are cached in `~/.gmt` afterwards).

Expected: the command exits 0 and lists 12 PDFs: `WUS_mesh_quality.pdf`, `WUS_data_per_cell.pdf`, `WUS_observed_velocities.pdf`, `WUS_fit_and_residuals.pdf`, `WUS_max_shear.pdf`, `WUS_dilatation.pdf`, `WUS_max_shear_significance.pdf`, `WUS_signal_to_noise.pdf`, `WUS_dilatation_significance.pdf`, `WUS_component_significance.pdf`, `WUS_principal_significance.pdf`, `WUS_principal_directions.pdf`. If the kernel cannot find the venv, register it first: `$PY -m ipykernel install --user --name bfs-test` and use `--ExecutePreprocessor.kernel_name=bfs-test`.

- [ ] **Step 4: Inspect every figure**

Convert each PDF to PNG and open it with the image viewer (Read tool):

```bash
cd $S/nbrun/output_data/figures && for f in *.pdf; do sips -s format png "$f" --out "${f%.pdf}.png" >/dev/null; done; ls *.png
```

Check each image against this list and fix `STYLE` values (or code) where it fails, re-running Step 3:
- triangles fill the domain including offshore cells; no white seams between triangles; coastline and borders on top;
- colorbars on the right, about 80 % of the map height, labelled, units `10⁻⁹/yr` on strain maps;
- dilatation: extension (positive) red, contraction (negative) blue;
- principal map: red arms = extension, blue = shortening, bowties gray and centred on the blue axis, reference cross labelled;
- velocity maps: topography visible, gray observed arrows, red model arrows, reference arrows labelled, residual arrows black;
- panels side by side with labels a), b), (c) not overlapping the neighbouring colorbar; scale bar readable on its white box;
- significance maps: two classes with a labelled categorical colorbar.

- [ ] **Step 5: Commit**

```bash
git add run.ipynb .gitignore
git commit -m "run.ipynb: PyGMT maps via gmt_plots, add principal-direction map

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
```

---

### Task 7: Final verification

**Files:** none new.

- [ ] **Step 1: Run the whole test suite**

Run: `$PY -m pytest tests -q -p no:cacheprovider`
Expected: `45 passed` (16 existing + 29 new), no warnings.

- [ ] **Step 2: Confirm the core modules do not depend on PyGMT**

Run: `grep -n "pygmt\|gmt_plots" bForStrain.py tools.py mesh2d.py disloc3d.py || echo "core is PyGMT-free"`
Expected: `core is PyGMT-free`.

- [ ] **Step 3: Check the working tree**

Run: `git status --short`
Expected: only the untracked `utils.py` (the author's reference file, not to be committed).
