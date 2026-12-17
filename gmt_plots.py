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
