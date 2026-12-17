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
