"""Regression tests for the minor issues found in review (items 7-15)."""
import ast
import gc
import os
import pickle
import subprocess
import sys
import warnings

import numpy as np
import matplotlib.pyplot as plt
import pytest
import scipy.sparse as sp
from scipy.spatial import Delaunay

import params
import tools
import disloc3d
import mesh2d
import bForStrain as bFS
from conftest import REPO, make_tiny_mesh


# --- 7: mesh2d relax_verts floors weights at eps**0.75 (Mesh2D), not 2**-(52**0.75)

def _relax_reference(vert, conn, edge, IMAT, JMAT, EMAT, iter, free):
    floor = np.finfo(float).eps ** .75
    for _ in range(np.maximum(2, np.minimum(8, iter))):
        hvrt = mesh2d.evalhfn(vert, edge, EMAT)
        hmid = 0.5 * (hvrt[edge[:, 0]] + hvrt[edge[:, 1]])
        evec = vert[edge[:, 1], :] - vert[edge[:, 0], :]
        elen = np.sqrt(np.sum(evec**2, 1))
        scal = np.clip(1 - elen / hmid, -1, 1)
        ipos = vert[edge[:, 0], :] - .67 * scal[:, None] * evec
        jpos = vert[edge[:, 1], :] + .67 * scal[:, None] * evec
        scal = np.maximum(np.abs(scal), floor)
        vnew = IMAT @ (scal[:, None] * ipos) + JMAT @ (scal[:, None] * jpos)
        vnew = vnew / np.maximum(EMAT @ scal, floor)[:, None]
        vnew[conn.reshape(-1), :] = vert[conn.reshape(-1), :]
        vnew[free, :] = vert[free, :]
        vert = vnew
    return vnew


def test_relax_verts_uses_mesh2d_weight_floor():
    # vertex 0 joined to fixed vertices 1, 2, 3; edge 0-1 is exactly at its target length,
    # so its weight is the floor value and the floor shows up in the relaxed position
    vert = np.array([[0, 0], [1, 0], [0, .5], [-1.5, 0]], float)
    edge = np.array([[0, 1], [0, 2], [0, 3]])
    conn = np.array([[1, 2], [3, 3]])
    IMAT, JMAT = mesh2d.make_MATS(vert, edge)
    EMAT = IMAT + JMAT
    free = np.zeros(4, dtype=bool)
    got = mesh2d.relax_verts(vert.copy(), conn, edge, IMAT, JMAT, EMAT, 4, free)
    want = _relax_reference(vert.copy(), conn, edge, IMAT, JMAT, EMAT, 4, free)
    np.testing.assert_allclose(got, want, rtol=0, atol=1e-13)


# --- 8: params / configuration

def test_params_defines_a_single_configuration():
    tree = ast.parse(open(os.path.join(REPO, "params.py")).read())
    names = [t.id for node in tree.body if isinstance(node, ast.Assign) for t in node.targets
             if isinstance(t, ast.Name)]
    for name in ("gps_file", "creeping_file", "origin", "lon_range", "lat_range", "nom_node_spacing"):
        assert names.count(name) == 1, f"{name} assigned {names.count(name)} times in params.py"


def test_llh2local_follows_runtime_origin():
    a = tools.llh2local(-119., 35.)
    params.origin = [-119., 35.]
    b = tools.llh2local(-119., 35.)
    np.testing.assert_allclose(b, [0., 0.], atol=1e-9)
    assert not np.allclose(a, b)


def test_local2llh_follows_runtime_origin():
    params.origin = [-119., 35.]
    np.testing.assert_allclose(tools.local2llh(0., 0.), [-119., 35.], atol=1e-9)


def test_tools_import_and_borders_work_outside_repo(tmp_path):
    code = ("import sys; sys.path.insert(0, %r)\n"
            "import matplotlib; matplotlib.use('Agg')\n"
            "import matplotlib.pyplot as plt, tools\n"
            "ax = plt.gca(); ax.set_xlim(-200, 200); ax.set_ylim(-200, 200)\n"
            "tools.plot_borders(ax)\n") % REPO
    r = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-500:]


# --- 9: creep Green's functions use params.nu

def test_creep_greens_functions_use_params_nu():
    mesh = make_tiny_mesh(patch_ends=[[-2, 5, 2, 5]], patch_ids=[1], rates=[1.])
    params.refine = 1.
    params.nu = 0.25
    g1 = tools.build_G_creep(mesh).GExx
    params.nu = 0.40
    g2 = tools.build_G_creep(mesh).GExx
    assert not np.allclose(g1, g2)


# --- 10: Okada singularities and depth

CREEP_PATCH = [1., 1e6, 1e6, 90., 90., 0., 0.]   # 1 km long, vertical, E-W trace through origin


def test_okada_finite_on_trace_extension_behind_patch():
    U, D, _ = disloc3d.dc3d_wrapper(CREEP_PATCH, [-1, 0, 0], np.array([[-3., 0., 0.]]))
    assert np.all(np.isfinite(U)) and np.all(np.isfinite(D))
    # continuous with a point just off the line
    U2, D2, _ = disloc3d.dc3d_wrapper(CREEP_PATCH, [-1, 0, 0], np.array([[-3., 1e-7, 0.]]))
    np.testing.assert_allclose(U, U2, atol=1e-6)
    np.testing.assert_allclose(D, D2, atol=1e-5)


def test_okada_rejects_observation_points_below_surface():
    with pytest.raises(ValueError):
        disloc3d.dc3d_wrapper(CREEP_PATCH, [-1, 0, 0], np.array([[5., 5., -1.]]))


# --- 11: creep taper samples each sub-patch at its midpoint

def test_creep_taper_uses_subpatch_midpoints():
    # one fault, two 1-km patches -> nhe = 1 sub-patch each; taper must be 0.5, not 0
    mesh = make_tiny_mesh(patch_ends=[[-1, 5, 0, 5], [0, 5, 1, 5]], patch_ids=[7, 7], rates=[1., 1.])
    params.refine = 1.
    G = tools.build_G_creep(mesh)
    xobs = np.column_stack((mesh.tri_centroids, np.zeros(len(mesh.tri_centroids))))
    U0, _, _ = disloc3d.dc3d_wrapper(tools.patchfault(mesh.pm[0], 1, 1)[0], [-1, 0, 0], xobs)
    # first basis function = uniform slip minus the taper = 0.5 * U0
    np.testing.assert_allclose(G.Geast[:, 0], 0.5 * U0[:, 0], rtol=1e-10, atol=1e-14)


# --- 12: borders in x/y use the same projection as the mesh

def test_xy_borders_use_mesh_projection():
    fig, (a1, a2) = plt.subplots(1, 2)
    for ax in (a1, a2):
        ax.set_xlim(-1e4, 1e4); ax.set_ylim(-1e4, 1e4)
    tools.plot_borders(a1, lonlat=True)
    tools.plot_borders(a2, lonlat=False)
    def vertices(ax):
        return np.vstack([s for c in ax.collections for s in c.get_segments() if len(s)])
    ll, xy = vertices(a1), vertices(a2)
    plt.close(fig)
    # compare distinct vertices (plotting may start a closed ring at a different vertex)
    want = np.unique(np.round(tools.llh2local(ll[:, 0], ll[:, 1]), 6), axis=0)
    got = np.unique(np.round(xy, 6), axis=0)
    assert got.shape == want.shape
    np.testing.assert_allclose(got, want, atol=1e-6)


# --- 13: per-triangle averaging keeps the original (MATLAB) scheme on purpose:
#         weights 1/sigma, combined sigma = sqrt(sum sigma^2)

def test_assign_centroids_keeps_original_weighting():
    mesh = make_tiny_mesh()
    c = mesh.nodes[mesh.tri[0]].mean(axis=0)
    mesh.xy_gps = np.array([c, c])
    mesh.vel = bFS.Velocity(np.array([0., 10.]), np.array([0., 10.]), np.array([1., 2.]), np.array([1., 2.]))
    mesh.assign_centroids()
    assert mesh.vel_centroids.Ve[0] == pytest.approx(10 / 3)       # (0*1 + 10*1/2) / (1 + 1/2)
    assert mesh.vel_centroids.Sige[0] == pytest.approx(np.sqrt(5))
    assert mesh.vel_centroids.Sign[0] == pytest.approx(np.sqrt(5))


# --- 14: a gap inside one fault's trace breaks the creep taper

def test_discretize_patches_splits_fault_at_gap():
    seg = np.array([[0, 0, 10, 0], [10, 0, 20, 0],      # fault 5, continuous
                    [40, 0, 50, 0]], float)             # fault 5 continues after a 20 km gap
    cf = np.array([[5, 0, 0, 0, 0, 1.], [5, 0, 0, 0, 0, 1.], [5, 0, 0, 0, 0, 2.]])
    params.patchL = 10.
    ends, rates, ids = tools.discretize_patches(seg, cf)
    assert ends.shape == (3, 4)
    assert ids[0] == ids[1] != ids[2]
    np.testing.assert_allclose(rates.ravel(), [1, 1, 2])


# --- 15a: a single creeping patch works in the inversion

def test_inversion_with_single_creep_patch():
    mesh = make_tiny_mesh(patch_ends=[[-2, 5, 2, 5]], patch_ids=[1], rates=[3.])
    params.betas = [35]; params.uncertainty = False; params.twostep = False; params.refine = 1.
    res = bFS.Inversion(mesh)
    assert np.all(np.isfinite(res.mhats[0]))


# --- 15b: load closes its file

def test_load_closes_file(tmp_path):
    f = tmp_path / "obj.pkl"
    pickle.dump({"a": 1}, open(f, "wb"))
    gc.collect()
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        bFS.load(str(f))
        gc.collect()
    assert not [x for x in w if issubclass(x.category, ResourceWarning)]


# --- 15c: Voronoi refinement keeps distinct vertices that share an x value

def test_voronoi_refinement_keeps_vertices_sharing_x():
    pts = np.array([[0, 0], [10, 0], [5, 6], [5, -6], [-5, 6], [-5, -6], [15, 6], [15, -6]], float)
    bounds = bFS.bounding_box(np.array([[-100., -100.], [100., 100.]]))
    nodes = tools.voronoi_refine_nodes(pts, bounds)
    from scipy.spatial import Voronoi
    want = np.unique(np.round(bounds.crop(Voronoi(pts).vertices), 9), axis=0)
    assert len(np.unique(np.round(nodes, 9), axis=0)) == len(want)


# --- 15d: creeping segments are clipped to the mesh box

def test_crop_segments_clips_to_box():
    bounds = bFS.bounding_box(np.array([[-10., -10.], [10., 10.]]))
    seg = np.array([[0, 0, 20, 0],          # half outside -> clipped at x = 10
                    [-20, 5, 20, 5],        # crosses the box, both ends outside -> kept, clipped
                    [20, 20, 30, 30]],      # fully outside -> dropped
                   float)
    clipped, keep = tools.crop_segments(seg, bounds)
    np.testing.assert_array_equal(keep, [True, True, False])
    np.testing.assert_allclose(clipped, [[0, 0, 10, 0], [-10, 5, 10, 5]])
