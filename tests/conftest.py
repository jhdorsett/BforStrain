import os
import sys

import numpy as np
import matplotlib
import pytest

matplotlib.use("Agg")

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
os.chdir(REPO)

import params  # noqa: E402
import bForStrain as bFS  # noqa: E402
from scipy.spatial import Delaunay  # noqa: E402


@pytest.fixture(autouse=True)
def restore_params():
    # tests may tweak params; put them back afterwards
    saved = {k: v for k, v in vars(params).items() if not k.startswith("__")}
    yield
    for k, v in saved.items():
        setattr(params, k, v)


def make_tiny_mesh(patch_ends=None, patch_ids=None, rates=None, seed=0):
    """Small synthetic mesh (no smoothing) with optional creeping patches."""
    rng = np.random.default_rng(seed)
    x = np.linspace(-30, 30, 7)
    X, Y = np.meshgrid(x, x)
    mesh = bFS.Mesh.__new__(bFS.Mesh)
    mesh.nodes = np.column_stack((X.ravel(), Y.ravel()))
    mesh.tri = Delaunay(mesh.nodes).simplices
    mesh.xy_gps = rng.uniform(-28, 28, (60, 2))
    n = mesh.xy_gps.shape[0]
    mesh.vel = bFS.Velocity(rng.normal(size=n), rng.normal(size=n), np.ones(n), np.ones(n))
    mesh.creeping = patch_ends is not None
    if mesh.creeping:
        mesh.PatchEnds = np.asarray(patch_ends, dtype=float)
        mesh.Patch_id = np.asarray(patch_ids, dtype=float).reshape(-1, 1)
        mesh.PatchCreepRates = np.asarray(rates, dtype=float).reshape(-1, 1)
        mesh.getPM()
    mesh.assign_centroids()
    return mesh
