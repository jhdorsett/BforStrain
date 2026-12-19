"""Posterior sampling in Inversion: joint draws of whole body-force models."""
import numpy as np
import pytest

import bForStrain as bFS
import params
import tools
from conftest import make_tiny_mesh

BETA = 3.0


def theory(mesh):
    """Green's functions and the body-force covariance Cov_m = G# G#^T, G# = A^-1 Gw^T,
    A = Gw^T Gw + beta^2 L^T L, for the tiny mesh (no creep) at BETA."""
    Gp = tools.build_G_pointforce(mesh)
    G = np.concatenate([Gp.GVe[mesh.ind], Gp.GVn[mesh.ind]])
    sig = np.concatenate([mesh.vel_centroids.Sige[mesh.ind], mesh.vel_centroids.Sign[mesh.ind]])
    Gw = G / sig[:, None]
    Gs = np.linalg.solve(Gw.T @ Gw + BETA**2 * np.eye(G.shape[1]), Gw.T)
    return Gp, Gs @ Gs.T


def run(mesh, num=4000):
    params.betas = [BETA]
    params.uncertainty = True
    params.twostep = False
    params.num = num
    return bFS.Inversion(mesh)


def test_joint_sampling_keeps_cross_covariance_of_strain_components():
    mesh = make_tiny_mesh()
    Gp, C = theory(mesh)
    # cell where Exx and Eyy are most strongly correlated
    cxy = np.einsum("ij,jk,ik->i", Gp.GExx, C, Gp.GEyy)
    vx = np.einsum("ij,jk,ik->i", Gp.GExx, C, Gp.GExx)
    vy = np.einsum("ij,jk,ik->i", Gp.GEyy, C, Gp.GEyy)
    k = int(np.argmax(np.abs(cxy) / np.sqrt(vx * vy)))
    g = Gp.GExx[k] + Gp.GEyy[k]
    res = run(mesh)
    dil = res.Exx[0][k] + res.Eyy[0][k]
    assert np.var(dil) == pytest.approx(g @ C @ g, rel=0.1)


def test_joint_sampling_matches_field_variances():
    mesh = make_tiny_mesh()
    Gp, C = theory(mesh)
    res = run(mesh)
    v_theory = np.einsum("ij,jk,ik->i", Gp.GVe, C, Gp.GVe)
    np.testing.assert_allclose(np.var(res.Ve[0], axis=1), v_theory, rtol=0.15)


def test_joint_sampling_mean_is_the_best_fit():
    mesh = make_tiny_mesh()
    res = run(mesh)
    Gp, C = theory(mesh)
    se = np.sqrt(np.einsum("ij,jk,ik->i", Gp.GExx, C, Gp.GExx) / 4000)
    assert np.all(np.abs(res.Exx[0].mean(axis=1) - Gp.GExx @ res.mhats[0]) < 5 * se + 1e-12)


def test_realizations_are_one_body_force_model_each():
    # every realization's strain and velocity fields come from the same body-force draw:
    # strain-rate realizations lie in the span of the strain Green's functions applied to
    # the velocity realizations' body forces
    mesh = make_tiny_mesh()
    res = run(mesh, num=5)
    Gp, _ = theory(mesh)
    dM = np.linalg.lstsq(np.vstack([Gp.GVe, Gp.GVn]),
                         np.vstack([res.Ve[0], res.Vn[0]]) - np.concatenate([Gp.GVe, Gp.GVn]) @ res.mhats[0][:, None],
                         rcond=None)[0]
    np.testing.assert_allclose(Gp.GExx @ dM, res.Exx[0] - (Gp.GExx @ res.mhats[0])[:, None], atol=1e-8)


def test_no_per_field_covariance_lists():
    res = run(make_tiny_mesh(), num=3)
    assert not hasattr(res, "Cov_exx")
