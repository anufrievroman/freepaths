"""
Equilibrium between phonons and rough walls. Phonons in equilibrium arrive at a surface with the cosine law, so all phonons
that leave it, specular and diffuse together, must follow the cosine law too (otherwise a wall creates a net flux at uniform
temperature). With Soffer's angle-dependent specularity p(a) this requires diffuse directions drawn from (1 - p(a))*cos(a).
"""

import random
from math import pi

import numpy as np
import pytest
from scipy import stats

import freepaths.scattering as SC
from freepaths.config import cf as real_cf
from freepaths.options import ParticleType
from freepaths.scattering_primitives import diffuse_angles
from freepaths.scattering_types import ScatteringTypes
from surface_cases import EPS, Probe, angles_to_direction, build_cases, tangent_frame

ROUGHNESS = 0.7e-9      # 4*roughness^2*k^2 = 2 for the Probe phonon, so a part of the events is specular at every angle
N = 8000
CASES = [c for c in build_cases() if c[3] in ("surface", "interface", "reinit")]


def equilibrium_direction(n, rng):
    """Direction towards the surface from the cosine law, without the last 0.5% of grazing phonons"""
    t1, t2 = tangent_frame(n)
    mu, psi = np.sqrt(rng.uniform(0.005, 1.0)), 2 * pi * rng.random()
    s = np.sqrt(1 - mu**2)
    return -(mu * n + s * np.cos(psi) * t1 + s * np.sin(psi) * t2)


def outgoing_cosines(cf, sampler, kind):
    """|cos| to the normal of all phonons after the surface, for equilibrium incidence"""
    for name in ("hole", "side_wall", "top", "bottom", "pillar", "pillar_top", "interface"):
        cf.__dict__[f"{name}_roughness"] = ROUGHNESS
    SC.cf = cf
    random.seed(5)
    rng = np.random.default_rng(5)
    cosines = []
    for _ in range(N):
        P, n = sampler(rng)
        d = equilibrium_direction(n, rng)
        pt = Probe(P - EPS * d, d, ParticleType.PHONON)
        (SC.reinitialization if kind == "reinit" else SC.surface_scattering)(pt, ScatteringTypes())
        cosines.append(abs(pt.direction() @ n))
    return np.array(cosines)


def distance_from_cosine_law(cosines):
    """Kolmogorov-Smirnov distance of cos^2 from the uniform distribution"""
    return stats.kstest(cosines**2, "uniform").statistic


@pytest.mark.parametrize("name, cf, sampler, kind", CASES, ids=[c[0] for c in CASES])
def test_equilibrium_is_preserved(name, cf, sampler, kind, monkeypatch):
    """New law: the cosine law stays the cosine law on every surface. Hot sides emit the cosine law in any case."""
    monkeypatch.setattr(real_cf, "legacy_lambert_scattering", False)
    assert distance_from_cosine_law(outgoing_cosines(cf, sampler, kind)) < 0.024


def test_legacy_law_does_not_preserve_equilibrium(monkeypatch):
    """The test above must be able to see the difference"""
    _, cf, sampler, kind = next(c for c in CASES if c[0] == "ceiling")
    monkeypatch.setattr(real_cf, "legacy_lambert_scattering", True)
    assert distance_from_cosine_law(outgoing_cosines(cf, sampler, kind)) > 0.05


@pytest.mark.parametrize("normal_theta, normal_phi", [(0.0, 0.0), (pi / 2, 0.0), (2.3, 0.0), (0.0, -pi / 2), (0.8, 0.6)])
def test_distribution_of_diffuse_directions(normal_theta, normal_phi, monkeypatch):
    """diffuse_angles() alone against the exact law: density of u = cos^2(a) proportional to 1 - exp(-A*u)"""
    monkeypatch.setattr(real_cf, "legacy_lambert_scattering", False)
    random.seed(8)
    pt = Probe((0, 0, 0), (0, 1, 0), ParticleType.PHONON)
    n = angles_to_direction(normal_theta, normal_phi)
    A = 4 * ROUGHNESS**2 * pt.k**2
    u = [(angles_to_direction(*diffuse_angles(pt, ROUGHNESS, normal_theta, normal_phi)) @ n)**2 for _ in range(N)]
    cumulative = lambda x: (x - (1 - np.exp(-A * x)) / A) / (1 - (1 - np.exp(-A)) / A)
    assert stats.kstest(u, cumulative).pvalue > 1e-3


def test_very_rough_surface_is_lambert(monkeypatch):
    """p = 0 at all angles gives the cosine law back"""
    monkeypatch.setattr(real_cf, "legacy_lambert_scattering", False)
    random.seed(9)
    pt = Probe((0, 0, 0), (0, 1, 0), ParticleType.PHONON)
    u = np.array([(angles_to_direction(*diffuse_angles(pt, 1e-6, 0.0))[1])**2 for _ in range(N)])
    assert stats.kstest(u, "uniform").pvalue > 1e-3
