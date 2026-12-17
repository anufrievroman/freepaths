"""
Circular pillars with inclined walls. The wall angle is measured inside the pillar, between its base and its wall:
pi/2 is a vertical wall, smaller angles make the pillar narrower towards the top, larger ones make it wider.
The scattering laws on the wall and on the top (mirror, Lambert, Soffer angle) are tested together with all other
surfaces, see surface_cases.py. Here the pillar is tested as a part of the structure:
  - Cauchy: the mean chord of a membrane with a pillar, with diffuse walls, is 4V/S,
  - in equilibrium, the particles spend in the pillar a fraction of time equal to its fraction of the volume,
  - particles stay inside the structure,
  - the ceiling next to a pillar scatters as a ceiling only,
  - the thermal maps account for the volume of the pillars.
"""

import random
from math import pi, radians, tan

import numpy as np
import pytest

import freepaths.scattering as SC
import freepaths.scatterers as H
from freepaths.config import cf
from freepaths.options import ParticleType
from freepaths.scattering_types import Scattering, ScatteringTypes

from particle_loop import LoopParticle, configure, run
from surface_cases import EPS, Probe, make_cf, unit


W, L, T = 300e-9, 400e-9, 100e-9
X0, Y0, RADIUS, HEIGHT = 20e-9, 190e-9, 80e-9, 90e-9
ANGLES = [60, 75, 90, 110]      # [degrees]
IDS = [f"{angle} deg" for angle in ANGLES]


def make_pillar(angle):
    return H.CircularPillar(x=X0, y=Y0, diameter=2 * RADIUS, height=HEIGHT, wall_angle=radians(angle))


def radius_at(z, angle):
    """Radius of the pillar at the height z, from the definition of the angle"""
    return RADIUS - (z - T / 2) / tan(radians(angle))


def volumes_and_surface(angle):
    """Volume of the membrane, volume of the pillar (a truncated cone), and surface of both together"""
    top = radius_at(T / 2 + HEIGHT, angle)
    pillar = pi * HEIGHT / 3 * (RADIUS**2 + RADIUS * top + top**2)
    wall = pi * (RADIUS + top) * np.hypot(HEIGHT, RADIUS - top)
    surface = 2 * (W * L + W * T + L * T) - pi * RADIUS**2 + pi * top**2 + wall
    return W * L * T, pillar, surface


def is_inside_structure(x, y, z, angle, margin=0.0):
    """Is the point in the structure enlarged by the margin (or reduced, except at the ends, which are contacts)"""
    in_membrane = abs(x) <= W / 2 + margin and abs(z) <= T / 2 + margin and -abs(margin) <= y <= L + abs(margin)
    in_pillar = (T / 2 - abs(margin) <= z <= T / 2 + HEIGHT + margin
                 and np.hypot(x - X0, y - Y0) <= radius_at(z, angle) + margin / np.sin(radians(angle)))
    return in_membrane or in_pillar


def distance_to_surface(p, d, angle):
    """Distance from p along d to the surface of the membrane with the pillar"""
    # Crossings with every plane and with the cone, where the ray may leave the structure:
    planes = [(0, -W / 2), (0, W / 2), (1, 0.0), (1, L), (2, -T / 2), (2, T / 2), (2, T / 2 + HEIGHT)]
    crossings = [(value - p[i]) / d[i] for i, value in planes if d[i] != 0]
    slope = -1 / tan(radians(angle))
    r0 = radius_at(p[2], angle)
    a = d[0]**2 + d[1]**2 - (slope * d[2])**2
    b = (p[0] - X0) * d[0] + (p[1] - Y0) * d[1] - r0 * slope * d[2]
    c = (p[0] - X0)**2 + (p[1] - Y0)**2 - r0**2
    if b**2 - a * c >= 0 and a != 0:
        crossings += [(-b - np.sqrt(b**2 - a * c)) / a, (-b + np.sqrt(b**2 - a * c)) / a]
    for t in sorted(t for t in crossings if t > 0):
        if not is_inside_structure(*(p + (t + EPS / 10) * d), angle):
            return t
    raise AssertionError("the ray does not leave the structure")


@pytest.mark.parametrize("angle", ANGLES, ids=IDS)
def test_mean_chord_of_membrane_with_pillar(angle):
    """With diffuse walls and no internal scattering, the mean distance between wall hits is 4V/S"""
    SC.cf = make_cf(width=W, length=L, thickness=T, pillars=[make_pillar(angle)])
    random.seed(31)
    rng = np.random.default_rng(31)
    chords, lost, n_chords = [], 0, 60000
    p, d, is_chord = np.array([0.0, L / 4, 0.0]), unit(rng.normal(size=3)), False
    while len(chords) < n_chords:
        t = distance_to_surface(p, d, angle)
        if is_chord:
            chords.append(t)
        pt = Probe(p + (t - EPS) * d, d)
        SC.surface_scattering(pt, ScatteringTypes())
        p, d, is_chord = np.array([pt.x, pt.y, pt.z]), pt.direction(), True
        if not is_inside_structure(*(p + 2 * EPS * d), angle):
            # The new direction leaves the structure. Allowed only within a step of an edge; start over:
            lost += 1
            p, d, is_chord = np.array([0.0, L / 4, 0.0]), unit(rng.normal(size=3)), False
    assert lost < 1e-3 * n_chords, f"{lost} particles were sent out of the structure"
    membrane, pillar, surface = volumes_and_surface(angle)
    expected = 4 * (membrane + pillar) / surface
    assert np.mean(chords) == pytest.approx(expected, rel=0.015), \
        f"mean chord {np.mean(chords)*1e9:.2f} nm, Cauchy 4V/S = {expected*1e9:.2f} nm"


def run_in_closed_structure(monkeypatch, angle, particle_type, roughness, number_of_particles, steps, depletion=0.0,
                            timestep=1e-12):
    """Positions of particles in a closed structure, in the real loop with 1 nm steps by default"""
    configure(monkeypatch, width=W, length=L, thickness=T, pillars=[make_pillar(angle)], number_of_timesteps=steps,
              include_top_sidewall=True, include_bottom_sidewall=True, cold_side_position_top=False,
              hot_side_position_bottom=False, side_wall_roughness=roughness, top_roughness=roughness,
              bottom_roughness=roughness, pillar_roughness=roughness, pillar_top_roughness=roughness,
              depletion_width=depletion, timestep=timestep)
    random.seed(31)
    rng = np.random.default_rng(31)
    positions = []
    for _ in range(number_of_particles):
        start = np.array([rng.uniform(-0.4, 0.4) * W, rng.uniform(0.1, 0.9) * L, rng.uniform(-0.3, 0.3) * T])
        particle = LoopParticle(start, unit(rng.normal(size=3)), particle_type)
        run(particle, monkeypatch)
        positions.append(np.array(particle.positions))
    return positions


@pytest.mark.parametrize("angle", ANGLES, ids=IDS)
def test_time_spent_in_pillar_follows_its_volume(monkeypatch, angle):
    """In equilibrium the particles fill the structure uniformly"""
    positions = run_in_closed_structure(monkeypatch, angle, ParticleType.ELECTRON, 0.0, 200, 12000, timestep=2e-12)
    fractions = [np.mean(p[500:, 2] > T / 2) for p in positions]
    membrane, pillar, _ = volumes_and_surface(angle)
    expected = pillar / (membrane + pillar)
    error = np.std(fractions) / np.sqrt(len(fractions))
    assert error < 0.04 * expected
    assert np.mean(fractions) == pytest.approx(expected, abs=3 * error), \
        f"{np.mean(fractions):.4f} +- {error:.4f} of the time in the pillar, its fraction of the volume is {expected:.4f}"


@pytest.mark.parametrize("particle_type, roughness, depletion",
                         [(ParticleType.ELECTRON, 0.0, 0.0), (ParticleType.ELECTRON, 0.0, 5e-9),
                          (ParticleType.PHONON, 0.0, 0.0), (ParticleType.PHONON, 0.3e-9, 0.0)],
                         ids=["electrons", "electrons with depletion", "specular phonons", "phonons"])
@pytest.mark.parametrize("angle", ANGLES, ids=IDS)
def test_particles_stay_inside(monkeypatch, angle, particle_type, roughness, depletion):
    """Nothing leaves the structure by more than 0.1 nm (a grazing particle on a curved wall), except rarely at
    the edges, where it must come back. Electrons stay away from the surfaces by the depletion width."""
    positions = np.concatenate(run_in_closed_structure(monkeypatch, angle, particle_type, roughness, 60, 5000, depletion))
    outside = [not is_inside_structure(*p, angle, margin=0.1e-9 - depletion) for p in positions]
    assert np.mean(outside) < 1e-4, f"{sum(outside)} of {len(outside)} positions are outside"
    assert all(is_inside_structure(*p, angle, margin=3e-9) for p in positions)
    assert np.mean(positions[:, 2] > T / 2) > 0.01


@pytest.mark.parametrize("angle", ANGLES, ids=IDS)
def test_ceiling_next_to_pillar_is_only_a_ceiling(angle):
    """A particle that hits the ceiling just outside the base of a pillar must not feel the pillar wall"""
    SC.cf = make_cf(width=W, length=L, thickness=T, timestep=3e-12, pillars=[make_pillar(angle)])   # 3 nm per step
    for azimuth in np.linspace(0.1, 6.2, 25):
        outward = np.array([np.sin(azimuth), np.cos(azimuth), 0.0])
        d = unit(0.3 * outward + [0, 0, 1])
        hit = np.array([X0, Y0, T / 2]) + (RADIUS + 1e-9) * outward
        pt = Probe(hit - 1e-9 * d, d, ParticleType.PHONON)
        st = ScatteringTypes()
        SC.surface_scattering(pt, st)
        assert st.top_bottom is Scattering.SPECULAR and st.pillars is None
        assert pt.direction() == pytest.approx(d * [1, 1, -1], abs=1e-12)


@pytest.mark.parametrize("angle", ANGLES, ids=IDS)
def test_thermal_maps_include_the_volume_of_pillars(monkeypatch, angle):
    from freepaths.maps import ThermalMaps
    configure(monkeypatch, width=W, length=L, thickness=T, pillars=[make_pillar(angle)])
    monkeypatch.setattr(cf, "number_of_pixels_x", 15)
    monkeypatch.setattr(cf, "number_of_pixels_y", 20)
    maps = ThermalMaps()
    membrane, pillar, _ = volumes_and_surface(angle)
    assert np.sum(maps.vol_pixel_ratio) * maps.vol_pixel == pytest.approx(membrane + pillar, rel=0.003)
    assert maps.vol_pixel_ratio[0, 0] == 1
    assert maps.vol_pixel_ratio[int(Y0 / L * 20), int((X0 + W / 2) / W * 15)] == pytest.approx(1 + HEIGHT / T)


def test_full_cone_and_impossible_angles():
    cone = H.CircularPillar(diameter=200e-9, height=100e-9, wall_angle=pi / 4)
    assert cone.height_at(0.0, 0.0) == pytest.approx(100e-9)
    assert cone.height_at(50e-9, 0.0) == pytest.approx(50e-9)
    assert cone.height_at(101e-9, 0.0) == 0
    for angle in (0.0, pi, 90, radians(30)):     # flat, degrees instead of radians, tip below the given height
        with pytest.raises(ValueError):
            H.CircularPillar(diameter=200e-9, height=100e-9, wall_angle=angle)
