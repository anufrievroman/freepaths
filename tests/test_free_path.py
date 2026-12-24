"""
Free-path bookkeeping of the real particle loop (run_particle), which the MFP-sampling kappa
is built on. Ground truth is counted independently of the Flight: every particle.move() is
recorded, so the distance actually travelled is (number of moves) x (step length).
  - Specular events (walls, interfaces) must NOT end a free path: a particle that only meets
    specular surfaces has ONE free path, equal to the whole distance travelled.
  - Diffuse events must end it: the number of saved free paths is (diffuse events + 1), and
    the free paths add up to the whole distance.
  - The internal-scattering clock must advance with every step the particle moves.
"""

import random

import numpy as np
import pytest

import freepaths.scatterers as H
import freepaths.scattering as SC
from freepaths.options import ParticleType, SimulationMode
from freepaths.scattering_types import Scattering, ScatteringTypes

from particle_loop import SPEED, TIMESTEP, LoopParticle, configure, run
from surface_cases import Probe, unit


STEP = SPEED * TIMESTEP


def launch_directions(n, rng):
    """Directions with a positive y component, so the particle heads for the cold side"""
    directions = []
    while len(directions) < n:
        d = unit(rng.normal(size=3))
        if d[1] > 0.3:
            directions.append(d)
    return directions


def assert_one_free_path(flight, particle, label):
    moves = len(particle.positions)
    assert particle.y > 0, f"{label}: the particle should have reached the cold side"
    assert flight._mfp_count == 1, f"{label}: {flight._mfp_count} free paths, expected 1 (no diffuse event happened)"
    assert flight._mfp_sum == pytest.approx(moves * STEP, rel=1e-9), \
        f"{label}: free path {flight._mfp_sum*1e9:.1f} nm, distance travelled {moves*STEP*1e9:.1f} nm"
    assert flight.time_since_previous_scattering == pytest.approx(moves * TIMESTEP, rel=1e-9), \
        f"{label}: scattering clock {flight.time_since_previous_scattering:.3e} s, time travelled {moves*TIMESTEP:.3e} s"


def test_specular_walls_do_not_end_the_free_path(monkeypatch):
    configure(monkeypatch)
    random.seed(31)
    rng = np.random.default_rng(31)
    for d in launch_directions(30, rng):
        particle = LoopParticle((0.0, 1e-9, 0.0), d, ParticleType.PHONON)
        flight = run(particle, monkeypatch)
        assert_one_free_path(flight, particle, "specular walls")


def test_specular_interface_transmission_does_not_end_the_free_path(monkeypatch):
    """Interfaces every 14 nm (the Layers geometry), always transmitted specularly without refraction"""
    interfaces = []
    for x in np.arange(-86e-9, 86e-9, 14e-9):
        plane = H.VerticalPlane(position_x=float(x), outer_material="Si", inner_material="SiGe")
        plane.transmission_probability = lambda cf, pt: 1.0
        interfaces.append(plane)
    configure(monkeypatch, interfaces=interfaces)
    random.seed(31)
    rng = np.random.default_rng(31)
    for d in launch_directions(30, rng):
        particle = LoopParticle((1e-9, 1e-9, 0.0), d, ParticleType.PHONON)
        flight = run(particle, monkeypatch)
        assert_one_free_path(flight, particle, "specular interface transmission")


def test_specular_horizontal_interface_transmission_does_not_end_the_free_path(monkeypatch):
    """Horizontal interfaces every 14 nm through the thickness, always transmitted specularly"""
    interfaces = []
    for z in np.arange(-42e-9, 43e-9, 14e-9):
        plane = H.HorizontalPlane(position_z=float(z), outer_material="Si", inner_material="SiGe")
        plane.transmission_probability = lambda cf, pt: 1.0
        interfaces.append(plane)
    configure(monkeypatch, interfaces=interfaces)
    random.seed(31)
    rng = np.random.default_rng(31)
    for d in launch_directions(30, rng):
        particle = LoopParticle((1e-9, 1e-9, 1e-9), d, ParticleType.PHONON)
        flight = run(particle, monkeypatch)
        assert_one_free_path(flight, particle, "specular horizontal interface transmission")


def test_diffuse_events_end_the_free_path(monkeypatch):
    configure(monkeypatch, length=400e-9)
    random.seed(31)
    rng = np.random.default_rng(31)
    total_diffuse = 0
    for d in launch_directions(30, rng):
        particle = LoopParticle((0.0, 1e-9, 0.0), d, ParticleType.ELECTRON)
        flight, diffuse = run(particle, monkeypatch, count_diffuse=True)
        total_diffuse += diffuse
        moves = len(particle.positions)
        assert particle.y > 400e-9 or particle.y < 0, "the particle should have left through the cold or hot side"
        assert flight._mfp_count == diffuse + 1, f"{flight._mfp_count} free paths for {diffuse} diffuse events"
        assert flight._mfp_sum == pytest.approx(moves * STEP, rel=1e-9), \
            f"free paths add up to {flight._mfp_sum*1e9:.1f} nm, distance travelled {moves*STEP*1e9:.1f} nm"
    assert total_diffuse > 100, "the walls should have scattered the electrons many times"


# ---------------------------------------------------------------- internal scattering and hot-side re-emission

class ScatteringParticle(LoopParticle):
    """A particle with a constant relaxation time, drawn the way Phonon and Electron draw it"""
    relaxation_time = 2 * TIMESTEP

    def assign_internal_scattering_time(self, material):
        self.time_of_internal_scattering = -np.log(random.random()) * self.relaxation_time


def test_internal_free_path_is_not_rounded_up_to_the_timestep(monkeypatch):
    """In a bulk the mean free path must be v*tau. The loop notices an internal event on the
    first step after its drawn time; counting whole steps gives v*dt/(1 - exp(-dt/tau)), which
    is +27% at dt = tau/2 (and +dt/2tau in general), and biased the MFP-sampling kappa high."""
    events = 20000
    configure(monkeypatch, width=1.0, length=1.0, thickness=1.0, include_internal_scattering=True,
              max_number_of_scattering_events=events, number_of_timesteps=10**7)
    random.seed(17)
    particle = ScatteringParticle((0.0, 0.5, 0.0), (0.0, 1.0, 0.0))
    particle.assign_internal_scattering_time(None)
    flight = run(particle, monkeypatch, mode=SimulationMode.PHONON_MFP_SAMPLING)
    assert flight._mfp_count == events
    expected = SPEED * ScatteringParticle.relaxation_time
    assert flight.mean_free_path == pytest.approx(expected, rel=0.03), \
        f"mean free path {flight.mean_free_path*1e9:.3f} nm, v*tau = {expected*1e9:.3f} nm"


class CountingParticle(LoopParticle):
    redraws = 0

    def assign_frequency(self, material):
        self.redraws += 1


@pytest.mark.parametrize("mode, redraws", [(SimulationMode.PHONON_TRACING, 1), (SimulationMode.PHONON_MFP_SAMPLING, 0)])
def test_hot_side_reemission_redraws_the_mode_in_tracing_only(monkeypatch, mode, redraws):
    """A phonon back at the hot side is absorbed and a new one emitted, so its mode must be
    redrawn from the emission distribution (kappa of non-gray media is wrong otherwise, see
    test_end_to_end.py). In the MFP-sampling mode every phonon keeps its mode by construction."""
    configure(monkeypatch, rethermalization_on_hot_sides=True)
    random.seed(23)
    particle = CountingParticle((0.0, 5e-9, 0.0), (0.0, -1.0, 0.0), ParticleType.PHONON)
    run(particle, monkeypatch, mode=mode)
    assert particle.y > 0, "the particle should have been re-emitted and reached the cold side"
    assert particle.redraws == redraws


def test_diffuse_event_is_not_replaced_by_specular_one(monkeypatch):
    """Two events on the same kind of surface in one step: the diffuse one must end the free path"""
    events = [Scattering.DIFFUSE, Scattering.SPECULAR, None]

    def scripted_pass(pt, scattering_types, check_interfaces=True):
        event = events.pop(0)
        if event:
            scattering_types.holes = event
            pt.theta += 0.1

    monkeypatch.setattr(SC, "_surface_scattering_pass", scripted_pass)
    st = ScatteringTypes()
    SC.surface_scattering(Probe((0, 0, 0), (0, 1, 0)), st)
    assert st.is_diffuse
