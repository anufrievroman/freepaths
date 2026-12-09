"""This module provides phonon class which generates and moves a phonon"""

from math import pi, exp, log, sin, cos, sqrt, asin, atan2, expm1
from random import random, choice
from scipy.constants import h, hbar, k as k_B
import numpy as np

from freepaths.config import cf
from freepaths.options import ParticleType, SimulationMode
from freepaths.particle import Particle


class Phonon(Particle):
    """A phonon particle with various physical properties"""

    def __init__(self, material, mode, branch_number=None, phonon_number=None):
        """Initialize a phonon by assigning initial properties"""
        super().__init__()
        # Assign particle type
        self.type = ParticleType.PHONON
        self.mode = mode

        self.branch_number = branch_number
        self.phonon_number = phonon_number

        # Assign initial coordinates but ensure that it's not inside a hole:
        source = choice(cf.particles_sources)
        while True:
            self.x, self.y, self.z = source.generate_coordinates()
            is_in_hole = any(hole.is_inside(self.x, self.y, None, cf) for hole in cf.holes)
            if not is_in_hole:
                break

        # Assign initial angles:
        self.theta, self.phi = source.generate_angles()
        self.correct_angle()
        if cf.is_two_dimensional_material:
            self.phi = 0.0
            self.z = 0.0

        # Assign branch and frequency (in MFP sampling the branch is given by the caller):
        if mode is SimulationMode.PHONON_MFP_SAMPLING:
            self.assign_mfp_sampling_frequency(material)
        else:
            self.assign_frequency(material)

        # draw_from_table already sets the speed and wavevector of the drawn dispersion bin:
        if self.speed is None:
            self.assign_speed(material)
        if self.k is None:
            self.assign_wavevector(material)
        self.grain_size = self._draw_grain_size()
        self.assign_internal_scattering_time(material)

    @property
    def wavelength(self):
        """Wavelength 2*pi/k"""
        return 2 * pi / self.k

    @property
    def energy(self):
        """Calculate energy of the phonon"""
        return self.f * h

    def assign_mfp_sampling_frequency(self, material):
        """Frequency and wavevector at the midpoint of the phonon's interval of the dispersion (MFP sampling)"""
        f_upper = abs(material.dispersion[self.phonon_number + 1, self.branch_number + 1])
        f_lower = abs(material.dispersion[self.phonon_number, self.branch_number + 1])
        self.f = (f_upper + f_lower) / 2
        k_upper = material.dispersion[self.phonon_number + 1, 0]
        k_lower = material.dispersion[self.phonon_number, 0]
        self.k = (k_upper + k_lower) / 2

    def assign_frequency(self, material):
        """Draw branch and frequency from the emission distribution D*C*v"""
        self.draw_from_table(material, material.emission_branch_probabilities, material.emission_frequency_probabilities)

    def draw_from_table(self, material, branch_probabilities, frequency_probabilities):
        """Draw branch and dispersion bin by inverse sampling of cumulative probabilities"""
        self.branch_number = int(np.searchsorted(branch_probabilities, random()))
        freqs = material.frequencies_table[self.branch_number]
        index = min(np.searchsorted(frequency_probabilities[self.branch_number], random()), len(freqs) - 1)
        self.f = freqs[index]
        self.k = material.wavevector_table[self.branch_number][index]
        self.speed = material.group_velocity_table[self.branch_number][index]

    def _draw_grain_size(self):
        """Draw a grain diameter from lognormal(GRAIN_SIZE, GRAIN_SIZE_STD), or return None."""
        if cf.grain_size is None:
            return None
        if cf.grain_size_std > 0:
            s2 = np.log(1 + (cf.grain_size_std / cf.grain_size) ** 2)
            mu = np.log(cf.grain_size) - s2 / 2
            return np.random.lognormal(mu, np.sqrt(s2))
        return cf.grain_size

    def _grain_boundary_rate(self):
        """Grain boundary scattering rate (v/d) * (1 - p), with p the Soffer specularity at normal incidence"""
        if self.grain_size is None:
            return 0.0
        soffer = exp(-4 * cf.grain_roughness ** 2 * self.k ** 2)
        return (self.speed / self.grain_size) * (1 - soffer)

    def classify_internal_event(self, material):
        """
        Attribute an internal scattering event to a channel with probability proportional to its rate:
        "normal" (momentum-conserving, hydrodynamic mode only), "inelastic" (Umklapp, rethermalizes the mode),
        or "elastic" (impurities and grain boundaries, keeps the mode).
        """
        inelastic_rate, elastic_rate = material.phonon_scattering_rates(2 * pi * self.f)
        elastic_rate += self._grain_boundary_rate()
        normal_rate = material.phonon_normal_rate(2 * pi * self.f) if cf.phonon_hydrodynamic else 0.0
        total_rate = normal_rate + inelastic_rate + elastic_rate
        if total_rate == 0.0:
            return "inelastic"
        threshold = random() * total_rate
        if threshold < normal_rate:
            return "normal"
        if threshold < normal_rate + inelastic_rate:
            return "inelastic"
        return "elastic"

    def drift_scatter(self, material, drift_velocity):
        """Normal scattering event: redraw the mode, and the direction from the local drifting distribution"""
        self.draw_from_table(material, material.scattering_branch_probabilities, material.scattering_frequency_probabilities)
        if cf.hydrodynamic_normal_resistive:
            drift_velocity = (0.0, 0.0, 0.0)
        self._draw_drift_direction(material, drift_velocity)

    def _draw_drift_direction(self, material, drift_velocity):
        """
        Draw a direction from the displaced Bose-Einstein distribution P(d) ~ exp(a * d.u/|u|),
        a von Mises (2D) or von Mises-Fisher (3D) distribution with a = (1 + n0) * hbar * k * |u| / (k_B * T).
        Isotropic when there is no drift.
        """
        u_x, u_y, u_z = drift_velocity
        u_mag = sqrt(u_x**2 + u_y**2 + u_z**2)

        if u_mag == 0.0:
            self.theta = -pi + random() * 2 * pi
            self.phi = 0.0 if cf.is_two_dimensional_material else asin(2 * random() - 1)
            return

        omega = 2 * pi * self.f
        n0 = 1.0 / expm1(hbar * omega / (k_B * material.temp))
        a = (1.0 + n0) * hbar * self.k * u_mag / (k_B * material.temp)

        if cf.is_two_dimensional_material:
            # In-plane angle from u, von Mises P(delta) ~ exp(a cos delta):
            theta_u = atan2(u_x, u_y)
            delta = np.random.vonmises(0.0, a)
            self.theta = theta_u + delta
            self.phi = 0.0
            self.correct_angle()
            return

        # 3D: polar angle from u by inversion of P(cos psi) ~ exp(a cos psi), uniform azimuth:
        r = random()
        cos_psi = 1.0 + log(r + (1.0 - r) * exp(-2.0 * a)) / a
        cos_psi = max(-1.0, min(1.0, cos_psi))
        sin_psi = sqrt(max(0.0, 1.0 - cos_psi**2))
        azimuth = 2 * pi * random()

        # Build an orthonormal frame (e1, e2) perpendicular to u_hat:
        u_hat = np.array([u_x, u_y, u_z]) / u_mag
        helper = np.array([1.0, 0.0, 0.0]) if abs(u_hat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = helper - helper.dot(u_hat) * u_hat
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u_hat, e1)
        d = cos_psi * u_hat + sin_psi * (cos(azimuth) * e1 + sin(azimuth) * e2)

        # Convert direction d to (theta, phi) matching the move convention
        # d = (sin(theta) |cos(phi)|, cos(theta) |cos(phi)|, sin(phi)):
        self.phi = asin(max(-1.0, min(1.0, d[2])))
        horizontal = sqrt(max(0.0, 1.0 - d[2]**2))
        self.theta = atan2(d[0], d[1]) if horizontal > 1e-12 else 0.0
        self.correct_angle()

    def rethermalize(self, material):
        """
        Redraw branch and frequency at an inelastic event from the distribution D*C/tau_inelastic.
        Ref. Peraud & Hadjiconstantinou, PRB 84, 205331 (2011).
        """
        self.draw_from_table(material, material.scattering_branch_probabilities, material.scattering_frequency_probabilities)

    def speed_in(self, material):
        """Group velocity dw/dk at the phonon's frequency and branch in the given material."""
        return material.group_velocity(self.branch_number, self.f)

    def assign_wavevector(self, material):
        """Wavevector from the dispersion at the phonon's frequency and branch"""
        self.k = material.wavevector(self.branch_number, self.f)

    def assign_internal_scattering_time(self, material):
        """Draw the time until the next internal scattering event from the total scattering rate"""
        omega = 2 * pi * self.f
        total_rate = 1 / material.phonon_relaxation_time(omega) + self._grain_boundary_rate()
        # Normal events fire only in hydrodynamic tracing; MFP sampling accounts for them with Callaway's kappa2:
        if cf.phonon_hydrodynamic and self.mode is SimulationMode.PHONON_TRACING:
            total_rate += material.phonon_normal_rate(omega)
        self.time_of_internal_scattering = -log(random()) / total_rate
