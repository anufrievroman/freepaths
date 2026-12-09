"""This module provides electron class which generates and moves an electron"""

from random import choice, random
from scipy.constants import h, k, hbar, electron_volt, elementary_charge, epsilon_0
from freepaths.config import cf
from freepaths.particle import Particle
from freepaths.options import ParticleType

import numpy as np


def _carrier_dos_mass(material):
    """DOS effective mass of the active carrier (electron or hole)."""
    return material.effective_electron_dos_mass if cf.is_carrier_electron else material.effective_hole_dos_mass


def depletion_width(material):
    """
    Width of the surface depletion layer excluded for carriers, W = sqrt(2*eps*phi_s/(e*N_D)),
    with phi_s = SURFACE_POTENTIAL and N_D = DEPLETION_DOPING or else DOPING_CONCENTRATION.
    Returns 0 without doping or surface potential.
    """
    N_I = cf.depletion_doping if cf.depletion_doping else cf.doping_concentration
    phi = cf.surface_potential
    eps_r = getattr(material, 'dielectric_constant', None)
    if not N_I or phi <= 0 or not eps_r:
        return 0.0
    eps = eps_r * epsilon_0
    return np.sqrt(2.0 * eps * phi / (elementary_charge * N_I))


def electron_mfp(energy, material):
    """
    Carrier mean free path at energy [J], 1/L = 1/ELECTRON_MFP + 1/L_ii(E), where L_ii is
    the Brooks-Herring ionized-impurity term for DOPING_CONCENTRATION ionized dopants.
    Ref. Chattopadhyay & Queisser, Rev. Mod. Phys. 53, 745 (1981).
    """
    lambda_ac = cf.electron_mfp
    N_I = cf.doping_concentration
    if not N_I:
        return lambda_ac

    energy = np.maximum(energy, 1e-4 * elementary_charge)
    m_star = _carrier_dos_mass(material)
    eps = material.dielectric_constant * epsilon_0
    T = cf.temp
    # Debye screening from the free carriers (n = N_I, full activation): 1/L_D^2 = e^2 n / (eps kB T)
    inv_screen_length_sq = elementary_charge**2 * N_I / (eps * k * T)
    b = 8.0 * m_star * energy / (hbar**2 * inv_screen_length_sq)     # b = (2k/beta)^2
    screening = np.maximum(np.log1p(b) - b / (1.0 + b), 1e-12)
    inv_tau_ii = (N_I * elementary_charge**4) / (16.0 * np.pi * np.sqrt(2.0 * m_star) * eps**2 * energy**1.5) * screening
    v = np.sqrt(2.0 * energy / m_star)
    lambda_ii = v / inv_tau_ii                                        # = v * tau_ii
    return 1.0 / (1.0 / lambda_ac + 1.0 / lambda_ii)


class Electron(Particle):
    """An electron particle"""

    def __init__(self, material):
        super().__init__()

        # Assign particle type
        self.type = ParticleType.ELECTRON
        self.is_electron_carrier = cf.is_carrier_electron

        source = choice(cf.particles_sources)
        while True:
            self.x, self.y, self.z = source.generate_coordinates()
            is_in_hole = any(hole.is_inside(self.x, self.y, None, cf) for hole in cf.holes)
            if not is_in_hole:
                break

        # Assign initial angles
        self.theta, self.phi = source.generate_angles()
        self.correct_angle()
        if cf.is_two_dimensional_material:
            self.phi, self.z = 0.0, 0.0

        self.assign_energy()
        self.assign_frequency(material)
        self.assign_speed(material)
        self.assign_internal_scattering_time(material)

    def assign_energy(self):
        """Assign an energy [J] drawn uniformly from the energy grid, with the band edge at 0"""
        num_energy_points = int((cf.energy_upper_bound-cf.energy_lower_bound)/cf.energy_step)
        self.energy = np.random.choice(np.linspace(cf.energy_lower_bound, cf.energy_upper_bound - cf.energy_step, num_energy_points)) * electron_volt + cf.energy_step * electron_volt


    @property
    def wavelength(self):
        raise Exception("Electron wavelength undefined")

    def assign_frequency(self, material):
        """Frequency E/h"""
        self.f = self.energy / h

    def speed_in(self, material):
        """Speed in the given material from the parabolic band"""
        if self.is_electron_carrier:
            effective_mass = material.effective_electron_dos_mass
        else:
            effective_mass = material.effective_hole_dos_mass
        return (2*self.energy/(effective_mass))**(0.5)

    def assign_internal_scattering_time(self, material):
        """Draw the time until the next internal scattering event from the mean free path"""
        mfp = electron_mfp(self.energy, material)
        self.time_of_internal_scattering = -np.log(random()) * (mfp / self.speed)
