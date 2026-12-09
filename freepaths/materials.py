"""Module that assigns physical properties according to chosen material"""

from abc import ABC, abstractmethod
from inspect import signature
import numpy as np
from scipy.constants import electron_volt, electron_mass, k as k_B, hbar, pi


class Material(ABC):
    """Base class of materials"""

    # Names of the branches in the dispersion table, in column order:
    dispersion_branch_names = ['LA', 'TA1', 'TA2']

    @abstractmethod
    def assign_phonon_dispersion(self, num_points):
        """Assign phonon dispersion"""

    @abstractmethod
    def phonon_scattering_rates(self, omega):
        """
        Inelastic and elastic phonon scattering rates [1/s] at angular frequency omega.
        Inelastic events (Umklapp) rethermalize the mode, elastic ones (impurities) only redirect it.
        """

    def phonon_relaxation_time(self, omega):
        """Phonon relaxation time [s] from the sum of the scattering rates"""
        inelastic_rate, elastic_rate = self.phonon_scattering_rates(omega)
        return 1 / (inelastic_rate + elastic_rate)

    def phonon_normal_rate(self, omega):
        """
        Momentum-conserving Normal scattering rate [1/s], used only in the hydrodynamic mode.
        Not part of phonon_relaxation_time, since Normal processes are not resistive.
        """
        return 0.0

    def assign_isotope_scattering(self, concentration):
        """
        Tabulate the isotope scattering rate 1/tau = (pi/6) g^2 w^2 D(w) from the dispersion,
        with g^2 the mass variance at the given abundance of the heavy isotope
        and D(w) the phonon DOS per unit cell.
        Ref. Tamura, PRB 27, 858 (1983).
        """
        c_heavy = concentration
        c_light = 1.0 - c_heavy
        m_avg = c_light * self._isotope_mass_light + c_heavy * self._isotope_mass_heavy
        self._isotope_g2 = (c_light * (1 - self._isotope_mass_light / m_avg) ** 2
                            + c_heavy * (1 - self._isotope_mass_heavy / m_avg) ** 2)
        if self._isotope_g2 == 0.0:
            self._isotope_f_grid = None
            self._isotope_rate_grid = None
            return
        # DOS per unit cell, with each branch normalized to one mode per cell:
        k_vec = self.dispersion[:, 0]
        k_max = k_vec[-1]
        k_mid = (k_vec[1:] + k_vec[:-1]) / 2
        d_k = np.diff(k_vec)
        mode_weight = 3.0 * k_mid ** 2 * d_k / k_max ** 3
        f_max = self.dispersion[:, 1:4].max()
        n_bins = 400
        f_edges = np.linspace(0, f_max, n_bins + 1)
        modes_per_cell = np.zeros(n_bins)
        for branch in range(1, 4):
            f_mid = (self.dispersion[1:, branch] + self.dispersion[:-1, branch]) / 2
            modes_per_cell += np.histogram(f_mid, bins=f_edges, weights=mode_weight)[0]
        d_omega = 2 * pi * (f_edges[1] - f_edges[0])
        dos_per_cell = modes_per_cell / d_omega                       # D(w) [s], total integral = 3
        omega_grid = 2 * pi * (f_edges[1:] + f_edges[:-1]) / 2
        self._isotope_f_grid = omega_grid / (2 * pi)
        self._isotope_rate_grid = (pi / 6) * self._isotope_g2 * omega_grid ** 2 * dos_per_cell

    def phonon_isotope_rate(self, omega):
        """Isotope scattering rate [1/s] at angular frequency omega"""
        if self._isotope_rate_grid is None:
            return 0.0
        return float(np.interp(omega / (2 * pi), self._isotope_f_grid, self._isotope_rate_grid))

    def group_velocity(self, branch_number, f):
        """
        Group velocity dw/dk [m/s] at frequency f [Hz] on the given branch, from the two tabulated points closest to f.
        Nearest-point search, since some branches are not monotonic in frequency.
        """
        f_branch = self.dispersion[:, branch_number + 1]
        diffs = np.abs(f_branch - f)
        nearest = diffs.argmin()
        n = len(f_branch)
        if nearest == 0:
            point_num = 0
        elif nearest == n - 1:
            point_num = nearest - 1
        elif diffs[nearest - 1] <= diffs[nearest + 1]:
            point_num = nearest - 1
        else:
            point_num = nearest
        d_omega = 2 * pi * abs(f_branch[point_num + 1] - f_branch[point_num])
        d_k = abs(self.dispersion[point_num + 1, 0] - self.dispersion[point_num, 0])
        return d_omega / d_k

    def wavevector(self, branch_number, f):
        """Wavevector [1/m] at frequency f [Hz] on the given branch, from the closest tabulated point other than k = 0"""
        f_branch = self.dispersion[1:, branch_number + 1]
        nearest = np.abs(f_branch - f).argmin()
        return self.dispersion[nearest + 1, 0]

    def mean_inverse_phase_velocity_sq(self):
        """
        Heat-capacity-weighted mean of 1/v_phase^2 = (k/omega)^2 [s^2/m^2], which converts the crystal momentum
        density into the drift velocity, u = 3 * (P / e) / <(k/omega)^2>.
        """
        if getattr(self, "_mean_inv_vp2", None) is not None:
            return self._mean_inv_vp2
        k_vec = self.dispersion[:, 0]
        k_mid = (k_vec[1:] + k_vec[:-1]) / 2
        d_k = np.diff(k_vec)
        numerator = 0.0
        denominator = 0.0
        for branch in range(1, self.dispersion.shape[1]):
            freqs = (self.dispersion[1:, branch] + self.dispersion[:-1, branch]) / 2
            valid = freqs > 0
            omegas = 2 * pi * freqs[valid]
            x = hbar * omegas / (k_B * self.temp)
            mode_heat_capacity = k_B * x**2 * np.exp(x) / np.expm1(x)**2
            dos = k_mid[valid]**2 * d_k[valid]
            inv_vp2 = (k_mid[valid] / omegas)**2
            numerator += np.sum(dos * mode_heat_capacity * inv_vp2)
            denominator += np.sum(dos * mode_heat_capacity)
        self._mean_inv_vp2 = numerator / denominator
        return self._mean_inv_vp2

    def assign_phonon_sampling_tables(self):
        """
        Tabulate the frequency, wavevector and group velocity of each dispersion bin, and the cumulative
        probabilities to draw a branch and a bin, weighted by the density of states D and mode heat capacity C:
        D*C*v for the emission and D*C/tau_inelastic for the rethermalization.
        Ref. Peraud & Hadjiconstantinou, PRB 84, 205331 (2011).
        """
        self.frequencies_table = []
        self.wavevector_table = []
        self.group_velocity_table = []
        self.emission_frequency_probabilities = []
        self.scattering_frequency_probabilities = []
        emission_branch_weights = []
        scattering_branch_weights = []
        for branch in range(3):
            # Wavevector and frequency grids for this branch
            k_vec = self.dispersion[:, 0]
            f_branch = self.dispersion[:, branch + 1]
            # Bin-midpoint wavevector and bin width in k
            k_mid = (k_vec[1:] + k_vec[:-1]) / 2
            d_k = np.diff(k_vec)
            # Bin-midpoint frequency
            freqs = (f_branch[1:] + f_branch[:-1]) / 2
            # Bin-averaged group velocity dw/dk
            group_velocity = 2 * pi * np.abs(np.diff(f_branch)) / d_k
            # Drop the zero-frequency point at k=0
            valid = freqs > 0
            omegas = 2 * pi * freqs[valid]
            # hw/kT
            x = hbar * omegas / (k_B * self.temp)
            # Mode heat capacity C(w)
            heat_capacity = k_B * x**2 * np.exp(x) / np.expm1(x)**2
            inelastic_rates = np.array([self.phonon_scattering_rates(omega)[0] for omega in omegas])
            # Density of states weight k^2 dk
            dos = k_mid[valid]**2 * d_k[valid]

            self.frequencies_table.append(freqs[valid])
            self.wavevector_table.append(k_mid[valid])
            self.group_velocity_table.append(group_velocity[valid])

            # Cumulative bin weights; the last element is the total weight of
            # the branch, used for the branch probabilities below:
            emission_cumulative = np.cumsum(dos * heat_capacity * group_velocity[valid])
            scattering_cumulative = np.cumsum(dos * heat_capacity * inelastic_rates)
            self.emission_frequency_probabilities.append(emission_cumulative / emission_cumulative[-1])
            self.scattering_frequency_probabilities.append(scattering_cumulative / scattering_cumulative[-1])
            emission_branch_weights.append(emission_cumulative[-1])
            scattering_branch_weights.append(scattering_cumulative[-1])

        self.emission_branch_probabilities = np.cumsum(emission_branch_weights) / np.sum(emission_branch_weights)
        self.scattering_branch_probabilities = np.cumsum(scattering_branch_weights) / np.sum(scattering_branch_weights)

    def assign_dispersion_heat_capacity(self):
        """Volumetric heat capacity [J/K/m^3] of the tabulated dispersion branches"""
        k_vec = self.dispersion[:, 0]
        k_mid = (k_vec[1:] + k_vec[:-1]) / 2
        d_k = np.diff(k_vec)
        total = 0.0
        for branch in range(1, self.dispersion.shape[1]):
            freqs = (self.dispersion[1:, branch] + self.dispersion[:-1, branch]) / 2
            valid = freqs > 0
            omegas = 2 * pi * freqs[valid]
            x = hbar * omegas / (k_B * self.temp)
            mode_heat_capacity = k_B * x**2 * np.exp(x) / np.expm1(x)**2
            dos = k_mid[valid]**2 * d_k[valid] / (2 * pi**2)
            total += np.sum(dos * mode_heat_capacity)
        self.dispersion_heat_capacity = total

    def ballistic_conductance(self):
        """
        Ballistic thermal conductance per unit area [W/m^2/K], G = (1/4) sum int v C d^3k / (2 pi)^3.
        Ref. Huang et al., Nat. Commun. 14, 2044 (2023), Eq. 1.
        """
        k_vec = self.dispersion[:, 0]
        k_mid = (k_vec[1:] + k_vec[:-1]) / 2
        d_k = np.diff(k_vec)
        total = 0.0
        for branch in range(1, self.dispersion.shape[1]):
            freqs = (self.dispersion[1:, branch] + self.dispersion[:-1, branch]) / 2
            group_velocity = 2 * pi * np.abs(np.diff(self.dispersion[:, branch])) / d_k
            valid = freqs > 0
            omegas = 2 * pi * freqs[valid]
            x = hbar * omegas / (k_B * self.temp)
            mode_heat_capacity = k_B * x**2 * np.exp(x) / np.expm1(x)**2
            dos = k_mid[valid]**2 * d_k[valid] / (2 * pi**2)
            total += np.sum(dos * mode_heat_capacity * group_velocity[valid]) / 4.0
        return total


class Si(Material):
    """
    Physical properties of silicon.
    Dispersion - LA after Hopkins et al., APL 95, 161902 (2009), TA flattening at the zone edge (4.5 THz)
    Relaxation time - impurity and Umklapp coefficients fit to the bulk kappa(T) of Glassbrenner & Slack, Phys. Rev. 134, A1058 (1964)
    Phonon-carrier scattering - Asheghi et al., J. Appl. Phys. 91, 5079 (2002)
    Effective masses - Barber, Solid-State Electronics 10, 1039 (1967)
    """

    def __init__(self, temp, num_points=1000, fermi_level=None, doping_concentration=0.0, is_carrier_electron=True):
        self.name = "Si"
        self.density = 2330         # [kg/m^3]
        self.vg = 6000              # [m/s] average sound velocity
        self.temp = temp
        self.assign_electrical_properties(fermi_level)
        self.assign_phonon_carrier_scattering(doping_concentration, is_carrier_electron)
        self.assign_phonon_dispersion(num_points)
        self.assign_dispersion_heat_capacity()
        self.assign_phonon_sampling_tables()

    def assign_phonon_dispersion(self, num_points):
        """Assign phonon dispersion"""

        coefficients_LA = [-9.70e-19, -2.405e-8, 1369.42, 0]
        coefficients_TA = [7.967e-29, 5.674e-19, -7.711e-8, 1081.74, 0]

        self.dispersion = np.zeros((num_points, 4))
        self.dispersion[:, 0] = np.linspace(0, 12e9, num_points)  # Wavevectors
        self.dispersion[:, 1] = np.abs(np.polyval(coefficients_LA, self.dispersion[:, 0]))  # LA branch
        self.dispersion[:, 2] = np.abs(np.polyval(coefficients_TA, self.dispersion[:, 0]))  # TA branch
        self.dispersion[:, 3] = self.dispersion[:, 2]

    def phonon_scattering_rates(self, omega):
        """Umklapp (inelastic) and impurity and carrier (elastic) scattering rates [1/s]"""
        deb_temp = 152.0
        rate_carrier = (self._phonon_carrier_rate_prefactor * omega
                        * (omega < self._phonon_carrier_cutoff_omega))
        rate_impurity = 1.8516e-45 * (omega ** 4) + rate_carrier
        rate_umklapp = 1.1026e-19 * (omega ** 2) * self.temp * np.exp(-deb_temp / self.temp)
        return rate_umklapp, rate_impurity

    def assign_phonon_carrier_scattering(self, doping_concentration, is_carrier_electron):
        """
        Elastic scattering of phonons by free carriers, 1/tau = (m* E_D)^2 w / (2 pi rho hbar^3 v) for q < 2 k_F.
        Ref. Asheghi et al., J. Appl. Phys. 91, 5079 (2002), Eq. 11, with v instead of the misprinted v^2.
        The deformation potential E_D is interpolated in log(n) from their Tables I and III.
        """
        self._phonon_carrier_rate_prefactor = 0.0
        self._phonon_carrier_cutoff_omega = 0.0
        if doping_concentration <= 0:
            return

        doping_cm3 = doping_concentration * 1e-6
        if is_carrier_electron:
            carrier_mass = 0.90 * electron_mass
            log_n = [16.875, 17.398, 17.672, 18.000, 19.301, 20.230]
            e_d_ev = [0.00, 0.05, 0.22, 0.50, 1.33, 2.33]
        else:
            carrier_mass = 0.58 * electron_mass
            log_n = [17.000, 18.000, 19.000]
            e_d_ev = [0.16, 4.00, 5.00]
        deformation_potential = np.interp(np.log10(doping_cm3), log_n, e_d_ev) * electron_volt

        self._phonon_carrier_rate_prefactor = (
            (carrier_mass * deformation_potential) ** 2
            / (2 * pi * self.density * hbar ** 3 * self.vg)
        )
        self._phonon_carrier_cutoff_omega = 2 * (3 * pi ** 2 * doping_concentration) ** (1 / 3) * self.vg

    def assign_electrical_properties(self, fermi_level):
        """Assign electrical properties"""
        self.effective_electron_dos_mass = 1.18 * electron_mass
        self.effective_hole_dos_mass = 0.81 * electron_mass
        self.effective_electron_mass = 0.26 * electron_mass
        self.effective_hole_mass = 0.23 * electron_mass # light hole
        self.dielectric_constant = 11.7

        if fermi_level:
            self.fermi_level = fermi_level
        else:
            self.fermi_level = -0.037 * electron_volt # [J]


class SiC(Material):
    """
    Physical properties of silicon carbide.
    Dispersion - PRB 50, 17054 (1994)
    Relaxation time - Joshi et al., JAP 88, 265 (2000)
    """

    def __init__(self, temp, num_points=1000):
        self.name = "SiC"
        self.density = 3215         # [kg/m^3]
        self.temp = temp
        self.assign_phonon_dispersion(num_points)
        self.assign_dispersion_heat_capacity()
        self.assign_phonon_sampling_tables()

    def assign_phonon_dispersion(self, num_points):
        """Assign phonon dispersion"""

        coefficients_LA = [-3.48834e-18, 1.7604452e-08, 1737.36296, 0]
        coefficients_TA = [-2.21696e-19, -3.43668e-08, 1077.98941, 0]

        self.dispersion = np.zeros((num_points, 4))
        self.dispersion[:, 0] = np.linspace(0, 14414281503, num_points)  # Wavevectors
        self.dispersion[:, 1] = np.abs(np.polyval(coefficients_LA, self.dispersion[:, 0]))  # LA branch
        self.dispersion[:, 2] = np.abs(np.polyval(coefficients_TA, self.dispersion[:, 0]))  # TA branch
        self.dispersion[:, 3] = self.dispersion[:, 2]

    def phonon_scattering_rates(self, omega):
        """Umklapp and four-phonon (inelastic) and impurity (elastic) scattering rates [1/s]"""
        deb_temp = 1200
        rate_impurity = 8.46e-45 * (omega ** 4)
        rate_umklapp = 6.16e-20 * (omega ** 2) * self.temp * np.exp(-deb_temp / self.temp)
        rate_4p = 6.9e-23 * (self.temp ** 2) * (omega ** 2)
        return rate_umklapp + rate_4p, rate_impurity


class Graphite(Material):
    """
    Physical properties of graphite.
    Dispersion - LA and TA from Carbon 91, 266 (2015), ZA from Alofi & Srivastava, PRB 87, 115421 (2013)
    Normal scattering rate - shaped after Guo et al., PRB 104, 075450 (2021)
    """
    dispersion_branch_names = ['LA', 'TA', 'ZA']

    def __init__(self, temp, num_points=1000, isotope_c13_concentration=0.0):
        self.name = "Graphite"
        self.density = 2230            # [kg/m^3]
        self.temp = temp
        self.assign_phonon_dispersion(num_points)
        self.assign_isotope_scattering(isotope_c13_concentration)
        self.assign_dispersion_heat_capacity()
        self.assign_phonon_sampling_tables()

    def assign_phonon_dispersion(self, num_points):
        """Assign phonon dispersion"""

        coefficients_LA = [-1.24989e-18, -4.11304e-08, 3640.918, 0]
        coefficients_TA = [-1.52298e-18, -4.72535e-08, 2304.367, 0]

        self.dispersion = np.zeros((num_points, 4))
        self.dispersion[:, 0] = np.linspace(0, 14500000000, num_points)  # Wavevectors
        self.dispersion[:, 1] = np.abs(np.polyval(coefficients_LA, self.dispersion[:, 0]))  # LA branch
        self.dispersion[:, 2] = np.abs(np.polyval(coefficients_TA, self.dispersion[:, 0]))  # TA branch

        # Flexural ZA branch, omega = b * k^2:
        b_ZA = 3.13e-7  # [m^2/s]
        self.dispersion[:, 3] = b_ZA * self.dispersion[:, 0] ** 2 / (2 * pi)  # ZA branch [Hz]

    # Umklapp rate 1/tau_U = B_U * omega^2 * T * exp(-deb_temp / (alpha * T)), fit to the bulk kappa with Callaway's model:
    _B_U = 4.003e-21     # [s/K]
    _deb_temp = 100.0    # [K] activation temperature, not the Debye temperature
    _alpha = 1.0

    # Normal rate 1/tau_N = C_N * T^3 * g(w), with g(w) = (w/wc)^p / (1 + (w/wc)^p):
    _C_N = 1.0e4                     # [Hz/K^3]
    _N_shape_wc = 2 * pi * 2.93e12   # [rad/s]
    _N_shape_p = 1.38

    # Carbon isotope masses [amu]:
    _isotope_mass_light = 12.0
    _isotope_mass_heavy = 13.003355

    def phonon_scattering_rates(self, omega):
        """Umklapp (inelastic) and isotope (elastic) scattering rates [1/s]"""
        rate_umklapp = self._B_U * (omega ** 2) * self.temp * np.exp(-self._deb_temp / (self._alpha * self.temp))
        return rate_umklapp, self.phonon_isotope_rate(omega)

    def phonon_normal_rate(self, omega):
        """Normal scattering rate [1/s]"""
        shape = (omega / self._N_shape_wc) ** self._N_shape_p
        return self._C_N * (self.temp ** 3) * shape / (1.0 + shape)


class SiGe(Material):
    """
    Physical properties of Si0.8Ge0.2 alloy.
    Dispersion - adapted from Muta et al., J. Alloys Compd. 392, 306 (2005) and Li, J. Phys. Chem. Ref. Data 9, 561 (1980)
    Relaxation time - adapted from Si, not fit to SiGe data, so absolute values are approximate
    Effective masses - linearly interpolated between Si and Ge (Schaffler, 2001)
    """

    def __init__(self, temp, num_points=1000):
        self.name = "SiGe"
        self.density = 3008         # [kg/m^3]
        self.temp = temp
        self.vg = 3700              # [m/s] average sound velocity
        self.effective_electron_dos_mass = 1.06 * electron_mass
        self.effective_electron_mass = 0.23 * electron_mass
        self.effective_hole_dos_mass = 0.71 * electron_mass
        self.effective_hole_mass = 0.19 * electron_mass
        self.assign_phonon_dispersion(num_points)
        self.assign_dispersion_heat_capacity()
        self.assign_phonon_sampling_tables()

    def assign_phonon_dispersion(self, num_points):
        """Assign phonon dispersion"""

        coefficients_LA = [-2.0e-19, -1.0e-8, 1245.0, 0]
        coefficients_TA = [5.0e-29, 4.0e-19, -6.0e-8, 950.0, 0]

        self.dispersion = np.zeros((num_points, 4))
        self.dispersion[:, 0] = np.linspace(0, 12e9, num_points)
        self.dispersion[:, 1] = np.abs(np.polyval(coefficients_LA, self.dispersion[:, 0]))  # LA
        self.dispersion[:, 2] = np.abs(np.polyval(coefficients_TA, self.dispersion[:, 0]))  # TA
        self.dispersion[:, 3] = self.dispersion[:, 2]  # TA2

    def phonon_scattering_rates(self, omega):
        """Umklapp (inelastic) and alloy and impurity (elastic) scattering rates [1/s]"""
        deb_temp = 586.8
        rate_impurity = 3.5e-45 * (omega ** 4)
        rate_umklapp = 1.1e-19 * (omega ** 2) * self.temp * np.exp(-deb_temp / self.temp)
        return rate_umklapp, rate_impurity


class Diamond(Material):
    """
    Physical properties of diamond.
    Dispersion - Warren et al., Phys. Rev. 158, 805 (1967)
    Relaxation time - Umklapp and Normal rates fit with Callaway's model to kappa(T) of natural diamond
    by Onn et al., PRL 68, 2806 (1992) and Wei et al., PRL 70, 3764 (1993), valid up to about 400 K
    """

    # Carbon isotope masses [amu]:
    _isotope_mass_light = 12.0
    _isotope_mass_heavy = 13.003355

    # Umklapp rate 1/tau_U = B_U * omega^2 * T * exp(-deb_temp / (alpha * T)):
    _B_U = 3.1655e-20    # [s/K]
    _deb_temp = 2200.0   # [K]
    _alpha = 3.220

    def __init__(self, temp, num_points=1000, isotope_c13_concentration=0.0):
        self.name = "Diamond"
        self.density = 3515         # [kg/m^3]
        self.temp = temp
        self.assign_phonon_dispersion(num_points)
        self.assign_isotope_scattering(isotope_c13_concentration)
        self.assign_dispersion_heat_capacity()
        self.assign_phonon_sampling_tables()

    def assign_phonon_dispersion(self, num_points):
        """
        Acoustic branches f(k) = A*k + B*k^2 + C*k^3 on the Gamma-X k-axis, with the three
        coefficients fixed by: the long-wavelength sound velocity (f'(0) = v_sound / 2pi),
        the measured zone-edge frequency (f(k_X) = f_X), and a vanishing group velocity at
        the zone boundary (f'(k_X) = 0). TA2 is set equal to TA1.
        """
        a = 3.567e-10                 # lattice constant [m]
        k_X = 2 * pi / a              # Gamma-X zone-boundary wavevector [1/m]

        def branch_coeffs(v_sound, f_X):
            A = v_sound / (2 * pi)
            B = 3 * f_X / k_X ** 2 - 2 * A / k_X
            C = A / k_X ** 2 - 2 * f_X / k_X ** 3
            return [C, B, A, 0]

        coeffs_LA = branch_coeffs(17520.0, 35.9e12)  # LA: v = 17520 m/s, LA(X) = 35.9 THz
        coeffs_TA = branch_coeffs(12820.0, 24.2e12)  # TA: v = 12820 m/s, TA(X) = 24.2 THz

        self.dispersion = np.zeros((num_points, 4))
        self.dispersion[:, 0] = np.linspace(0, k_X, num_points)                       # Wavevectors
        self.dispersion[:, 1] = np.abs(np.polyval(coeffs_LA, self.dispersion[:, 0]))  # LA branch
        self.dispersion[:, 2] = np.abs(np.polyval(coeffs_TA, self.dispersion[:, 0]))  # TA branch
        self.dispersion[:, 3] = self.dispersion[:, 2]

    def phonon_scattering_rates(self, omega):
        """Umklapp (inelastic) and isotope mass-disorder (elastic) scattering rates [1/s]."""
        rate_umklapp = self._B_U * (omega ** 2) * self.temp * np.exp(-self._deb_temp / (self._alpha * self.temp))
        return rate_umklapp, self.phonon_isotope_rate(omega)

    # Normal rate 1/tau_N = (A_N / 2 pi) * omega * T^3, after Wei et al. (1993), Eq. 1:
    _A_N = 1.5537e-11    # [K^-3]

    def phonon_normal_rate(self, omega):
        """Normal scattering rate [1/s]"""
        return (self._A_N / (2 * pi)) * omega * (self.temp ** 3)


def create_material(material_name: str, temp, num_points=1000, fermi_level=None,
                    isotope_c13_concentration=0.0, doping_concentration=0.0,
                    is_carrier_electron=True) -> Material:
    """Create a material, passing only the arguments that its constructor accepts"""
    material_class = get_media_class(material_name)
    parameters = signature(material_class).parameters
    kwargs = {}
    if "num_points" in parameters:
        kwargs["num_points"] = num_points
    if "doping_concentration" in parameters:
        kwargs["doping_concentration"] = doping_concentration
    if "is_carrier_electron" in parameters:
        kwargs["is_carrier_electron"] = is_carrier_electron
    if "fermi_level" in parameters:
        kwargs["fermi_level"] = fermi_level
    if "isotope_c13_concentration" in parameters:
        kwargs["isotope_c13_concentration"] = isotope_c13_concentration
    return material_class(temp, **kwargs)


def get_media_class(material_name: str) -> Material:
    """Material class from its name"""
    if material_name == "Si":
        return Si
    elif material_name == "SiC":
        return SiC
    elif material_name == "Graphite":
        return Graphite
    elif material_name == "SiGe":
        return SiGe
    elif material_name == "Diamond":
        return Diamond
    else:
        raise Exception(f"Material {material_name} is not supported")
