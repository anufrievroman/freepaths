"""Module that calculates the phonon transmission through thin layers with the SMMM model, Ran & Cao, PRB 110, 024302 (2024)"""

import math
import numpy as np


def get_k_from_omega(omega, material, branch_number):
    """Wavevector at angular frequency omega on the given branch of the material's dispersion"""
    freq_branch = material.dispersion[:, branch_number + 1]
    k_values = material.dispersion[:, 0]
    omega_values = 2 * np.pi * freq_branch
    return np.interp(omega, omega_values, k_values)


def lambda_from_k(k):
    """Compute the wavelength from the wavevector"""
    return 2 * math.pi / k if k != 0 else float('inf')


def alpha_spec(theta_i, vg_i, vg_j, rho_i, rho_j):
    """
    Specular (AMM) transmission coefficient 4*A*B / (A + B)^2 with A = Z_j/Z_i and B = cos(theta_j)/cos(theta_i),
    Eq. 20 of Ran & Cao, and the angle theta_j from Snell's law sin(theta_j) = (vg_j/vg_i) * sin(theta_i).
    """
    if vg_i <= 0 or vg_j <= 0:
        return 0.0
    sin_theta_j = (vg_j / vg_i) * math.sin(theta_i)
    if abs(sin_theta_j) >= 1:
        return 0.0  # Total reflection

    theta_j = math.asin(sin_theta_j)
    Z_i = rho_i * vg_i
    Z_j = rho_j * vg_j

    num = 4 * Z_i * Z_j * abs(math.cos(theta_i)) * abs(math.cos(theta_j))
    den = (Z_i * abs(math.cos(theta_j)) + Z_j * abs(math.cos(theta_i))) ** 2
    return num / den


def alpha_diff(k_i, k_j, P_i, P_j):
    """Diffuse transmission coefficient from the wavevectors k and specularities P on both sides"""
    num = (1 - P_j) * k_j**2
    den = (1 - P_i) * k_i**2 + (1 - P_j) * k_j**2
    return num / den if den != 0 else 0.0


def alpha_total_2T(theta_i, vg_i, vg_j, rho_i, rho_j, omega_i, omega_j, material_i, material_j, branch_number, roughness):
    """
    Transmission through a thin layer j in medium i, T = T1 * T2, with T = P * a_spec + (1 - P) * a_diff at each interface
    """
    # A mode above the top of its branch in the layer has no state to go to:
    if omega_j > 2 * math.pi * material_j.dispersion[:, branch_number + 1].max():
        return 0.0
    if vg_i <= 0 or vg_j <= 0:
        return 0.0

    # First transition: from outer crystal to inside the layer
    k_i = get_k_from_omega(omega_i, material_i, branch_number)
    k_j = get_k_from_omega(omega_j, material_j, branch_number)

    wavelength_i = lambda_from_k(k_i)
    wavelength_j = lambda_from_k(k_j)

    P_i = math.exp(-16 * math.pi**2 * roughness**2 / wavelength_i**2)
    P_j = math.exp(-16 * math.pi**2 * roughness**2 / wavelength_j**2)

    # Total reflection is possible only at the entry into a faster layer:
    sin_theta_t1 = (vg_j / vg_i) * math.sin(theta_i)
    if abs(sin_theta_t1) >= 1:
        return 0.0
    theta_t1 = math.asin(sin_theta_t1)

    a_s1 = alpha_spec(theta_i, vg_i, vg_j, rho_i, rho_j)
    a_d1 = alpha_diff(k_i, k_j, P_i, P_j)
    T1 = P_i * a_s1 + (1 - P_i) * a_d1

    # Second transition: From inside the layer to outer crystal
    a_s2 = alpha_spec(theta_t1, vg_j, vg_i, rho_j, rho_i)
    a_d2 = alpha_diff(k_j, k_i, P_j, P_i)
    T2 = P_j * a_s2 + (1 - P_j) * a_d2

    return T1 * T2
