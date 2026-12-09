"""Plots Fig. 6 (holey Si membranes vs Lim et al. 2016) from the results of run.py.

(a) Total thermal conductivity, (b) electrical conductivity with surface depletion, (c) ZT vs neck size.
Values are in the solid (porosity-corrected) convention of Lim et al.; dashed lines are membranes without holes.
Run with: python plot_fig6.py    (saves Fig_6.pdf)
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import electron_volt, elementary_charge, epsilon_0

os.chdir(os.path.dirname(os.path.abspath(__file__)))

T = 300
FERMI_LEVEL = -87e-3 * electron_volt
NECKS_NM = np.array([15, 17.5, 20, 22.5, 25, 27.5, 30, 32.5, 35])
DEPLETION_NECKS_NM = [22.5, 25, 27.5, 30]
SURFACE_POTENTIALS = [0.05, 0.15, 0.20]


def read(folder, file):
    return np.loadtxt(f"Results/{folder}/Data/{file}", delimiter=',')


def at_fermi_level(folder, file):
    data = read(folder, file)
    return np.interp(FERMI_LEVEL, data[:, 0], data[:, 1])


def carriers(folder):
    """Electrical conductivity, power factor and electronic thermal conductivity."""
    sigma = at_fermi_level(folder, "Electron conductivity.csv")
    seebeck = at_fermi_level(folder, "Seebeck coefficient.csv")
    return sigma, seebeck**2 * sigma, at_fermi_level(folder, "Thermal conductivity el.csv")


# Simulations. MFP csv columns: K_material, porosity, Eucken factor, K_effective
mfp = np.array([read(f"Holey phonons MFP neck={n:g}nm", "Thermal conductivity from MFP.csv") for n in NECKS_NM])
kappa_mfp = mfp[:, 0] / (1 + mfp[:, 1] / 2)
kappa_fourier = np.array([read(f"Holey phonons Fourier neck={n:g}nm", "Average thermal conductivity.csv")[1]
                          for n in NECKS_NM])
sigma, power_factor, kappa_el = np.array([carriers(f"Holey electrons neck={n:g}nm") for n in NECKS_NM]).T

kappa_mfp_ref = read("Membrane phonons MFP", "Thermal conductivity from MFP.csv")[3]
kappa_fourier_ref = read("Membrane phonons Fourier", "Average thermal conductivity.csv")[1]
sigma_ref, power_factor_ref, kappa_el_ref = carriers("Membrane electrons")

# Lim et al. (2016), low-doped sample
lim_kappa = np.loadtxt("data/Lim2016_kappa_vs_neck_300K.csv", delimiter=',')
lim_pf = np.loadtxt("data/Lim2016_pf_ratio_vs_neck_300K.csv", delimiter=',')   # neck, error, ratio, error
lim_zt = np.loadtxt("data/Lim2016_zt_vs_neck_300K.csv", delimiter=',')         # neck, error, ZT, error
LIM_KAPPA_REF, LIM_SIGMA_REF, LIM_ZT_REF = 53.9, 4.0e3, 0.0044
lim_sigma = LIM_SIGMA_REF / lim_pf[:, 2]

fig, (ax_a, ax_b, ax_c) = plt.subplots(3, 1, figsize=(4.4, 7.5), sharex=True)
blue, green = 'royalblue', plt.cm.viridis(0.7)

# (a) total thermal conductivity
ax_a.plot(NECKS_NM, kappa_mfp + kappa_el, 'o-', color=blue, label='FreePATHS (MFP sampling)')
ax_a.plot(NECKS_NM, kappa_fourier + kappa_el, 'D-', color=green, label='FreePATHS (Fourier)')
ax_a.plot(lim_kappa[:, 0], lim_kappa[:, 1], 'o', color='black', label='Lim et al. (2016)')
for value, color in [(kappa_mfp_ref + kappa_el_ref, blue), (kappa_fourier_ref + kappa_el_ref, green),
                     (LIM_KAPPA_REF, 'black')]:
    ax_a.axhline(value, color=color, linestyle='--')
ax_a.set(yscale='log', ylim=(1, 100), ylabel='κ$_{ph}$ + κ$_{el}$ (W/m·K)')
ax_a.legend(fontsize=7)

# (b) electrical conductivity, without and with surface depletion of width W
ax_b.plot(NECKS_NM, sigma * 1e-3, 'o-', color=plt.cm.viridis(0.05), label='FreePATHS, W = 0')
ax_b.axhline(sigma_ref * 1e-3, color=plt.cm.viridis(0.05), linestyle='--')
for surface_potential, shade in zip(SURFACE_POTENTIALS, [0.3, 0.55, 0.8]):
    width = np.sqrt(2 * 11.7 * epsilon_0 * surface_potential / (elementary_charge * 3.1e24))
    sigma_depleted = [at_fermi_level(f"Holey electrons neck={n:g}nm depletion={surface_potential:g}eV",
                                     "Electron conductivity.csv") for n in DEPLETION_NECKS_NM]
    ax_b.plot(DEPLETION_NECKS_NM, np.array(sigma_depleted) * 1e-3, '^-', color=plt.cm.viridis(shade),
              label=f'FreePATHS, W = {width * 1e9:.1f} nm')
ax_b.errorbar(lim_pf[:, 0], lim_sigma * 1e-3, yerr=lim_sigma * lim_pf[:, 3] / lim_pf[:, 2] * 1e-3,
              fmt='o', color='black', label='Lim et al. (2016)')
ax_b.axhline(LIM_SIGMA_REF * 1e-3, color='black', linestyle='--')
ax_b.set(ylim=(0, 4.5), ylabel='σ (kS/m)')
ax_b.legend(fontsize=7)

# (c) ZT
ax_c.plot(NECKS_NM, power_factor * T / (kappa_mfp + kappa_el), 'o-', color=blue, label='FreePATHS (MFP sampling)')
ax_c.plot(NECKS_NM, power_factor * T / (kappa_fourier + kappa_el), 's-', color=green, label='FreePATHS (Fourier)')
ax_c.errorbar(lim_zt[:, 0], lim_zt[:, 2], yerr=lim_zt[:, 3], fmt='o', color='black', label='Lim et al. (2016)')
for kappa_ref, color in [(kappa_mfp_ref, blue), (kappa_fourier_ref, green)]:
    ax_c.axhline(power_factor_ref * T / (kappa_ref + kappa_el_ref), color=color, linestyle='--')
ax_c.axhline(LIM_ZT_REF, color='black', linestyle='--')
ax_c.set(ylim=(0, None), xlim=(15, 35), ylabel='ZT', xlabel='Neck size, n (nm)')
ax_c.legend(fontsize=7)

fig.tight_layout()
fig.savefig("Fig_6.pdf")
