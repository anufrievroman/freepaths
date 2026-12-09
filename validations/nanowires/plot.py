"""Plots Fig. 5 (Si nanowires at 300 K) from the results of run.py.

(a) Phonon thermal conductivity vs length of the 155 x 145 nm wire.
(b) Phonon thermal conductivity, (c) electrical conductivity and (d) ZT vs width of square wires.
Run with: python plot.py    (saves Fig_5.pdf)
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import electron_volt

os.chdir(os.path.dirname(os.path.abspath(__file__)))

T = 300
FERMI_LEVEL = -27.4e-3 * electron_volt   # n = 1e19 cm^-3
LENGTHS_UM = [0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]
WIDTHS_NM = list(range(20, 101, 10))


def read(folder, file):
    return np.atleast_1d(np.loadtxt(f"Results/{folder}/Data/{file}", delimiter=','))


def fourier(folder):
    """Effective thermal conductivity and its error."""
    data = read(folder, "Average thermal conductivity.csv")
    return data[0], data[2]


def mfp(folder):
    """Thermal conductivity by MFP sampling and its standard error."""
    return (read(folder, "Thermal conductivity from MFP.csv")[0],
            read(folder, "Thermal conductivity from MFP uncertainty.csv")[0])


def at_fermi_level(folder, file):
    data = np.loadtxt(f"Results/{folder}/Data/{file}", delimiter=',')
    return np.interp(FERMI_LEVEL, data[:, 0], data[:, 1])


fig, (ax_a, ax_b, ax_c, ax_d) = plt.subplots(4, 1, figsize=(4.4, 9.6))

# (a) kappa vs length
experiment = np.loadtxt("data/Anufriev2018_kappa_vs_length.csv", delimiter=',')
kappa_fourier = np.array([fourier(f"Nanowire Fourier L={L:g}um") for L in LENGTHS_UM])
kappa_mfp = np.array([mfp(f"Nanowire MFP L={L:g}um") for L in LENGTHS_UM])
ax_a.errorbar(LENGTHS_UM, kappa_fourier[:, 0], kappa_fourier[:, 1], fmt='o-', label='FreePATHS (Fourier)')
ax_a.errorbar(LENGTHS_UM, kappa_mfp[:, 0], kappa_mfp[:, 1], fmt='D-', label='FreePATHS (MFP sampling)')
ax_a.errorbar(*experiment.T, fmt='o', color='black', label='Anufriev et al. (2018)')
ax_a.set(xlabel='Nanowire length, L (µm)', ylabel='κ$_{ph}$ (W/m·K)', ylim=(30, 55))
ax_a.legend(loc='lower right')

# (b-d) width sweep
kappa_fourier = np.array([fourier(f"Nanowire Fourier W={w}nm")[0] for w in WIDTHS_NM])
kappa_mfp = np.array([mfp(f"Nanowire MFP W={w}nm")[0] for w in WIDTHS_NM])
electrons = [f"Nanowire electrons W={w}nm" for w in WIDTHS_NM]
sigma = np.array([at_fermi_level(e, "Electron conductivity.csv") for e in electrons])
seebeck = np.array([abs(at_fermi_level(e, "Seebeck coefficient.csv")) for e in electrons])
kappa_el = np.array([at_fermi_level(e, "Thermal conductivity el.csv") for e in electrons])
power_factor = seebeck**2 * sigma
zianni = np.loadtxt("data/Zianni2016.csv", delimiter=',')   # width, kappa, sigma, S, ZT
li = np.loadtxt("data/Li2003_kappa_vs_diameter.csv", delimiter=',')

ax_b.plot(WIDTHS_NM, kappa_fourier, 'o-', label='FreePATHS (Fourier)')
ax_b.plot(WIDTHS_NM, kappa_mfp, 's-', label='FreePATHS (MFP sampling)')
ax_b.plot(zianni[:, 0], zianni[:, 1], 'D', color='black', label='Zianni (2016)')
ax_b.plot(li[:, 0], li[:, 1], '^', color='green', label='Li et al. (2003)')
ax_b.set(ylabel='κ$_{ph}$ (W/m·K)')

ax_c.plot(WIDTHS_NM, sigma * 1e-3, 'o-', label=f'FreePATHS (S = {seebeck.mean() * 1e6:.0f} µV/K)')
ax_c.plot(zianni[:, 0], zianni[:, 2], 'D', color='black',
          label=f'Zianni (S = {zianni[:, 3].mean():.0f} µV/K)')
ax_c.set(ylabel='σ (kS/m)', ylim=(0, 40))

ax_d.plot(WIDTHS_NM, power_factor * T / (kappa_fourier + kappa_el), 'o-', label='FreePATHS (Fourier)')
ax_d.plot(WIDTHS_NM, power_factor * T / (kappa_mfp + kappa_el), 's-', label='FreePATHS (MFP sampling)')
ax_d.plot(zianni[:, 0], zianni[:, 4], 'D', color='black', label='Zianni (2016)')
ax_d.set(ylabel='ZT', xlabel='Nanowire width, w (nm)')

for ax in (ax_b, ax_c, ax_d):
    ax.set_xlim(15, 105)
    ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig("Fig_5.pdf")
