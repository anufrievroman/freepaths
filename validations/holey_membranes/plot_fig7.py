"""Plots Fig. 7 (ZT map of a holey Si membrane vs neck size and Fermi level) from the results of run.py.

The top strip is bulk p-type Si with a phonon thermal conductivity of 150 W/m/K.
Run with: python plot_fig7.py    (saves Fig_7.pdf)
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import electron_volt

os.chdir(os.path.dirname(os.path.abspath(__file__)))

T = 300
NECKS_NM = [15, 17.5, 20, 22.5, 25, 27.5, 30, 32.5, 35, 40, 45, 50, 55, 60]
FERMI_LEVELS_MEV = np.arange(-200, 101, 5)
KAPPA_BULK = 150


def zt(folder, kappa_ph):
    """ZT vs Fermi level."""
    seebeck, sigma, kappa_el = [np.loadtxt(f"Results/{folder}/Data/{file}", delimiter=',') for file in
                                ("Seebeck coefficient.csv", "Electron conductivity.csv", "Thermal conductivity el.csv")]
    values = seebeck[:, 1]**2 * sigma[:, 1] * T / (kappa_ph + kappa_el[:, 1])
    return np.interp(FERMI_LEVELS_MEV, seebeck[:, 0] / electron_volt * 1e3, values)


def kappa_ph(neck):
    """Phonon thermal conductivity in the solid convention, K_material / (1 + porosity / 2)."""
    data = np.loadtxt(f"Results/Holey phonons MFP neck={neck:g}nm/Data/Thermal conductivity from MFP.csv",
                      delimiter=',')
    return data[0] / (1 + data[1] / 2)


zt_map = np.array([zt(f"Holey electrons neck={n:g}nm 350meV", kappa_ph(n)) for n in NECKS_NM])
zt_bulk = zt("Bulk electrons", KAPPA_BULK)[None, :]

fig, (ax_bulk, ax) = plt.subplots(2, 1, figsize=(3.6, 3.9), sharex=True,
                                  gridspec_kw=dict(height_ratios=[1, 18]), constrained_layout=True)
style = dict(cmap='viridis', vmin=0, vmax=zt_map.max(), shading='auto', rasterized=True)
ax_bulk.pcolormesh(FERMI_LEVELS_MEV, [0, 1], np.vstack([zt_bulk, zt_bulk]), **style)
ax_bulk.set(yticks=[], title='Bulk Si')
mesh = ax.pcolormesh(FERMI_LEVELS_MEV, NECKS_NM, zt_map, **style)
ax.set(xlabel='Fermi level, E$_F$ (meV)', ylabel='Neck size (nm)')
fig.colorbar(mesh, ax=[ax_bulk, ax], location='top', shrink=0.7, label='Figure of merit, ZT')

i, j = np.unravel_index(zt_map.argmax(), zt_map.shape)
print(f"Maximum ZT = {zt_map[i, j]:.3f} at neck {NECKS_NM[i]} nm and E_F = {FERMI_LEVELS_MEV[j]} meV")
fig.savefig("Fig_7.pdf")
