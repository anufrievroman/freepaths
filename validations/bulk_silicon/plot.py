"""Plots Fig. 3 (bulk Si at 300 K) from the results of run.py.

(a) Thermal conductivity by the Fourier approach vs domain length.
(b) Cumulative thermal conductivity by MFP sampling vs phonon mean free path.
Run with: python plot.py    (saves Fig_3.pdf)
"""

import os
import numpy as np
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))

KAPPA_BULK = 156   # W/m/K, Glassbrenner & Slack (1964), +-5%
LENGTHS_UM = [0.1, 0.2, 0.3, 0.5, 1, 2, 5, 10, 20, 50, 100]

fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(9.5, 3.6))
for ax in (ax_a, ax_b):
    ax.axhline(KAPPA_BULK, color='green', linestyle='--', label='Glassbrenner & Slack (1964)')
    ax.axhspan(0.95 * KAPPA_BULK, 1.05 * KAPPA_BULK, color='green', alpha=0.15)

# (a) Fourier approach. Columns: K_effective, K_material, error_effective, error_material
kappa = np.array([np.loadtxt(f"Results/Bulk Si Fourier L={L:g}um/Data/Average thermal conductivity.csv",
                             delimiter=',') for L in LENGTHS_UM])
ax_a.errorbar(LENGTHS_UM, kappa[:, 0], yerr=kappa[:, 2], fmt='o-', color='royalblue', label='FreePATHS')
ax_a.set(xscale='log', yscale='log', xlabel='Length of the simulation, L (µm)',
         ylabel='Thermal conductivity (W/m·K)', title='Fourier approach')
ax_a.set_yticks([50, 100, 150], ['50', '100', '150'], minor=False)
ax_a.set_yticks([], minor=True)
ax_a.legend()

# (b) MFP sampling: cumulative sum of the mode contributions sorted by their mean free path
data = "Results/Bulk Si MFP sampling/Data"
mfp = np.loadtxt(f"{data}/All mean free paths.csv")
kappa_modes = np.loadtxt(f"{data}/All thermal conductivities.csv")
order = np.argsort(mfp)
regner = np.loadtxt("data/Regner2013_accumulation_311K.csv", delimiter=',')
ax_b.plot(mfp[order] * 1e6, np.cumsum(kappa_modes[order]), color='royalblue', label='FreePATHS')
ax_b.errorbar(regner[:, 0], regner[:, 1], yerr=0.06 * 143, fmt='o', color='black', ms=3,
              label='Regner et al. (2013)')
ax_b.set(xscale='log', xlim=(1e-2, 3e2), ylim=(0, None), xlabel='Phonon mean free path (µm)',
         ylabel='Cumulative thermal conductivity (W/m·K)', title='MFP sampling')
ax_b.legend(loc='upper left')

fig.tight_layout()
fig.savefig("Fig_3.pdf")
