"""Plots the comparison of FreePATHS with known physical limits from the results of run.py.

Saves Diffusive_limit.png, Fuchs_Sondheimer.png, Casimir_limit.png, Clausing_transmission.png,
and prints a summary table.
Run with: python plot.py
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FormatStrFormatter
from scipy.integrate import quad

os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "../../tests")
from gray_material import Gray, VELOCITY, RELAXATION_TIME, bulk_conductivity
from reference_duct import reference_transmission

plt.rcParams.update({'font.family': 'Arial' if 'Arial' in font_manager.get_font_names() else 'sans-serif',
                     'axes.labelsize': 10, 'lines.linewidth': 1.0, 'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.frameon': False, 'legend.fontsize': 8,
                     'figure.autolayout': True, 'figure.figsize': [5, 3.5], 'figure.dpi': 300, 'savefig.dpi': 300})
THEORY = dict(color='black', linewidth=1.0)
FREEPATHS = dict(fmt='o', color='royalblue', markersize=4, linewidth=0.8, capsize=0)

KAPPA_BULK = bulk_conductivity(300)
HEAT_CAPACITY = Gray(300).dispersion_heat_capacity
MEAN_FREE_PATH = VELOCITY * RELAXATION_TIME
summary = []


def fourier(folder):
    """Effective thermal conductivity and its error"""
    data = np.loadtxt(f"Results/{folder}/Data/Average thermal conductivity.csv", delimiter=',')
    return data[0], data[2]


def fuchs_sondheimer(delta):
    """kappa_film / kappa_bulk for a film of delta mean free paths with diffuse surfaces (Sondheimer, 1952)"""
    integral, _ = quad(lambda x: (x**-3 - x**-5) * (1 - np.exp(-delta * x)), 1, np.inf)
    return 1 - 3 / (2 * delta) * integral


# Diffusive limit vs number of particles:
particles = [500, 1000, 2000, 4000, 8000, 16000]
runs = np.array([[fourier(f"Diffusive N={n} run {r}")[0] for r in range(1, 5)] for n in particles])
kappa = np.column_stack([runs.mean(axis=1), runs.std(axis=1, ddof=1)])   # mean and spread of the four runs
mfp_sampling = np.loadtxt("Results/Diffusive MFP sampling/Data/Thermal conductivity from MFP.csv", delimiter=',')[0]
fig, ax = plt.subplots()
ax.axhline(KAPPA_BULK, **THEORY, label='Exact, $C v^2 \\tau / 3$')
ax.errorbar(particles, kappa[:, 0], kappa[:, 1], **FREEPATHS, label='FreePATHS (Fourier), four runs')
ax.set(xscale='log', xlabel='Number of particles', ylabel='Thermal conductivity (W/m·K)')
ax.legend()
ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
fig.savefig("Diffusive_limit.png")
summary.append(("Diffusive limit, Fourier (16000 particles)", "C v² τ / 3", kappa[-1, 0], KAPPA_BULK, "W/m·K"))
summary.append(("Diffusive limit, MFP sampling", "C v² τ / 3", mfp_sampling, KAPPA_BULK, "W/m·K"))

# Ballistic limit: flat interior temperature, J / (2 T) equals the Landauer conductance:
temperature = np.loadtxt("Results/Ballistic/Data/Temperature profiles y.csv", delimiter=',')
flux = np.loadtxt("Results/Ballistic/Data/Heat flux profiles y.csv", delimiter=',')
rows = slice(int(0.2 * len(temperature)), int(0.8 * len(temperature)))
conductance = np.mean(flux[rows, 5:9]) / (2 * np.mean(temperature[rows, 5:9]))
summary.append(("Ballistic limit", "Landauer, Σ C v / 4", conductance * 1e-9, Gray(300).ballistic_conductance() * 1e-9, "GW/m²·K"))

# Fuchs-Sondheimer reduction in thin films:
ratios = [0.25, 0.5, 1, 2, 4]
films = np.array([fourier(f"Film d={r:g}MFP") for r in ratios]) / KAPPA_BULK
delta = np.logspace(-1, 1, 100)
fig, ax = plt.subplots()
ax.plot(delta, [fuchs_sondheimer(d) for d in delta], **THEORY, label='Fuchs-Sondheimer')
ax.errorbar(ratios, films[:, 0], films[:, 1], **FREEPATHS, label='FreePATHS')
ax.set(xscale='log', xlim=(0.1, 10), ylim=(0, 1), xlabel='Film thickness / mean free path', ylabel='$\\kappa_{film}$ / $\\kappa_{bulk}$')
ax.legend(loc='lower right')
ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
fig.savefig("Fuchs_Sondheimer.png")
for r, (k, _) in zip(ratios, films):
    summary.append((f"Thin film, thickness {r:g} MFP", "Fuchs-Sondheimer", k, fuchs_sondheimer(r), "of bulk"))

# Casimir limit of diffuse square wires:
sides = np.array([20, 40, 60, 80])
wires = np.array([fourier(f"Wire a={a}nm") for a in sides])
casimir = HEAT_CAPACITY * VELOCITY * 1.115 * sides * 1e-9 / 3
fig, ax = plt.subplots()
a = np.linspace(0, 90, 10)
ax.plot(a, HEAT_CAPACITY * VELOCITY * 1.115 * a * 1e-9 / 3, **THEORY, label='Casimir, $C v (1.115\\,a) / 3$')
ax.errorbar(sides, wires[:, 0], wires[:, 1], **FREEPATHS, label='FreePATHS')
ax.set(xlim=(0, 90), ylim=(0, None), xlabel='Wire side, a (nm)', ylabel='Thermal conductivity (W/m·K)')
ax.legend()
fig.savefig("Casimir_limit.png")
for side, (k, _), c in zip(sides, wires, casimir):
    summary.append((f"Diffuse wire, side {side} nm", "Casimir", k, c, "W/m·K"))

# Clausing transmission of diffuse square ducts:
lengths = [0.5, 1, 2, 4, 8]
transmission = np.array([np.mean(np.loadtxt(f"Results/Duct L={r:g}a/Data/All travel times.csv") > 0) for r in lengths])
error = np.sqrt(transmission * (1 - transmission) / 20000)
curve = np.logspace(np.log10(0.3), np.log10(10), 25)
fig, ax = plt.subplots()
ax.plot(curve, [reference_transmission(r, "square", 1.0, n=50000) for r in curve], **THEORY, label='Ray tracing')
ax.errorbar(lengths, transmission, error, **FREEPATHS, label='FreePATHS')
ax.set(xscale='log', xlim=(0.3, 10), ylim=(0, 1), xlabel='Duct length / side', ylabel='Transmission')
ax.legend()
ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
fig.savefig("Clausing_transmission.png")
for r, t in zip(lengths, transmission):
    summary.append((f"Diffuse duct, length {r:g} sides", "Clausing (ray tracing)", t, reference_transmission(r, "square", 1.0), ""))

print("| Case | Reference | FreePATHS | Exact | Deviation |\n|---|---|---|---|---|")
for case, reference, value, exact, unit in summary:
    print(f"| {case} | {reference} | {value:.4g} {unit} | {exact:.4g} {unit} | {100 * (value / exact - 1):+.1f}% |")
