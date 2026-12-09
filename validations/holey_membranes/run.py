"""Runs all simulations of Figs. 6 and 7 (holey Si membranes at 300 K). Results go to Results/.

Run with: python run.py    (then: python plot_fig6.py and python plot_fig7.py)
Finished runs are skipped, so the script can be restarted after an interruption.
"""

import os
import re
import subprocess
import tempfile
import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)))

NECKS_NM = [15, 17.5, 20, 22.5, 25, 27.5, 30, 32.5, 35]
WIDE_NECKS_NM = [40, 45, 50, 55, 60]


def run(input_file, mode, **parameters):
    """Run freepaths on input_file with the given parameters replaced."""
    if os.path.exists(f"Results/{parameters['OUTPUT_FOLDER_NAME']}/Information.txt"):
        return
    text = open(input_file).read()
    for name, value in parameters.items():
        text, count = re.subn(rf"^{name}\s*=.*$", f"{name} = {value!r}", text, flags=re.M)
        assert count == 1, f"{name} not found in {input_file}"
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, input_file)
        open(path, "w").write(text)
        subprocess.run(["freepaths", *mode, path], check=True)


# Reference membranes without holes (dashed lines in Fig. 6):
run("membrane_phonons_mfp.py", ["-s"], OUTPUT_FOLDER_NAME="Membrane phonons MFP")
run("membrane_phonons_fourier.py", [], OUTPUT_FOLDER_NAME="Membrane phonons Fourier")
run("membrane_electrons.py", ["-e"], OUTPUT_FOLDER_NAME="Membrane electrons")

# Mapping constant of the holey domain without holes, so that all necks share the same calibration:
run("holey_electrons.py", ["-e"], OUTPUT_FOLDER_NAME="Holey electrons calibration",
    neck=60e-9, MEAN_MAPPING_CONSTANT=None)
mapping_constant = np.loadtxt("Results/Holey electrons calibration/Data/Mapping constant.csv",
                              delimiter=',')[:, 1].mean()

# Fig. 6: phonons in both modes and carriers vs neck:
for neck in NECKS_NM:
    run("holey_phonons_mfp.py", ["-s"], OUTPUT_FOLDER_NAME=f"Holey phonons MFP neck={neck:g}nm",
        neck=neck * 1e-9)
    run("holey_phonons_fourier.py", [], OUTPUT_FOLDER_NAME=f"Holey phonons Fourier neck={neck:g}nm",
        neck=neck * 1e-9)
    run("holey_electrons.py", ["-e"], OUTPUT_FOLDER_NAME=f"Holey electrons neck={neck:g}nm",
        neck=neck * 1e-9, MEAN_MAPPING_CONSTANT=mapping_constant)

# Fig. 6b: surface depletion for three band bendings:
for surface_potential in [0.05, 0.15, 0.20]:
    for neck in [22.5, 25, 27.5, 30]:
        run("holey_electrons.py", ["-e"],
            OUTPUT_FOLDER_NAME=f"Holey electrons neck={neck:g}nm depletion={surface_potential:g}eV",
            neck=neck * 1e-9, MEAN_MAPPING_CONSTANT=mapping_constant, SURFACE_POTENTIAL=surface_potential)

# Fig. 7: necks up to the unpatterned membrane, carriers over a wider energy range, and bulk:
for neck in WIDE_NECKS_NM:
    run("holey_phonons_mfp.py", ["-s"], OUTPUT_FOLDER_NAME=f"Holey phonons MFP neck={neck:g}nm",
        neck=neck * 1e-9)
for neck in NECKS_NM + WIDE_NECKS_NM:
    run("holey_electrons.py", ["-e"], OUTPUT_FOLDER_NAME=f"Holey electrons neck={neck:g}nm 350meV",
        neck=neck * 1e-9, MEAN_MAPPING_CONSTANT=mapping_constant, ENERGY_UPPER_BOUND=350e-3)
run("bulk_electrons.py", ["-e"], OUTPUT_FOLDER_NAME="Bulk electrons")
