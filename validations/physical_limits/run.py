"""Runs the simulations that compare FreePATHS with known physical limits. Results go to Results/.

Run with: python run.py    (then: python plot.py)
Finished runs are skipped, so the script can be restarted after an interruption.
"""

import os
import re
import subprocess
import tempfile

os.chdir(os.path.dirname(os.path.abspath(__file__)))

PROCESSES = 2
MEAN_FREE_PATH = 60e-9   # of the gray medium


def run(input_file, mode, **parameters):
    """Run freepaths on input_file with the given parameters replaced or added."""
    if os.path.exists(f"Results/{parameters['OUTPUT_FOLDER_NAME']}/Information.txt"):
        return
    text = open(input_file).read() + f"\nNUMBER_OF_PROCESSES = {PROCESSES}\n"
    for name, value in parameters.items():
        text, count = re.subn(rf"^{name}\s*=.*$", f"{name} = {value!r}", text, flags=re.M)
        if count == 0:
            text += f"{name} = {value!r}\n"
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, input_file)
        open(path, "w").write(text)
        subprocess.run(["freepaths", *mode, path], check=True)


# Diffusive limit: bulk gray medium with an increasing number of particles, four runs each, and by MFP sampling:
for particles in [500, 1000, 2000, 4000, 8000, 16000]:
    for repeat in range(1, 5):
        run("gray_box.py", [], OUTPUT_FOLDER_NAME=f"Diffusive N={particles} run {repeat}", NUMBER_OF_PARTICLES=particles)
run("gray_box.py", ["-s"], OUTPUT_FOLDER_NAME="Diffusive MFP sampling", NUMBER_OF_PARTICLES=300)

# Ballistic limit: no internal scattering, specular walls:
run("gray_box.py", [], OUTPUT_FOLDER_NAME="Ballistic", NUMBER_OF_PARTICLES=20000, INCLUDE_INTERNAL_SCATTERING=False,
    LENGTH=300e-9, TIMESTEP=1e-12, NUMBER_OF_TIMESTEPS=20000, NUMBER_OF_VIRTUAL_TIMESTEPS=40000, NUMBER_OF_PIXELS_Y=30)

# Thin films with diffuse top and bottom, thickness from 1/4 to 4 mean free paths (Fuchs-Sondheimer):
for ratio in [0.25, 0.5, 1, 2, 4]:
    timestep = min(0.5e-12, ratio * MEAN_FREE_PATH / 20 / 6000)
    run("gray_box.py", [], OUTPUT_FOLDER_NAME=f"Film d={ratio:g}MFP", NUMBER_OF_PARTICLES=4000,
        THICKNESS=ratio * MEAN_FREE_PATH, LENGTH=600e-9, TOP_ROUGHNESS=1e-6, BOTTOM_ROUGHNESS=1e-6,
        TIMESTEP=timestep, NUMBER_OF_TIMESTEPS=int(100e-9 / timestep), NUMBER_OF_VIRTUAL_TIMESTEPS=int(200e-9 / timestep))

# Casimir limit of diffuse wires:
for side_nm in [20, 40, 60, 80]:
    run("gray_wire.py", [], OUTPUT_FOLDER_NAME=f"Wire a={side_nm}nm", side=side_nm * 1e-9)

# Clausing transmission of a diffuse duct:
for ratio in [0.5, 1, 2, 4, 8]:
    run("duct.py", [], OUTPUT_FOLDER_NAME=f"Duct L={ratio:g}a", LENGTH=ratio * 100e-9)
