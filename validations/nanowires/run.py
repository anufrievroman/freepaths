"""Runs all simulations of Fig. 5 (Si nanowires at 300 K). Results go to Results/.

Run with: python run.py    (then: python plot.py)
Finished runs are skipped, so the script can be restarted after an interruption.
"""

import os
import re
import subprocess
import tempfile

os.chdir(os.path.dirname(os.path.abspath(__file__)))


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


# (a) 155 x 145 nm wire, length 0.5-5 um:
for length_um in [0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]:
    run("phonons_fourier.py", [], OUTPUT_FOLDER_NAME=f"Nanowire Fourier L={length_um:g}um",
        LENGTH=length_um * 1e-6)
    run("phonons_mfp.py", ["-s"], OUTPUT_FOLDER_NAME=f"Nanowire MFP L={length_um:g}um",
        LENGTH=length_um * 1e-6)

# (b-d) square wires, 500 nm long, width 20-100 nm:
for width_nm in range(20, 101, 10):
    size = dict(WIDTH=width_nm * 1e-9, THICKNESS=width_nm * 1e-9, LENGTH=500e-9)
    run("phonons_fourier.py", [], OUTPUT_FOLDER_NAME=f"Nanowire Fourier W={width_nm}nm",
        NUMBER_OF_PARTICLES=300000, **size)
    run("phonons_mfp.py", ["-s"], OUTPUT_FOLDER_NAME=f"Nanowire MFP W={width_nm}nm",
        NUMBER_OF_PARTICLES=10000, **size)
    run("electrons.py", ["-e"], OUTPUT_FOLDER_NAME=f"Nanowire electrons W={width_nm}nm", **size)
