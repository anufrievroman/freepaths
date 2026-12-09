"""Runs all simulations of Fig. 3 (bulk Si at 300 K). Results go to Results/.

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


# (a) Fourier approach vs domain length:
for length_um in [0.1, 0.2, 0.3, 0.5, 1, 2, 5, 10, 20, 50, 100]:
    run("phonons_fourier.py", [], OUTPUT_FOLDER_NAME=f"Bulk Si Fourier L={length_um:g}um",
        LENGTH=length_um * 1e-6)

# (b) MFP sampling:
run("phonons_mfp.py", ["-s"], OUTPUT_FOLDER_NAME="Bulk Si MFP sampling")
