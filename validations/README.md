# Validations

Input files, run scripts and plotting scripts that reproduce the main figures of the FreePATHS paper,
where the simulations are compared with experiments and other simulations.

| Folder | Figure | Content |
|---|---|---|
| `bulk_silicon/` | Fig. 3 | Bulk Si thermal conductivity by the Fourier approach (vs domain length) and by MFP sampling (accumulation) |
| `nanowires/` | Fig. 5 | Si nanowires: thermal conductivity vs length, and thermal conductivity, electrical conductivity and ZT vs width |
| `holey_membranes/` | Figs. 6, 7 | Holey Si membranes: thermal conductivity, electrical conductivity and ZT vs neck size, and the ZT map |

## How to run

Install FreePATHS (`pip install freepaths`), then in each folder:

```bash
python run.py      # runs all simulations of the figure, results go to Results/
python plot.py     # plots the figure from Results/ (in holey_membranes: plot_fig6.py and plot_fig7.py)
```

`run.py` runs the input files of its folder with some parameters replaced (length, width, neck, etc.).
Finished runs are skipped, so `run.py` can be restarted after an interruption.
Each input file can also be run alone, as written in its header, for example `freepaths -s phonons_mfp.py`.

The simulations use the default number of processes (10); add `NUMBER_OF_PROCESSES = ...` to the input files to change it.
The full sets take a long time: the longest runs (the 100 um bulk domain, the nanowire width sweep, the holey membranes)
take many hours each on a desktop computer.

Experimental and reference data, digitized from the cited papers, are in the `data/` folders.
