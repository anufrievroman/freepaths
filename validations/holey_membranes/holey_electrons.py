"""Holey Si membrane of Lim et al. (2016) at 300 K: hole (p-type) conductivity and Seebeck coefficient.

Same geometry as holey_phonons_mfp.py. Constant 15 nm carrier mean free path.
The Fermi level reproduces the Seebeck coefficient of Lim's low-doped sample.
MEAN_MAPPING_CONSTANT comes from the same domain without holes (run.py computes it first).
SURFACE_POTENTIAL > 0 adds a surface depletion layer (Fig. 6b).
run.py sweeps the neck (Fig. 6b,c), and with ENERGY_UPPER_BOUND = 350 meV the Fermi level range of Fig. 7.
Run alone with: freepaths -e holey_electrons.py
"""

from math import sqrt
from scipy.constants import electron_volt

OUTPUT_FOLDER_NAME                 = 'Holey electrons neck=25nm'
NUMBER_OF_PARTICLES                = 30000
T                                  = 300
MEDIA                              = 'Si'
MEDIA_FERMI_LEVEL                  = -87e-3 * electron_volt

IS_CARRIER_ELECTRON                = False
ELECTRON_MFP                       = 15e-9
ENERGY_UPPER_BOUND                 = 160e-3
MEAN_MAPPING_CONSTANT              = 4.79e-14
DEPLETION_DOPING                   = 3.1e24      # m^-3, Lim's low-doped sample
SURFACE_POTENTIAL                  = 0.0         # eV

neck                               = 25e-9
period                             = 60e-9
THICKNESS                          = 100e-9
WIDTH                              = 4 * period
LENGTH                             = 4 * period * sqrt(3) / 2
HOLES = [CircularHole(x=x * period, y=row * period * sqrt(3) / 2, diameter=period - neck)
         for row in range(5)
         for x in ([-2, -1, 0, 1, 2] if row % 2 == 0 else [-1.5, -0.5, 0.5, 1.5])
         if neck < period]

TIMESTEP                           = 1e-14
NUMBER_OF_TIMESTEPS                = 300_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 1_200_000
NUMBER_OF_STABILIZATION_TIMEFRAMES = 6
LOW_MEMORY_USAGE                   = True

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="random", angle=0)]
