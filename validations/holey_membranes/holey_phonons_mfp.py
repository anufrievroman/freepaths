"""Holey Si membrane of Lim et al. (2016) at 300 K: phonon thermal conductivity by MFP sampling.

100 nm thick membrane with a hexagonal lattice of circular holes, 60 nm pitch.
The domain is 4 periods wide and 4 hole rows long, hot and cold sides cut through a hole row.
run.py sweeps the neck (Figs. 6a and 7). A neck of 60 nm means no holes.
Run alone with: freepaths -s holey_phonons_mfp.py
"""

from math import sqrt

OUTPUT_FOLDER_NAME                 = 'Holey phonons MFP neck=25nm'
NUMBER_OF_PARTICLES                = 500
T                                  = 300
MEDIA                              = 'Si'

neck                               = 25e-9
period                             = 60e-9
THICKNESS                          = 100e-9
WIDTH                              = 4 * period
LENGTH                             = 4 * period * sqrt(3) / 2
HOLES = [CircularHole(x=x * period, y=row * period * sqrt(3) / 2, diameter=period - neck)
         for row in range(5)
         for x in ([-2, -1, 0, 1, 2] if row % 2 == 0 else [-1.5, -0.5, 0.5, 1.5])
         if neck < period]

SIDE_WALL_ROUGHNESS                = 2e-9
HOLE_ROUGHNESS                     = 2e-9
TOP_ROUGHNESS                      = 1e-9
BOTTOM_ROUGHNESS                   = 1e-9

TIMESTEP                           = 0.5e-12
NUMBER_OF_TIMESTEPS                = 500_000

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="random", angle=0)]
