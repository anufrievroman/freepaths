"""Holey Si membrane of Lim et al. (2016) at 300 K: phonon thermal conductivity by the Fourier approach.

Same geometry as holey_phonons_mfp.py. run.py sweeps the neck (Fig. 6a).
Run alone with: freepaths holey_phonons_fourier.py
"""

from math import sqrt

OUTPUT_FOLDER_NAME                 = 'Holey phonons Fourier neck=25nm'
NUMBER_OF_PARTICLES                = 50000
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

TIMESTEP                           = 0.2e-12
NUMBER_OF_TIMESTEPS                = 400_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 400_000
NUMBER_OF_TIMEFRAMES               = 10
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = int(WIDTH / 3e-9)
NUMBER_OF_PIXELS_Y                 = int(LENGTH / 3e-9)
GRADIENT_FIT_RANGE                 = (0.0, 1.0)

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
