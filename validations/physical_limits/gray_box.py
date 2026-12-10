"""Gray medium in a box: one group velocity v = 6000 m/s and one relaxation time tau = 10 ps for all phonons.

Its bulk thermal conductivity is exactly C v^2 tau / 3, and its mean free path is 60 nm.
With specular walls the box behaves as bulk. run.py also changes the thickness, the walls and the internal scattering.
Run alone with: freepaths gray_box.py
"""

import sys
sys.path.insert(0, "../../tests")
from gray_material import install
install()

OUTPUT_FOLDER_NAME                 = 'Gray box'
NUMBER_OF_PARTICLES                = 6000
T                                  = 300
MEDIA                              = 'Gray'
INCLUDE_INTERNAL_SCATTERING        = True

WIDTH                              = 300e-9
THICKNESS                          = 300e-9
LENGTH                             = 2400e-9

SIDE_WALL_ROUGHNESS                = 0.0
TOP_ROUGHNESS                      = 0.0
BOTTOM_ROUGHNESS                   = 0.0

TIMESTEP                           = 0.5e-12
NUMBER_OF_TIMESTEPS                = 800_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 1_600_000
NUMBER_OF_STABILIZATION_TIMEFRAMES = 4
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = 1
NUMBER_OF_PIXELS_Y                 = 40
GRADIENT_FIT_RANGE                 = (0.2, 0.8)

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
