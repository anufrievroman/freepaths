"""Square wire of the gray medium without internal scattering and with fully diffuse walls (Casimir limit).

Its thermal conductivity is C v Lambda / 3 with the Casimir length Lambda = 1.115 a for the side a of an infinitely long wire,
so the wire is 80 sides long. run.py changes the side.
Run alone with: freepaths gray_wire.py
"""

import sys
sys.path.insert(0, "../../tests")
from gray_material import install
install()

OUTPUT_FOLDER_NAME                 = 'Gray wire'
NUMBER_OF_PARTICLES                = 3000
T                                  = 300
MEDIA                              = 'Gray'
INCLUDE_INTERNAL_SCATTERING        = False

side                               = 50e-9
WIDTH                              = side
THICKNESS                          = side
LENGTH                             = 80 * side

SIDE_WALL_ROUGHNESS                = 1e-6
TOP_ROUGHNESS                      = 1e-6
BOTTOM_ROUGHNESS                   = 1e-6

TIMESTEP                           = side / 17 / 6000
NUMBER_OF_TIMESTEPS                = 800_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 1_600_000
NUMBER_OF_STABILIZATION_TIMEFRAMES = 4
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = 1
NUMBER_OF_PIXELS_Y                 = 40
GRADIENT_FIT_RANGE                 = (0.2, 0.8)

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
