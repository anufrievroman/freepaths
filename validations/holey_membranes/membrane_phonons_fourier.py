"""Reference Si membrane without holes, 100 nm thick, at 300 K: phonon thermal conductivity by the Fourier approach.

5 x 5 um domain (Fig. 6a, dashed).
Run with: freepaths membrane_phonons_fourier.py
"""

OUTPUT_FOLDER_NAME                 = 'Membrane phonons Fourier'
NUMBER_OF_PARTICLES                = 10000
T                                  = 300
MEDIA                              = 'Si'

THICKNESS                          = 100e-9
WIDTH                              = 5e-6
LENGTH                             = 5e-6

SIDE_WALL_ROUGHNESS                = 2e-9
TOP_ROUGHNESS                      = 1e-9
BOTTOM_ROUGHNESS                   = 1e-9

TIMESTEP                           = 2e-12
NUMBER_OF_TIMESTEPS                = 400_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 400_000
NUMBER_OF_TIMEFRAMES               = 10
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = 100
NUMBER_OF_PIXELS_Y                 = 100
GRADIENT_FIT_RANGE                 = (0.0, 1.0)

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
