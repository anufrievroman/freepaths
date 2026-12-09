"""Square Si duct without internal scattering, with fully diffuse walls and absorbing ends (Clausing transmission).

The fraction of phonons that reach the cold end depends only on the ratio of the length to the side.
run.py changes the length.
Run alone with: freepaths duct.py
"""

OUTPUT_FOLDER_NAME                 = 'Duct'
NUMBER_OF_PARTICLES                = 20000
T                                  = 300
MEDIA                              = 'Si'
INCLUDE_INTERNAL_SCATTERING        = False
RETHERMALIZATION_ON_HOT_SIDES      = False

WIDTH                              = 100e-9
THICKNESS                          = 100e-9
LENGTH                             = 200e-9

SIDE_WALL_ROUGHNESS                = 1e-6
TOP_ROUGHNESS                      = 1e-6
BOTTOM_ROUGHNESS                   = 1e-6

TIMESTEP                           = 0.25e-12
NUMBER_OF_TIMESTEPS                = 1_200_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 1_200_000
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = 1
NUMBER_OF_PIXELS_Y                 = 10

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
