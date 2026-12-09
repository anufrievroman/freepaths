"""Bulk Si at 300 K: cumulative phonon thermal conductivity by MFP sampling (Fig. 3b).

Bulk is modeled as a 100 um cube with specular walls.
Run with: freepaths -s phonons_mfp.py
"""

OUTPUT_FOLDER_NAME                 = 'Bulk Si MFP sampling'
NUMBER_OF_PARTICLES                = 600
T                                  = 300
MEDIA                              = 'Si'

WIDTH                              = 100e-6
THICKNESS                          = 100e-6
LENGTH                             = 100e-6

SIDE_WALL_ROUGHNESS                = 0.001e-9
TOP_ROUGHNESS                      = 0.001e-9
BOTTOM_ROUGHNESS                   = 0.001e-9

TIMESTEP                           = 1e-12
NUMBER_OF_TIMESTEPS                = 40_000_000
LOW_MEMORY_USAGE                   = True

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="random", angle=0)]
