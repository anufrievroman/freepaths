"""Bulk Si at 300 K: phonon thermal conductivity by the Fourier approach.

Bulk is modeled as a 10 x 10 um cross-section with specular walls.
run.py sweeps LENGTH from 100 nm to 100 um (Fig. 3a).
Run alone with: freepaths phonons_fourier.py
"""

OUTPUT_FOLDER_NAME                 = 'Bulk Si Fourier L=20um'
NUMBER_OF_PARTICLES                = 5000
T                                  = 300
MEDIA                              = 'Si'

WIDTH                              = 10e-6
THICKNESS                          = 10e-6
LENGTH                             = 20e-6

SIDE_WALL_ROUGHNESS                = 0.001e-9
TOP_ROUGHNESS                      = 0.001e-9
BOTTOM_ROUGHNESS                   = 0.001e-9

# Simulated time grows with the length (linearly up to 20 um, diffusively beyond):
TIMESTEP                           = 2e-12
NUMBER_OF_TIMESTEPS                = max(500_000, int(7.5e6 * max(LENGTH / 20e-6, (LENGTH / 20e-6)**2)))
NUMBER_OF_VIRTUAL_TIMESTEPS        = int(1.5 * NUMBER_OF_TIMESTEPS)
NUMBER_OF_STABILIZATION_TIMEFRAMES = 4
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = 50
NUMBER_OF_PIXELS_Y                 = 50
GRADIENT_FIT_RANGE                 = (0.0, 1.0)

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
