"""Si nanowire at 300 K: phonon thermal conductivity by the Fourier approach.

run.py sweeps the length of the 155 x 145 nm wire of Anufriev et al. (Fig. 5a)
and the width of 500 nm long square wires (Fig. 5b).
Run alone with: freepaths phonons_fourier.py
"""

OUTPUT_FOLDER_NAME                 = 'Nanowire Fourier L=2um'
NUMBER_OF_PARTICLES                = 60000
T                                  = 300
MEDIA                              = 'Si'

WIDTH                              = 155e-9
THICKNESS                          = 145e-9
LENGTH                             = 2e-6

SIDE_WALL_ROUGHNESS                = 1e-9
TOP_ROUGHNESS                      = 0.3e-9
BOTTOM_ROUGHNESS                   = 0.3e-9

# Simulated time grows with the length:
TIMESTEP                           = 2e-12
NUMBER_OF_TIMESTEPS                = max(500_000, int(7.5e6 * LENGTH / 20e-6))
NUMBER_OF_VIRTUAL_TIMESTEPS        = int(1.5 * NUMBER_OF_TIMESTEPS)
NUMBER_OF_STABILIZATION_TIMEFRAMES = 4
NUMBER_OF_TIMEFRAMES               = 12
LOW_MEMORY_USAGE                   = True

NUMBER_OF_PIXELS_X                 = max(1, int(100 * WIDTH / LENGTH))
NUMBER_OF_PIXELS_Y                 = 100
GRADIENT_FIT_RANGE                 = (0.0, 1.0)

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
