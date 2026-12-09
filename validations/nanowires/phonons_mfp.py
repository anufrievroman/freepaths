"""Si nanowire at 300 K: phonon thermal conductivity by MFP sampling.

run.py sweeps the length of the 155 x 145 nm wire of Anufriev et al. (Fig. 5a)
and the width of 500 nm long square wires (Fig. 5b).
Run alone with: freepaths -s phonons_mfp.py
"""

OUTPUT_FOLDER_NAME                 = 'Nanowire MFP L=2um'
NUMBER_OF_PARTICLES                = 5000
T                                  = 300
MEDIA                              = 'Si'

WIDTH                              = 155e-9
THICKNESS                          = 145e-9
LENGTH                             = 2e-6

SIDE_WALL_ROUGHNESS                = 1e-9
TOP_ROUGHNESS                      = 0.3e-9
BOTTOM_ROUGHNESS                   = 0.3e-9

TIMESTEP                           = 2e-12
NUMBER_OF_TIMESTEPS                = 6_000_000
MAX_NUMBER_OF_SCATTERING_EVENTS    = 20_000
LOW_MEMORY_USAGE                   = True

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
