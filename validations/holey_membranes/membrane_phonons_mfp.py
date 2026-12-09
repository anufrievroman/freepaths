"""Reference Si membrane without holes, 100 nm thick, at 300 K: phonon thermal conductivity by MFP sampling.

The 5 x 5 um domain makes the thermal conductivity limited by the thickness only (Fig. 6a, dashed).
Run with: freepaths -s membrane_phonons_mfp.py
"""

OUTPUT_FOLDER_NAME                 = 'Membrane phonons MFP'
NUMBER_OF_PARTICLES                = 2000
T                                  = 300
MEDIA                              = 'Si'

THICKNESS                          = 100e-9
WIDTH                              = 5e-6
LENGTH                             = 5e-6

SIDE_WALL_ROUGHNESS                = 2e-9
TOP_ROUGHNESS                      = 1e-9
BOTTOM_ROUGHNESS                   = 1e-9

TIMESTEP                           = 0.5e-12
NUMBER_OF_TIMESTEPS                = 500_000
MAX_NUMBER_OF_SCATTERING_EVENTS    = 20_000

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="lambert", angle=0)]
