"""Bulk p-type Si at 300 K: hole conductivity and Seebeck coefficient vs Fermi level (Fig. 7, top strip).

Bulk is modeled as a 10 x 10 um cross-section, 500 nm long. Constant 15 nm carrier mean free path.
Run with: freepaths -e bulk_electrons.py
"""

OUTPUT_FOLDER_NAME                 = 'Bulk electrons'
NUMBER_OF_PARTICLES                = 100000
T                                  = 300
MEDIA                              = 'Si'

IS_CARRIER_ELECTRON                = False
ELECTRON_MFP                       = 15e-9
MEAN_MAPPING_CONSTANT              = None   # calibrated against the bulk BTE

WIDTH                              = 10e-6
THICKNESS                          = 10e-6
LENGTH                             = 500e-9

TIMESTEP                           = 1e-14
NUMBER_OF_TIMESTEPS                = 300_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 1_200_000
LOW_MEMORY_USAGE                   = True

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="random", angle=0)]
