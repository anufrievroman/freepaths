"""Reference Si membrane without holes, 100 nm thick, at 300 K: hole (p-type) conductivity and Seebeck coefficient.

5 x 5 um domain, same carrier model as holey_electrons.py (Fig. 6b,c, dashed).
Run with: freepaths -e membrane_electrons.py
"""

from scipy.constants import electron_volt

OUTPUT_FOLDER_NAME                 = 'Membrane electrons'
NUMBER_OF_PARTICLES                = 10000
T                                  = 300
MEDIA                              = 'Si'
MEDIA_FERMI_LEVEL                  = -87e-3 * electron_volt

IS_CARRIER_ELECTRON                = False
ELECTRON_MFP                       = 15e-9
ENERGY_UPPER_BOUND                 = 160e-3
MEAN_MAPPING_CONSTANT              = None   # calibrated against the bulk BTE

THICKNESS                          = 100e-9
WIDTH                              = 5e-6
LENGTH                             = 5e-6

TIMESTEP                           = 1e-14
NUMBER_OF_TIMESTEPS                = 9_000_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 36_000_000
NUMBER_OF_STABILIZATION_TIMEFRAMES = 6
LOW_MEMORY_USAGE                   = True

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="random", angle=0)]
