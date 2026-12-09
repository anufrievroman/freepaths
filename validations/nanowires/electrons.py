"""Square Si nanowire at 300 K, n-type, n = 1e19 cm^-3: electrical conductivity and Seebeck coefficient.

Electron mean free path: acoustic-phonon limited 50 nm combined with Brooks-Herring
ionized-impurity scattering. run.py sweeps the width (Fig. 5c,d).
Run alone with: freepaths -e electrons.py
"""

from scipy.constants import electron_volt

OUTPUT_FOLDER_NAME                 = 'Nanowire electrons W=50nm'
NUMBER_OF_PARTICLES                = 20000
T                                  = 300
MEDIA                              = 'Si'
MEDIA_FERMI_LEVEL                  = -27.4e-3 * electron_volt   # n = 1e19 cm^-3

ELECTRON_MFP                       = 50e-9
DOPING_CONCENTRATION               = 1e25                       # m^-3
MEAN_MAPPING_CONSTANT              = None                       # calibrated against the bulk BTE

WIDTH                              = 50e-9
THICKNESS                          = 50e-9
LENGTH                             = 500e-9

TIMESTEP                           = 1e-14
NUMBER_OF_TIMESTEPS                = 2_000_000
NUMBER_OF_VIRTUAL_TIMESTEPS        = 8_000_000
NUMBER_OF_STABILIZATION_TIMEFRAMES = 6
LOW_MEMORY_USAGE                   = True

PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=WIDTH, size_y=0, size_z=THICKNESS,
                           angle_distribution="random", angle=0)]
