"""Default config file"""

import numpy as np
from scipy.constants import k, electron_volt
from freepaths.sources import Source


# General parameters:
OUTPUT_FOLDER_NAME               = "Si nanowire at 300 K"
NUMBER_OF_PARTICLES              = 10000
NUMBER_OF_NODES                  = 400
T                                = 300
OUTPUT_SCATTERING_MAP            = False
OUTPUT_TRAJECTORIES_OF_FIRST     = 20
OUTPUT_STRUCTURE_COLOR           = "#F0F0F0"
NUMBER_OF_LENGTH_SEGMENTS        = 10
LOW_MEMORY_USAGE                 = False

# Time parameters:
TIMESTEP                         = 2e-12
NUMBER_OF_TIMESTEPS              = 200000
NUMBER_OF_VIRTUAL_TIMESTEPS      = NUMBER_OF_TIMESTEPS * 3
NUMBER_OF_TIMEFRAMES             = 8
NUMBER_OF_STABILIZATION_TIMEFRAMES = 5

# Electron parameters [eV]:
IS_CARRIER_ELECTRON              = True
ENERGY_UPPER_BOUND               = 350e-3
ENERGY_LOWER_BOUND               = 0
ENERGY_STEP                      = 5e-3

ELECTRON_MFP                     = 10e-9  # [m] acoustic-phonon-limited carrier MFP
DOPING_CONCENTRATION             = 0.0    # [m^-3] ionized dopants: Brooks-Herring carrier scattering and phonon-carrier scattering (Si)
SURFACE_POTENTIAL                = 0.0    # [eV] surface band bending for the carrier depletion layer (0 = off)
DEPLETION_DOPING                 = 0.0    # [m^-3] doping for the depletion width only (0 = use DOPING_CONCENTRATION)
MEAN_MAPPING_CONSTANT            = None   # [m^2] None = calibrate against the BTE of this simulation

FERMI_LEVEL_LOWER_BOUND          = -0.2   # [eV] range of the Fermi level sweep
FERMI_LEVEL_UPPER_BOUND          =  0.1   # [eV]

# Animation:
OUTPUT_PATH_ANIMATION            = False
OUTPUT_ANIMATION_FPS             = 24

# Map & profiles parameters:
NUMBER_OF_PIXELS_X               = 7
NUMBER_OF_PIXELS_Y               = 67
IGNORE_FAULTY_PARTICLES          = False
GRADIENT_FIT_RANGE               = (0.1, 0.9)
TEMPERATURE_PROFILE_X_RANGE      = (0.0, 1.0)

# Material parameters:
MEDIA                            = "Si"
MEDIA_FERMI_LEVEL                = None

# Internal scattering:
INCLUDE_INTERNAL_SCATTERING      = True

# Phonon hydrodynamic transport:
PHONON_HYDRODYNAMIC              = False
NUMBER_OF_HYDRODYNAMIC_PRERUNS   = 5
HYDRODYNAMIC_PRERUNS_WEIGHT      = 0.8
NUMBER_OF_HYDRODYNAMIC_PRERUN_PARTICLES = None
HYDRODYNAMIC_NORMAL_RESISTIVE    = False  # Normal events redraw the direction randomly, for comparison
ISOTOPE_C13_CONCENTRATION        = 0.0

MAX_NUMBER_OF_SCATTERING_EVENTS  = 1000

# Grain boundary scattering (polycrystalline materials):
GRAIN_SIZE                       = None
GRAIN_SIZE_STD                   = 0.0
GRAIN_ROUGHNESS                  = 1e-9

# System dimensions [m]:
THICKNESS                        = 150e-9
WIDTH                            = 200e-9
LENGTH                           = 2000e-9
IS_TWO_DIMENSIONAL_MATERIAL      = False
INCLUDE_RIGHT_SIDEWALL           = True
INCLUDE_LEFT_SIDEWALL            = True
INCLUDE_TOP_SIDEWALL             = False
INCLUDE_BOTTOM_SIDEWALL          = False

# Hot and cold sides [m]:
COLD_SIDE_POSITION_TOP           = True
COLD_SIDE_POSITION_BOTTOM        = False
COLD_SIDE_POSITION_RIGHT         = False
COLD_SIDE_POSITION_LEFT          = False
HOT_SIDE_POSITION_TOP            = False
HOT_SIDE_POSITION_BOTTOM         = True
HOT_SIDE_POSITION_RIGHT          = False
HOT_SIDE_POSITION_LEFT           = False
RETHERMALIZATION_ON_HOT_SIDES    = True

# Particle source:
PARTICLE_SOURCES = [Source(x=0, y=0, z=0, size_x=0,  size_y=0, size_z=0, angle_distribution="random", angle=0)]

# Roughness [m]:
SIDE_WALL_ROUGHNESS              = 2e-9
HOLE_ROUGHNESS                   = 2e-9
PILLAR_ROUGHNESS                 = 2e-9
TOP_ROUGHNESS                    = 0.2e-9
BOTTOM_ROUGHNESS                 = 0.2e-9
PILLAR_TOP_ROUGHNESS             = 0.2e-9
INTERFACE_ROUGHNESS              = 0.2e-9
LEGACY_LAMBERT_SCATTERING        = True   # True = diffuse directions follow cos(a); False = (1 - p(a))*cos(a), with p the specularity

# Holes and pillars:
HOLES                            = []
PILLARS                          = []
INTERFACES                       = []

# Multiprocessing:
NUMBER_OF_PROCESSES              = 10
