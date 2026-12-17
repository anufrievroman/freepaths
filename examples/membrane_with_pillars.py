"""Config file to simulate a membrane with pillars"""

# General parameters:
OUTPUT_FOLDER_NAME             = 'Membrane with pillars'
NUMBER_OF_PARTICLES            = 1020
T                              = 300

# Simulation time parameters:
TIMESTEP                       = 1.0e-13
NUMBER_OF_TIMESTEPS            = 500000
NUMBER_OF_VIRTUAL_TIMESTEPS    = NUMBER_OF_TIMESTEPS*4
NUMBER_OF_STABILIZATION_TIMEFRAMES = 5
NUMBER_OF_TIMEFRAMES = 8

# Multiprocessing
NUMBER_OF_PROCESSES = 15

# System dimensions [m]:
THICKNESS                      = 150e-9
WIDTH                          = 900e-9
LENGTH                         = 1200e-9

# Map & profiles parameters:
pixel_size = 30e-9
NUMBER_OF_PIXELS_X             = int(WIDTH / pixel_size)
NUMBER_OF_PIXELS_Y             = int(LENGTH / pixel_size)
IGNORE_FAULTY_PARTICLES        = False

# Material parameters:
MEDIA                          = 'Si'

# Internal scattering:
INCLUDE_INTERNAL_SCATTERING    = True

# Particle source:
PARTICLE_SOURCES               = [Source(x=0, y=0, z=0, size_x=WIDTH,  size_y=0, size_z=THICKNESS, angle_distribution="random", angle=0)]

# Roughness [m]:
SIDE_WALL_ROUGHNESS            = 2e-9
HOLE_ROUGHNESS                 = 2e-9
PILLAR_ROUGHNESS               = 2e-9
PILLAR_TOP_ROUGHNESS           = 0.2e-9
TOP_ROUGHNESS                  = 0.2e-9
BOTTOM_ROUGHNESS               = 0.2e-9

# Lattice of pillars with inclined walls:
PILLARS = []
period = 300e-9
for row in range(3):
    for column in range(3):
        x = - 2 * period / 2 + column * period
        y = (row + 1) * period
        PILLARS.append(CircularPillar(x=x, y=y, diameter=150e-9, height=200e-9, wall_angle=np.radians(80)))
