"""Module that provides particle flight characteristics"""

from freepaths.config import cf
from freepaths.scattering_types import Scattering


# Boundary categories of the specularity statistics, in the order of their arrays and output rows:
BOUNDARY_CATEGORIES = ('Side walls', 'Top and bottom walls', 'Hole walls', 'Pillar walls', 'Interfaces')


class Path:
    """Particle path coordinates"""

    def __init__(self, x_init, y_init, z_init):
        """Initialize a path"""
        self.x = [x_init]
        self.y = [y_init]
        self.z = [z_init]

    def add_point(self, x_new, y_new, z_new):
        """Add a point to the particle path"""
        self.x.append(x_new)
        self.y.append(y_new)
        self.z.append(z_new)

    @property
    def number_of_path_points(self):
        """Calculate number of points in the path"""
        return len(self.x)


class Flight:
    """Particle flight characteristics"""

    def __init__(self, particle):
        """Initialize a particle flight"""
        self.particle = particle
        self.initial_frequency = self.particle.f
        self.initial_theta = self.particle.theta
        self.path = Path(self.particle.x, self.particle.y, self.particle.z)
        self.exit_theta = 0.0
        self.exit_frequency = 0.0
        self.free_path = 0.0
        self.travel_time = 0.0
        self.time_since_previous_scattering = 0.0
        self.free_paths = []
        self._mfp_sum = 0.0
        self._mfp_count = 0
        # Internal and boundary events that end a free path (MFP sampling):
        self._internal_count = 0
        self._boundary_count = 0
        # Specular and diffuse events of this particle per boundary category (MFP sampling):
        self.boundary_events = [0] * (2 * len(BOUNDARY_CATEGORIES))
        self.hole_diff_scattering_angles = []
        self.hole_spec_scattering_angles = []
        self.thermal_conductivity = 0.0

    @property
    def mean_free_path(self):
        """Mean value of all free flights"""
        return self._mfp_sum / self._mfp_count if self._mfp_count else 0

    @property
    def internal_scattering_rate(self):
        """Internal scattering rate [1/s], the number of internal events over the flight time"""
        if self._mfp_sum <= 0:
            return 0.0
        return self.particle.speed * self._internal_count / self._mfp_sum

    @property
    def boundary_scattering_rate(self):
        """Boundary scattering rate [1/s], the number of diffuse boundary events over the flight time"""
        if self._mfp_sum <= 0:
            return 0.0
        return self.particle.speed * self._boundary_count / self._mfp_sum

    @property
    def mean_free_path_sem(self):
        """Standard error of the mean free path, assuming exponentially distributed free paths"""
        if self._mfp_count < 1:
            return 0.0
        return self.mean_free_path / (self._mfp_count ** 0.5)

    def add_point_to_path(self):
        """Add a scattering point to the path"""
        self.path.add_point(self.particle.x, self.particle.y, self.particle.z)

    def end_free_path_at(self, time):
        """End the current free path at the given time since the previous scattering, if that time has passed"""
        overshoot = self.time_since_previous_scattering - time
        if overshoot > 0:
            self.free_path -= self.particle.speed * overshoot

    def save_free_paths(self):
        """Save current free path to the list of free paths"""
        self._mfp_sum += self.free_path
        self._mfp_count += 1
        if not cf.low_memory_usage:
            self.free_paths.append(self.free_path)

    def record_boundary_events(self, scattering_types):
        """Tally this timestep's boundary events by category and by specularity."""
        categories = (scattering_types.walls, scattering_types.top_bottom,
                      scattering_types.holes, scattering_types.pillars,
                      scattering_types.interfaces)
        for index, scattering in enumerate(categories):
            if scattering is Scattering.SPECULAR:
                self.boundary_events[2 * index] += 1
            elif scattering is Scattering.DIFFUSE:
                self.boundary_events[2 * index + 1] += 1

    def record_scattering_channel(self, is_internal, is_boundary):
        """Count the channel of a diffuse event that ends a free path"""
        if is_internal:
            self._internal_count += 1
        if is_boundary:
            self._boundary_count += 1

    def save_hole_diff_scattering_angle(self, angle):
        """Save angle of diffuse scattering from the hole"""
        self.hole_diff_scattering_angles.append(angle)

    def save_hole_spec_scattering_angle(self, angle):
        """Save angle of specular scattering from the hole"""
        self.hole_spec_scattering_angles.append(angle)

    def restart(self):
        """Restart the flight after a scattering event"""
        self.time_since_previous_scattering = 0.0
        self.free_path = 0.0

    def finish(self, step, timestep, reached_cold_side=False):
        """Finish the flight and record the final state, and the travel time if the particle reached the cold side"""
        self.exit_theta = self.particle.theta
        self.exit_frequency = self.particle.f
        if reached_cold_side:
            self.travel_time = step * timestep

    def add_step(self, timestep):
        """Increase parameters of the flight by length of one step"""
        step_length = self.particle.speed * timestep
        self.free_path += step_length
        self.time_since_previous_scattering += timestep

    def reset_travel_time(self):
        """Reset the travel time of a particle"""
        self.travel_time = 0.0
