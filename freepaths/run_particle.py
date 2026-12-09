"""
Module that runs one particle through the structure, from particle source to a cold side.
After the run, we record various parameters of this run into flight object.
"""
from freepaths.config import cf
from freepaths.scattering import internal_scattering, surface_scattering, reinitialization
from freepaths.scattering_types import ScatteringTypes
from freepaths.options import ParticleType, SimulationMode


def run_particle(particle, flight, scatter_stats, segment_stats, thermal_maps, scatter_maps, material, mode):
    """Run one particle through the system and record parameters of this run"""

    # Initialize object that will store scattering types:
    scattering_types = ScatteringTypes()

    # Run the particle step-by-step:
    for step_number in range(cf.number_of_timesteps):

        # If the particle reached a cold side, record it and break the loop:
        if particle.has_crossed_cold_side:
            if not cf.low_memory_usage:
                flight.add_point_to_path()
            flight.save_free_paths()
            flight.finish(step_number, cf.timestep, reached_cold_side=True)
            break

        # If the particle reached a hot side, record it and break the loop:
        if particle.has_crossed_hot_side and not cf.rethermalization_on_hot_sides:
            if not cf.low_memory_usage:
                flight.add_point_to_path()
            flight.save_free_paths()
            break

        # Check if different scattering events happened during current time step:
        if cf.include_internal_scattering:
            internal_scattering(particle, flight, scattering_types)
        surface_scattering(particle, scattering_types)
        reinitialized = False
        if cf.rethermalization_on_hot_sides:
            reinitialized = reinitialization(particle, scattering_types)
            if reinitialized:
                flight.reset_travel_time()

        # If any scattering has occurred, record it:
        if scattering_types.is_scattered:
            if not cf.low_memory_usage:
                flight.add_point_to_path()
            scatter_stats.save_scattering_events(particle.y, scattering_types)
            if mode is SimulationMode.PHONON_MFP_SAMPLING:
                flight.record_boundary_events(scattering_types)
            if cf.output_scattering_map:
                scatter_maps.add_scattering_to_map(particle, scattering_types)

        # Otherwise, record only if animation is requested:
        else:
            if cf.output_path_animation:
                flight.add_point_to_path()

        # If diffuse scattering has occurred, reset particle free path:
        if scattering_types.is_diffuse or scattering_types.is_internal:
            flight.record_scattering_channel(scattering_types.is_internal, scattering_types.is_diffuse)
            # An internal event is noticed on the timestep after its drawn time, so the free path ends at that time:
            if scattering_types.is_internal:
                flight.end_free_path_at(particle.time_of_internal_scattering)
            flight.save_free_paths()
            flight.restart()
            # The hot side absorbs a returning phonon and emits a new one with a new mode
            # (in MFP sampling, phonons keep their mode):
            if (reinitialized
                    and particle.type is ParticleType.PHONON
                    and mode is SimulationMode.PHONON_TRACING):
                particle.assign_frequency(material)
            # Inelastic internal events redraw the mode, elastic ones keep it (direction is already random),
            # and Normal ones redraw the mode and a drift-biased direction:
            elif (scattering_types.is_internal
                    and particle.type is ParticleType.PHONON
                    and mode is SimulationMode.PHONON_TRACING):
                event = particle.classify_internal_event(material)
                if event == "normal":
                    drift_field = getattr(material, "drift_field", None)
                    drift = drift_field.velocity_at(particle.x, particle.y) if drift_field else (0.0, 0.0, 0.0)
                    particle.drift_scatter(material, drift)
                elif event == "inelastic":
                    particle.rethermalize(material)
            particle.assign_internal_scattering_time(material)
            if cf.is_two_dimensional_material:
                particle.phi = 0.0

            # In MFP sampling mode, we finish the simulation when enough paths are sampled:
            if (mode is SimulationMode.PHONON_MFP_SAMPLING
                    and cf.max_number_of_scattering_events is not None
                    and flight._mfp_count >= cf.max_number_of_scattering_events):
                flight.finish(step_number, cf.timestep)
                break

        # If hole scattering has occurred, record it:
        if scattering_types.is_diffuse_on_hole:
            flight.save_hole_diff_scattering_angle(particle.theta)
        if scattering_types.is_specular_on_hole:
            flight.save_hole_spec_scattering_angle(particle.theta)

        flight.add_step(cf.timestep)

        # Record presence of the particle at this timestep and move on:
        if thermal_maps is not None:
            thermal_maps.add_energy_to_maps(particle, step_number, material)
        segment_stats.record_time_in_segment(particle.y)
        scattering_types.reset()
        particle.move()

