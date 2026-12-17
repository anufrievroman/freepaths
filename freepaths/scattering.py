"""
Module that checks for scattering on the boundaries of the structure.
Each function determines whether the scattering happens and calls the scattering on the corresponding primitive.
"""

from math import sqrt

from freepaths.config import cf
from freepaths.hole_grid import HoleGrid
from freepaths.move import move
from freepaths.scattering_primitives import *
from freepaths.options import ParticleType
from freepaths.scattering_types import Scattering, ScatteringTypes


def internal_scattering(pt, flight, scattering_types):
    """Check if the time passed since previous diffuse scattering event reached
    the time until an internal scattering event, and if yes, scatters randomly"""
    if flight.time_since_previous_scattering >= pt.time_of_internal_scattering:
        scattering_types.internal = random_scattering(pt)


def reinitialization(pt, scattering_types):
    """Re-emit the particle diffusely when it comes back to a hot side, and return True if it did"""
    x, y, _ = move(pt, cf.timestep)

    if cf.hot_side_position_bottom and y < 0:
        scattering_types.hot_side = horizontal_surface_up_scattering(pt, cf.side_wall_roughness, is_diffuse=True)
        return True

    if cf.hot_side_position_top and y > cf.length:
        scattering_types.hot_side = horizontal_surface_down_scattering(pt, cf.side_wall_roughness, is_diffuse=True)
        return True

    if cf.hot_side_position_right and x > cf.width / 2:
        scattering_types.hot_side = vertical_surface_left_scattering(pt, cf.side_wall_roughness, cf, is_diffuse=True)
        return True

    if cf.hot_side_position_left and x < -cf.width / 2:
        scattering_types.hot_side = vertical_surface_right_scattering(pt, cf.side_wall_roughness, cf, is_diffuse=True)
        return True

    return False


def scattering_on_right_sidewall(pt, scattering_types, x, y, z, depletion=0.0):
    """Scatter particle if it reached right side wall (inset by the carrier dead layer)"""
    if x > cf.width / 2 - depletion:
        scattering_types.walls = vertical_surface_left_scattering(pt, cf.side_wall_roughness, cf)


def scattering_on_left_sidewall(pt, scattering_types, x, y, z, depletion=0.0):
    """Scatter particle if it reached left side wall (inset by the carrier dead layer)"""
    if x < -cf.width / 2 + depletion:
        scattering_types.walls = vertical_surface_right_scattering(pt, cf.side_wall_roughness, cf)


def scattering_on_top_sidewall(pt, scattering_types, x, y, z):
    """Check if the particle hits top side wall and output new vector"""
    if y > cf.length:
        scattering_types.walls = horizontal_surface_down_scattering(pt, cf.side_wall_roughness)


def scattering_on_bottom_sidewall(pt, scattering_types, x, y, z):
    """Check if the particle hits bottom side wall and output new vector"""
    if y < 0.0:
        scattering_types.walls = horizontal_surface_up_scattering(pt, cf.side_wall_roughness)


def floor_scattering(pt, scattering_types, x, y, z, depletion=0.0):
    """Check if the particle hits the floor surface (inset by the carrier dead layer)"""
    if z < -cf.thickness / 2 + depletion:
        scattering_types.top_bottom = in_plane_surface_scattering(pt, cf.bottom_roughness)


def ceiling_scattering(pt, scattering_types, x, y, z, depletion=0.0):
    """Check if the particle hits the ceiling surface (inset by the carrier dead layer) or the top of a pillar"""
    if z <= cf.thickness / 2 - depletion:
        return
    if cf.pillars:
        for pillar in cf.pillars:
            distance_from_pillar_center = sqrt(
                (x - pillar.x0) ** 2 + (y - pillar.y0) ** 2
            )
            is_under_pillar = distance_from_pillar_center < pillar.diameter / 2
            if is_under_pillar:
                if z > pillar.height + cf.thickness / 2:
                    scattering_types.top_bottom = in_plane_surface_scattering(pt, cf.pillar_top_roughness)
                return
        # Regular scattering if particle is not under any of the pillars:
        if pt.z < cf.thickness / 2:
            scattering_types.top_bottom = in_plane_surface_scattering(pt, cf.top_roughness)

    else:
        scattering_types.top_bottom = in_plane_surface_scattering(pt, cf.top_roughness)


# Grid of the holes, created at the first step and whenever the holes or the depletion width change:
_hole_grid = HoleGrid([])


def holes_near(x, y, depletion):
    """Holes that may contain the point (x, y), in the order of the input file"""
    global _hole_grid
    if _hole_grid.holes is not cf.holes or _hole_grid.depletion != depletion:
        _hole_grid = HoleGrid(cf.holes, depletion)
    return _hole_grid.holes_near(x, y)


# A new direction can cross a boundary that was checked with the old one, so the boundaries
# are checked again after each scattering, up to this many passes:
MAX_SCATTERING_PASSES = 4


def surface_scattering(pt, scattering_types):
    """Check for a surface scattering on this step, until the step with the final direction is clear"""
    direction = (pt.theta, pt.phi)
    _surface_scattering_pass(pt, scattering_types)

    for _ in range(MAX_SCATTERING_PASSES - 1):
        if (pt.theta, pt.phi) == direction:
            break
        direction = (pt.theta, pt.phi)
        this_pass = ScatteringTypes()
        # An interface already met on this step is not met again, since a transmitted particle still crosses it:
        _surface_scattering_pass(pt, this_pass, check_interfaces=scattering_types.interfaces is None)
        for name, value in vars(this_pass).items():
            # A diffuse event ends the free path, so a specular one on the same step does not replace it:
            if value is not None and getattr(scattering_types, name) is not Scattering.DIFFUSE:
                setattr(scattering_types, name, value)

    # Correct angle if it became more than 180 degrees:
    pt.correct_angle()


def _surface_scattering_pass(pt, scattering_types, check_interfaces=True):
    """Check every boundary once against the step with the current direction"""

    # Preliminary move to see if particle would cross something:
    x, y, z = move(pt, cf.timestep)

    # Carriers are excluded from the surface depletion layer:
    depletion = cf.depletion_width if pt.type is ParticleType.ELECTRON else 0.0

    # Scattering on top and bottom surfaces:
    ceiling_scattering(pt, scattering_types, x, y, z, depletion)
    floor_scattering(pt, scattering_types, x, y, z, depletion)

    # Scattering on sidewalls (the y-ends are hot/cold contacts, so they are not depleted):
    if cf.include_right_sidewall:
        scattering_on_right_sidewall(pt, scattering_types, x, y, z, depletion)
    if cf.include_left_sidewall:
        scattering_on_left_sidewall(pt, scattering_types, x, y, z, depletion)
    if cf.include_top_sidewall:
        scattering_on_top_sidewall(pt, scattering_types, x, y, z)
    if cf.include_bottom_sidewall:
        scattering_on_bottom_sidewall(pt, scattering_types, x, y, z)

    # Scattering on holes (hole boundary inflated by the dead layer for carriers):
    if cf.holes:
        # Check only the holes near the particle:
        for hole in holes_near(x, y, depletion):
            if hole.is_inside_depleted(x, y, z, cf, depletion):
                hole.scatter(pt, scattering_types, x, y, z, cf)

            # If there was any scattering, then no need to check rest of the holes:
            if scattering_types.holes is not None:
                break

    # Check for each pillar:
    if cf.pillars:
        for pillar in cf.pillars:
            pillar.check_if_scattering(pt, scattering_types, x, y, z, cf)

            # If there was any scattering, then no need to check other pillars:
            if scattering_types.pillars is not None:
                break

    # Scattering on interfaces (thin layers):
    if cf.interfaces and check_interfaces:
        for interface in cf.interfaces:
            if interface.is_crossed(pt, x, y, z):
                interface.scatter(pt, cf, scattering_types)

            # If there was any scattering, then no need to check other interfaces:
            if scattering_types.interfaces is not None:
                break
