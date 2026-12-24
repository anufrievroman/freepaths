"""Module that provides scattering functions for transmission through thin layers of other materials"""

from math import pi, cos, sin, acos
from numpy import sign
from random import random

from freepaths.scattering_types import Scattering
from freepaths.scattering_primitives import specularity, no_new_scattering, diffuse_angles


def vertical_surface_left_scattering_2T(pt, roughness, cf, is_diffuse=False):
    """Transmission through a thin layer (two interfaces) towards the left"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*sin(abs(pt.theta)))
    p = specularity(a, roughness, pt)

    # Specular transmission: the phonon is refracted on the way into the layer and refracted
    # back on the way out, so it leaves in its original direction:
    if random() < p and (not is_diffuse):
        return Scattering.SPECULAR

    # Diffuse scattering:
    else:

        # Redrawn if the new direction would immediately leave the domain
        # (near an edge with the ceiling or floor). The event is diffuse whatever the draw:
        for attempt in range(10):
            pt.theta, pt.phi = diffuse_angles(pt, roughness, -pi/2, is_emission=is_diffuse)
            if no_new_scattering(pt, cf):
                break
        return Scattering.DIFFUSE


def vertical_surface_right_scattering_2T(pt, roughness, cf, is_diffuse=False):
    """Transmission through a thin layer (two interfaces) towards the right"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*sin(abs(pt.theta)))
    p = specularity(a, roughness, pt)

    # Specular transmission: the phonon is refracted on the way into the layer and refracted
    # back on the way out, so it leaves in its original direction:
    if random() < p and (not is_diffuse):
        return Scattering.SPECULAR

    # Diffuse scattering:
    else:

        # Redrawn if the new direction would immediately leave the domain
        # (near an edge with the ceiling or floor). The event is diffuse whatever the draw:
        for attempt in range(10):
            pt.theta, pt.phi = diffuse_angles(pt, roughness, +pi/2, is_emission=is_diffuse)
            if no_new_scattering(pt, cf):
                break
        return Scattering.DIFFUSE


def horizontal_surface_scattering_2T(pt, roughness, cf, is_diffuse=False):
    """Transmission through a thin layer (two interfaces) in a plane z = const, onwards in the direction of motion"""

    # Calculate angle to the surface normal z and specular scattering probability:
    a = pi/2 - abs(pt.phi)
    p = specularity(a, roughness, pt)

    # Specular transmission: the phonon leaves the layer in its original direction:
    if random() < p and (not is_diffuse):
        return Scattering.SPECULAR

    # Diffuse scattering into the far side, redrawn if the new direction would immediately leave the domain:
    else:
        normal_phi = sign(pt.phi)*pi/2
        for attempt in range(10):
            pt.theta, pt.phi = diffuse_angles(pt, roughness, 0, normal_phi, is_emission=is_diffuse)
            if no_new_scattering(pt, cf):
                break
        return Scattering.DIFFUSE
