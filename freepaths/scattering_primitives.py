"""Module that provides scattering functions on basic objects like various walls"""

from math import pi, cos, sin, exp, atan2, asin, acos, sqrt
from random import random
from numpy import sign

from freepaths.options import ParticleType
from freepaths.move import move
from freepaths.scattering_types import Scattering


def specularity(angle, roughness, particle):
    """Calculate probability of specular scattering with Soffer's equation"""
    if particle.type is ParticleType.ELECTRON:
        return 0
    return exp(-16 * pi**2 * roughness**2 * ((cos(angle))**2) / particle.wavelength**2)


def no_new_scattering(pt, cf):
    """Check that the new direction does not immediately lead the particle out of the domain"""
    x, y, z = move(pt, cf.timestep)
    return abs(z) < cf.thickness / 2 and abs(x) < cf.width / 2 and cf.length > y > 0


def lambert_angles(normal_theta, normal_phi=0.0):
    """
    Draw (theta, phi) from the Lambert cosine law about the surface normal (normal_theta, normal_phi),
    with the direction d = (sin(theta)*cos(phi), cos(theta)*cos(phi), sin(phi)).
    """
    mu = sqrt(random())
    s = sqrt(1 - mu**2)
    psi = 2*pi*random()
    sin_t, cos_t = sin(normal_theta), cos(normal_theta)
    sin_p, cos_p = sin(normal_phi), cos(normal_phi)

    # Normal and two unit tangents (along d/dtheta and d/dphi of the normal):
    d_x = mu*sin_t*cos_p + s*cos(psi)*cos_t - s*sin(psi)*sin_t*sin_p
    d_y = mu*cos_t*cos_p - s*cos(psi)*sin_t - s*sin(psi)*cos_t*sin_p
    d_z = mu*sin_p + s*sin(psi)*cos_p
    return atan2(d_x, d_y), asin(max(-1.0, min(1.0, d_z)))


def diffuse_angles(pt, roughness, normal_theta, normal_phi=0.0, is_emission=False):
    """
    Draw (theta, phi) of a phonon scattered diffusely on a rough surface with the normal (normal_theta, normal_phi).
    With LEGACY_LAMBERT_SCATTERING, or for the emission from a hot side, it is the Lambert law, cos(a).
    Otherwise it is (1 - p(a))*cos(a), with p(a) the specularity at the outgoing angle a. This keeps phonons in
    equilibrium with the walls (detailed balance) when the specularity depends on the angle.
    Ref. Maurer, Mei & Knezevic, arXiv:1602.07735.
    """
    from freepaths.config import cf     # config imports this module, so it cannot be imported at the top

    theta, phi = lambert_angles(normal_theta, normal_phi)
    if cf.legacy_lambert_scattering or is_emission:
        return theta, phi

    # Accept the Lambert direction with the probability of the diffuse scattering at this angle:
    while True:
        cos_a = cos(phi)*cos(normal_phi)*cos(theta - normal_theta) + sin(phi)*sin(normal_phi)
        if random() >= specularity(acos(max(-1.0, min(1.0, cos_a))), roughness, pt):
            return theta, phi
        theta, phi = lambert_angles(normal_theta, normal_phi)


def random_scattering(pt):
    """Scattering in a random direction"""
    pt.theta = -pi + random()*2*pi
    pt.phi = asin(2*random() - 1)
    return Scattering.DIFFUSE


def vertical_surface_left_scattering(pt, roughness, cf, is_diffuse=False):
    """Scattering from a vertical surface to the left"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*sin(abs(pt.theta)))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p and (not is_diffuse):
        pt.theta = - pt.theta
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


def vertical_surface_right_scattering(pt, roughness, cf, is_diffuse=False):
    """Scattering from a vertical surface to the right"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*sin(abs(pt.theta)))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p and (not is_diffuse):
        pt.theta = - pt.theta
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


def horizontal_surface_down_scattering(pt, roughness, is_diffuse=False):
    """Scattering from a horizontal surface down"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*cos(pt.theta))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p and (not is_diffuse):
        pt.theta = sign(pt.theta)*pi - pt.theta
        return Scattering.SPECULAR

    # Diffuse scattering:
    pt.theta, pt.phi = diffuse_angles(pt, roughness, pi, is_emission=is_diffuse)
    return Scattering.DIFFUSE


def horizontal_surface_up_scattering(pt, roughness, is_diffuse=False):
    """Scattering from a horizontal surface up"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*cos(pt.theta))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p and not is_diffuse:
        pt.theta = sign(pt.theta)*pi - pt.theta
        return Scattering.SPECULAR

    # Diffuse scattering:
    pt.theta, pt.phi = diffuse_angles(pt, roughness, 0, is_emission=is_diffuse)
    return Scattering.DIFFUSE


def inclined_surfaces_down_scattering(pt, beta, x, x0, roughness):
    """Scattering from inclined surfaces pointing down like V"""

    # Calculate angle to the surface normal and specular scattering probability:
    normal_theta = pi - sign(x - x0)*(pi/2 - beta)
    a = acos(abs(cos(pt.phi)*cos(pt.theta - normal_theta)))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p:
        pt.theta = - pt.theta + sign(x - x0)*2*beta
        return Scattering.SPECULAR

    # Diffuse scattering:
    pt.theta, pt.phi = diffuse_angles(pt, roughness, normal_theta)
    return Scattering.DIFFUSE


def inclined_surfaces_up_scattering(pt, beta, x, x0, roughness):
    """Scattering from inclined surfaces pointing up like ^"""

    # Calculate angle to the surface normal and specular scattering probability:
    normal_theta = sign(x - x0)*(pi/2 - beta)
    a = acos(abs(cos(pt.phi)*cos(pt.theta - normal_theta)))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p:
        pt.theta = - pt.theta - sign(x - x0)*2*beta
        return Scattering.SPECULAR

    # Diffuse scattering:
    pt.theta, pt.phi = diffuse_angles(pt, roughness, normal_theta)
    return Scattering.DIFFUSE


def in_plane_surface_scattering(pt, roughness):
    """Scattering from the ceiling or floor"""

    # Calculate angle to the surface and specular scattering probability:
    a = pi/2 - abs(pt.phi)
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p:
        pt.phi = - pt.phi
        return Scattering.SPECULAR

    # Diffuse scattering:
    pt.theta, pt.phi = diffuse_angles(pt, roughness, 0, -sign(pt.phi)*pi/2)
    return Scattering.DIFFUSE


def circle_outer_scattering(pt, tangent_theta, y, y0, roughness, cf):
    """Scattering from the outer surface of the circle"""

    # Calculate angle to the surface and specular scattering probability:
    a = acos(cos(pt.phi)*cos(pt.theta - tangent_theta))
    p = specularity(a, roughness, pt)

    # Specular scattering:
    if random() < p:
        pt.theta = - pt.theta - pi + 2*tangent_theta
        return Scattering.SPECULAR

    # Diffuse scattering, redrawn if the new direction would
    # immediately leave the domain. The event is diffuse whatever the draw:
    for attempt in range(10):
        pt.theta, pt.phi = diffuse_angles(pt, roughness, tangent_theta - pi*(y < y0))
        if no_new_scattering(pt, cf):
            break
    return Scattering.DIFFUSE


def oriented_surface_scattering(pt, normal_theta, normal_phi, roughness):
    """Scattering from a surface of any orientation, with the normal (normal_theta, normal_phi) pointing to the particle"""

    # Direction of the particle, and its projection on the normal:
    d = (sin(pt.theta)*cos(pt.phi), cos(pt.theta)*cos(pt.phi), sin(pt.phi))
    n = (sin(normal_theta)*cos(normal_phi), cos(normal_theta)*cos(normal_phi), sin(normal_phi))
    projection = d[0]*n[0] + d[1]*n[1] + d[2]*n[2]

    # Calculate angle to the surface normal and specular scattering probability:
    a = acos(min(1.0, abs(projection)))
    p = specularity(a, roughness, pt)

    # Specular scattering, d' = d - 2(d*n)n:
    if random() < p:
        d_x, d_y, d_z = (d_i - 2*projection*n_i for d_i, n_i in zip(d, n))
        pt.theta, pt.phi = atan2(d_x, d_y), asin(max(-1.0, min(1.0, d_z)))
        return Scattering.SPECULAR

    # Diffuse scattering:
    pt.theta, pt.phi = diffuse_angles(pt, roughness, normal_theta, normal_phi)
    return Scattering.DIFFUSE
