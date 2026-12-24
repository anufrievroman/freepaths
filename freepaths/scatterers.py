"""Module that contains the classes of holes, pillars and interfaces, with their scattering methods"""

from math import atan, atan2, sqrt, tan, cos, sin, acos
from numpy import pi, array, linspace, column_stack, vstack
from random import random
from matplotlib.patches import Rectangle, Circle, Polygon
from scipy.spatial import cKDTree
import logging
import math
import numpy as np

from freepaths.scattering_primitives import *
from freepaths.scattering_interfaces import *
from freepaths.interface_smmm import alpha_total_2T
from freepaths.scattering_types import Scattering
from freepaths.materials import create_material


class Hole:
    """Base class of holes"""

    def is_inside(self, x, y, z, cf) -> bool:
        """Check if the point (x, y, z) is inside the hole"""

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Check if the point is inside the hole or within the depletion width of its boundary"""
        return self.is_inside(x, y, z, cf)

    def bounding_box(self, depletion):
        """Box (x_min, x_max, y_min, y_max) that contains the hole and its depletion layer.
        It may be larger than the hole, but never smaller. With None, the hole is checked at every step."""
        return None

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole and record the scattering type"""

    def get_patch(self, color_holes, cf):
        """Create a matplotlib patch in the shape of the hole"""


class CircularHole(Hole):
    """Shape of a circular hole"""

    def __init__(self, x=0, y=0, diameter=100e-9):
        self.x0 = x
        self.y0 = y
        self.diameter = diameter

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        radius = self.diameter / 2
        return (x - self.x0) ** 2 + (y - self.y0) ** 2 <= radius**2

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Circular hole boundary inflated outward by the carrier depletion width."""
        radius = self.diameter / 2 + depletion
        return (x - self.x0) ** 2 + (y - self.y0) ** 2 <= radius**2

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        radius = self.diameter / 2 + depletion
        return self.x0 - radius, self.x0 + radius, self.y0 - radius, self.y0 + radius

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""
        if y == self.y0:
            y += 1e-9  # Prevent division by zero
        tangent_theta = atan((x - self.x0) / (y - self.y0))

        # check if the particle is travelling towards the hole
        current_distance = sqrt((self.x0 - pt.x)**2 + (self.y0 - pt.y)**2)
        next_distance = sqrt((self.x0 - x)**2 + (self.y0 - y)**2)
        if next_distance <= current_distance:
            scattering_types.holes = circle_outer_scattering(
                pt, tangent_theta, y, self.y0, cf.hole_roughness, cf
            )

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        return Circle(
            (1e6 * self.x0, 1e6 * self.y0),
            1e6 * self.diameter / 2,
            facecolor=color_holes,
        )


class RectangularHole(Hole):
    """Shape of a rectangular hole"""

    def __init__(self, x=0, y=0, size_x=100e-9, size_y=100e-9, depth=None):
        self.x0 = x
        self.y0 = y
        self.size_x = size_x
        self.size_y = size_y
        self.depth = depth

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary. It also depends on whether the hole is complete or partial."""
        if self.depth and z:
            return (abs(x - self.x0) <= self.size_x / 2) and (abs(y - self.y0) <= self.size_y / 2) and (z > cf.thickness/2 - self.depth)
        else:
            return (abs(x - self.x0) <= self.size_x / 2) and (abs(y - self.y0) <= self.size_y / 2)

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Rectangle boundary inflated outward by the carrier depletion width."""
        hx = self.size_x / 2 + depletion
        hy = self.size_y / 2 + depletion
        if self.depth and z:
            return (abs(x - self.x0) <= hx) and (abs(y - self.y0) <= hy) and (z > cf.thickness / 2 - self.depth - depletion)
        return (abs(x - self.x0) <= hx) and (abs(y - self.y0) <= hy)

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        hx = self.size_x / 2 + depletion
        hy = self.size_y / 2 + depletion
        return self.x0 - hx, self.x0 + hx, self.y0 - hy, self.y0 + hy

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # If particle arrives from below, then it's bottom scattering:
        if self.depth and pt.z < (cf.thickness/2 - self.depth):
            scattering_types.holes = in_plane_surface_scattering(pt, cf.top_roughness)
            return

        # Otherwise, calculate coordinate y of the intersection with the hole side:
        y1 = (self.y0 - y) + cos(pt.theta) * (self.size_x / 2 - abs(self.x0 - x)) / abs(sin(pt.theta))

        # Scattering on the left wall:
        if abs(y1) <= self.size_y / 2 and x < self.x0:
            scattering_types.holes = vertical_surface_left_scattering(pt, cf.hole_roughness, cf)

        # Scattering on the right wall:
        elif abs(y1) <= self.size_y / 2 and x > self.x0:
            scattering_types.holes = vertical_surface_right_scattering(pt, cf.hole_roughness, cf)

        # Scattering on the top wall:
        elif y > self.y0:
            scattering_types.holes = horizontal_surface_up_scattering(pt, cf.hole_roughness)

        # Scattering on the bottom wall:
        else:
            scattering_types.holes = horizontal_surface_down_scattering(pt, cf.hole_roughness)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        return Rectangle(
            (1e6 * (self.x0 - self.size_x / 2), 1e6 * (self.y0 - self.size_y / 2)),
            1e6 * self.size_x,
            1e6 * self.size_y,
            facecolor=color_holes,
        )


def triangle_bounding_box(hole, depletion):
    """Box that contains a triangular hole, or both halves of it, and its depletion layer.
    The offset slants meet the offset base further than the depletion width from the corner."""
    beta = atan(0.5 * hole.size_x / hole.size_y)
    hx = hole.size_x / 2 + depletion * (1 + sin(beta)) / cos(beta)
    hy = hole.size_y / 2 + depletion
    return hole.x0 - hx, hole.x0 + hx, hole.y0 - hy, hole.y0 + hy


class TriangularUpHole(Hole):
    """Shape of a triangular hole facing up"""

    def __init__(self, x=0, y=0, size_x=100e-9, size_y=100e-9):
        self.x0 = x
        self.y0 = y
        self.size_x = size_x
        self.size_y = size_y

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        beta = atan(0.5 * self.size_x / self.size_y)
        return ((self.size_y / 2 + (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta))
                and (abs(y - self.y0) < self.size_y / 2))

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Up-triangle boundary offset outward by the carrier depletion width: the two
        slanted edges are offset by depletion/sin(beta) and the base by depletion."""
        beta = atan(0.5 * self.size_x / self.size_y)
        return ((self.size_y / 2 + (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta) + depletion / math.sin(beta))
                and (abs(y - self.y0) < self.size_y / 2 + depletion))

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        return triangle_bounding_box(self, depletion)

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # Scattering on the bottom wall of the triangle:
        if (pt.y < self.y0 - self.size_y / 2) and (abs(pt.theta) < pi / 2):
            scattering_types.holes = horizontal_surface_down_scattering(pt, cf.hole_roughness)

        # Scattering on the sidewalls of the triangle:
        else:
            beta = atan(0.5 * self.size_x / self.size_y)
            scattering_types.holes = inclined_surfaces_up_scattering(pt, beta, x, self.x0, cf.hole_roughness)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        return Polygon(
            [
                [1e6 * (self.x0 - self.size_x / 2), 1e6 * (self.y0 - self.size_y / 2)],
                [1e6 * (self.x0 + self.size_x / 2), 1e6 * (self.y0 - self.size_y / 2)],
                [1e6 * self.x0, 1e6 * (self.y0 + self.size_y / 2)],
            ],
            closed=True,
            facecolor=color_holes,
        )


class TriangularDownHole(Hole):
    """Shape of a triangular hole facing down"""

    def __init__(self, x=0, y=0, size_x=100e-9, size_y=100e-9):
        self.x0 = x
        self.y0 = y
        self.size_x = size_x
        self.size_y = size_y

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        beta = atan(0.5 * self.size_x / self.size_y)
        return ((self.size_y / 2 - (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta))
                and (abs(y - self.y0) < self.size_y / 2))

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Down-triangle boundary offset outward by the carrier depletion width: the two
        slanted edges are offset by depletion/sin(beta) and the top base by depletion."""
        beta = atan(0.5 * self.size_x / self.size_y)
        return ((self.size_y / 2 - (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta) + depletion / math.sin(beta))
                and (abs(y - self.y0) < self.size_y / 2 + depletion))

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        return triangle_bounding_box(self, depletion)

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # Angle of the triangle:
        beta = atan(0.5 * self.size_x / self.size_y)

        # Scattering on the top wall of the triangle:
        if (pt.y > self.y0 + self.size_y / 2) and (abs(pt.theta) > pi / 2):
            scattering_types.holes = horizontal_surface_up_scattering(pt, cf.hole_roughness)

        # Scattering on the sidewalls of the triangle:
        else:
            scattering_types.holes = inclined_surfaces_down_scattering(pt, beta, x, self.x0, cf.hole_roughness)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        return Polygon(
            [
                [1e6 * (self.x0 - self.size_x / 2), 1e6 * (self.y0 + self.size_y / 2)],
                [1e6 * (self.x0 + self.size_x / 2), 1e6 * (self.y0 + self.size_y / 2)],
                [1e6 * self.x0, 1e6 * (self.y0 - self.size_y / 2)],
            ],
            closed=True,
            facecolor=color_holes,
        )


class TriangularDownHalfHole(Hole):
    """Shape of a half triangular hole facing down"""

    def __init__(self, x=0, y=0, size_x=100e-9, size_y=100e-9, is_right_half=True):
        self.x0 = x
        self.y0 = y
        self.size_x = size_x
        self.size_y = size_y
        self.is_right_half = is_right_half

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        beta = atan(0.5 * self.size_x / self.size_y)
        if self.is_right_half:
            return ((self.size_y / 2 - (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta))
            and (abs(y - self.y0) < self.size_y / 2) and (x > self.x0))
        else:
           return ((self.size_y / 2 - (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta))
            and (abs(y - self.y0) < self.size_y / 2) and (x < self.x0))

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Down half-triangle boundary offset outward by the carrier depletion width.
        The slant is offset by depletion/sin(beta), the top base by depletion, and the
        flat vertical cut at x0 (also a hole surface) by depletion."""
        beta = atan(0.5 * self.size_x / self.size_y)
        slant = (self.size_y / 2 - (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta) + depletion / math.sin(beta))
        band = abs(y - self.y0) < self.size_y / 2 + depletion
        if self.is_right_half:
            return slant and band and (x > self.x0 - depletion)
        return slant and band and (x < self.x0 + depletion)

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        return triangle_bounding_box(self, depletion)

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # Angle of the triangle:
        beta = atan(0.5 * self.size_x / self.size_y)

        # Triangle oriented right:
        if self.is_right_half:
            # Scattering on the top wall of the triangle:
            if (pt.y > self.y0 + self.size_y / 2) and (abs(pt.theta) > pi / 2):
                scattering_types.holes = horizontal_surface_up_scattering(pt, cf.hole_roughness)

            # Scattering on the vertical sidewall of the triangle:
            elif pt.x < self.x0:
                scattering_types.holes = vertical_surface_left_scattering(pt, cf.hole_roughness, cf)

            # Scattering on the inclined sidewall of the triangle:
            else:
                scattering_types.holes = inclined_surfaces_down_scattering(pt, beta, x, self.x0, cf.hole_roughness)

        # Triangle oriented left:
        else:
            # Scattering on the top wall of the triangle:
            if (pt.y > self.y0 + self.size_y / 2) and (abs(pt.theta) > pi / 2):
                scattering_types.holes = horizontal_surface_up_scattering(
                    pt, cf.hole_roughness
                )

            # Scattering on the vertical sidewall of the triangle:
            elif pt.x > self.x0:
                scattering_types.holes = vertical_surface_right_scattering(pt, cf.hole_roughness, cf)

            # Scattering on the inclined sidewall of the triangle:
            else:
                scattering_types.holes = inclined_surfaces_down_scattering(pt, beta, x, self.x0, cf.hole_roughness)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        if self.is_right_half:
            return Polygon(
                [
                    [1e6 * (self.x0), 1e6 * (self.y0 + self.size_y / 2)],
                    [
                        1e6 * (self.x0 + self.size_x / 2),
                        1e6 * (self.y0 + self.size_y / 2),
                    ],
                    [1e6 * self.x0, 1e6 * (self.y0 - self.size_y / 2)],
                ],
                closed=True,
                facecolor=color_holes,
            )
        else:
            return Polygon(
                [
                    [
                        1e6 * (self.x0 - self.size_x / 2),
                        1e6 * (self.y0 + self.size_y / 2),
                    ],
                    [1e6 * (self.x0), 1e6 * (self.y0 + self.size_y / 2)],
                    [1e6 * self.x0, 1e6 * (self.y0 - self.size_y / 2)],
                ],
                closed=True,
                facecolor=color_holes,
            )


class TriangularUpHalfHole(Hole):
    """Shape of a half triangular hole facing up"""

    def __init__(self, x=0, y=0, size_x=100e-9, size_y=100e-9, is_right_half=True):
        self.x0 = x
        self.y0 = y
        self.size_x = size_x
        self.size_y = size_y
        self.is_right_half = is_right_half

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        beta = atan(0.5 * self.size_x / self.size_y)

        if self.is_right_half:
            return (( self.size_y / 2 + (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta))
                    and (abs(y - self.y0) < self.size_y / 2) and (x > self.x0))
        else:
            return ((self.size_y / 2 + (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta))
                    and (abs(y - self.y0) < self.size_y / 2) and (x < self.x0))

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Up half-triangle boundary offset outward by the carrier depletion width.
        The slant is offset by depletion/sin(beta), the base by depletion, and the
        flat vertical cut at x0 (also a hole surface) by depletion."""
        beta = atan(0.5 * self.size_x / self.size_y)
        slant = (self.size_y / 2 + (y - self.y0) <= (self.size_x / 2 - abs(x - self.x0)) / tan(beta) + depletion / math.sin(beta))
        band = abs(y - self.y0) < self.size_y / 2 + depletion
        if self.is_right_half:
            return slant and band and (x > self.x0 - depletion)
        return slant and band and (x < self.x0 + depletion)

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        return triangle_bounding_box(self, depletion)

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # Angle of the triangle:
        beta = atan(0.5 * self.size_x / self.size_y)

        # Triangle oriented right:
        if self.is_right_half:
            # Scattering on the bottom wall of the triangle:
            if (pt.y < self.y0 - self.size_y / 2) and (abs(pt.theta) < pi / 2):
                scattering_types.holes = horizontal_surface_down_scattering(pt, cf.hole_roughness)

            # Scattering on the vertical sidewall of the triangle:
            elif pt.x < self.x0:
                scattering_types.holes = vertical_surface_left_scattering(pt, cf.hole_roughness, cf)

            # Scattering on the inclined sidewall of the triangle:
            else:
                scattering_types.holes = inclined_surfaces_up_scattering(pt, beta, x, self.x0, cf.hole_roughness)

        # Triangle oriented left:
        else:
            # Scattering on the bottom wall of the triangle:
            if (pt.y < self.y0 - self.size_y / 2) and (abs(pt.theta) < pi / 2):
                scattering_types.holes = horizontal_surface_down_scattering(pt, cf.hole_roughness)

            # Scattering on the vertical sidewall of the triangle:
            elif pt.x > self.x0:
                scattering_types.holes = vertical_surface_right_scattering(pt, cf.hole_roughness, cf)

            # Scattering on the inclined sidewall of the triangle:
            else:
                scattering_types.holes = inclined_surfaces_up_scattering(pt, beta, x, self.x0, cf.hole_roughness)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        if self.is_right_half:
            return Polygon(
                [
                    [1e6 * (self.x0), 1e6 * (self.y0 - self.size_y / 2)],
                    [
                        1e6 * (self.x0 + self.size_x / 2),
                        1e6 * (self.y0 - self.size_y / 2),
                    ],
                    [1e6 * self.x0, 1e6 * (self.y0 + self.size_y / 2)],
                ],
                closed=True,
                facecolor=color_holes,
            )
        else:
            return Polygon(
                [
                    [
                        1e6 * (self.x0 - self.size_x / 2),
                        1e6 * (self.y0 - self.size_y / 2),
                    ],
                    [1e6 * (self.x0), 1e6 * (self.y0 - self.size_y / 2)],
                    [1e6 * self.x0, 1e6 * (self.y0 + self.size_y / 2)],
                ],
                closed=True,
                facecolor=color_holes,
            )


class PointLineHole(Hole):
    """General shape that can be defined by a list of points"""

    def __init__(self, x=0, y=0, points=None, thickness=100e-9, rotation=0):
        assert points is not None, "Please provide some points to the PointLineHole"

        # Rotate points:
        if rotation != 0 and rotation is not None:
            points = self.rotate_points(points, rotation)

        # Move points to x0, y0 position:
        self.points = array(points) + (x, y)

        # Build cKDTree for fast search:
        self.tree = cKDTree(self.points)
        self.thickness = thickness

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        distance, _ = self.tree.query((x, y))
        return distance < self.thickness / 2

    def is_inside_depleted(self, x, y, z, cf, depletion):
        """Curve half-width inflated outward by the carrier depletion width"""
        distance, _ = self.tree.query((x, y))
        return distance < self.thickness / 2 + depletion

    def bounding_box(self, depletion):
        """Box that contains the hole and its depletion layer"""
        half_width = self.thickness / 2 + depletion
        x_min, y_min = self.points.min(axis=0) - half_width
        x_max, y_max = self.points.max(axis=0) + half_width
        return x_min, x_max, y_min, y_max

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # First, find nearest circle and get its coordinates:
        distance, index = self.tree.query((x, y))
        x0, y0 = self.points[index]
        if y == y0:
            y += 1e-9  # Prevent division by zero
        tangent_theta = atan((x - x0) / (y - y0))

        # Check if the particle is traveling towards the hole:
        current_distance, _ = self.tree.query((pt.x, pt.y))
        if distance <= current_distance:
            scattering_types.holes = circle_outer_scattering(pt, tangent_theta, y, y0, cf.hole_roughness, cf)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        return [Circle((x*1e6, y*1e6), self.thickness*1e6/2, facecolor=color_holes,) for x, y in self.points]

    def rotate_points(self, points, angle):
        """Rotate the points by the angle in degrees"""
        rotated_points = []
        cos_theta = cos(-angle/180*pi)
        sin_theta = sin(-angle/180*pi)

        for point in points:
            x = point[0]
            y = point[1]

            # Perform rotation using rotation matrix
            new_x = x * cos_theta - y * sin_theta
            new_y = x * sin_theta + y * cos_theta

            rotated_points.append((new_x, new_y))

        return rotated_points


class FunctionLineHole(PointLineHole):
    """Create a line of holes from a mathematical function"""

    def __init__(self, x=0, y=0, thickness=60e-9, function=lambda x: sin(x*2*pi/300e-9)/2*200e-9, function_range=(-150e-9, 150e-9),
                size_x=None, size_y=None, resolution=1e-9, rotation=0):
        points = self.points_from_function(function, function_range, size_x, size_y, resolution, thickness)
        super().__init__(x, y, points, thickness, rotation)

    def points_from_function(self, function, function_range, size_x, size_y, resolution, thickness):
        """Generate the points in the function space"""
        number_of_circles = round((function_range[1] - function_range[0])/resolution if size_x is None else (size_x-thickness)/resolution)

        xs = linspace(function_range[0], function_range[1], number_of_circles)
        ys = array([0.0]*len(xs))
        for i, x in enumerate(xs):
            ys[i] = function(x)

        # Rescale the points to the requested size, accounting for the thickness of the line:
        if size_x is not None:
            xs /= function_range[1] - function_range[0]
            xs *= size_x - thickness

        if size_y is not None:
            ys /= max(ys) - min(ys)
            ys *= size_y - thickness

        return vstack((xs, ys)).T


class ParabolaTop(Hole):
    """Shape of a parabolic wall"""

    def __init__(self, tip=0, focus=0):
        self.tip = tip
        self.focus = focus

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        y_cept = -((cf.width / 2) ** 2) / (4 * self.focus) + self.tip
        return (y > y_cept) and (x**2 + 4 * self.focus * (y - self.tip)) >= 0

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # Calculate angle to the surface and specular scattering probability:
        normal_theta = pi * (x < 0) - atan(2 * self.focus / x)
        dot_product = cos(pt.phi) * sin(pt.theta - normal_theta)
        angle = acos(dot_product)
        p = specularity(angle, cf.side_wall_roughness, pt)

        # Specular scattering:
        if random() < p:
            pt.theta = 2 * normal_theta - pt.theta
            scattering_types.walls = Scattering.SPECULAR

        # Diffuse scattering:
        else:
            scattering_types.walls = Scattering.DIFFUSE
            for _ in range(10):
                pt.theta, pt.phi = diffuse_angles(pt, cf.side_wall_roughness, normal_theta - pi / 2)

                # Accept the angles only if they do not immediately cause new scattering:
                if no_new_scattering(pt, cf):
                    break

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        eval_xs = linspace(-cf.width / 2, cf.width / 2, 50)
        parabola_ys = -(eval_xs**2) / (4 * self.focus) + self.tip
        parabola_points = column_stack((eval_xs, parabola_ys))
        polygon_point = vstack(
            (parabola_points, [cf.width / 2, cf.length], [-cf.width / 2, cf.length])
        )
        return Polygon(polygon_point * 1e6, closed=True, facecolor=color_holes,)


class ParabolaBottom(Hole):
    """Shape of a parabolic wall"""

    def __init__(self, tip=0, focus=0):
        self.tip = tip
        self.focus = focus

    def is_inside(self, x, y, z, cf):
        """Check if particle with given coordinates traverses the boundary"""
        y_cept = (cf.width / 2) ** 2 / (4 * self.focus) + self.tip
        return (y < y_cept) and (x**2 - 4 * self.focus * (y - self.tip)) >= 0

    def scatter(self, pt, scattering_types, x, y, z, cf):
        """Calculate the new direction after scattering on the hole"""

        # Calculate angle to the surface and specular scattering probability:
        normal_theta = pi * (x < 0) - atan(-2 * self.focus / x)
        dot_product = cos(pt.phi) * sin(pt.theta - normal_theta)
        angle = acos(dot_product)
        p = specularity(angle, cf.side_wall_roughness, pt)

        # Specular scattering:
        if random() < p:
            pt.theta = - pt.theta + 2 * normal_theta
            scattering_types.walls = Scattering.SPECULAR

        # Diffuse scattering:
        else:
            scattering_types.walls = Scattering.DIFFUSE
            for _ in range(10):
                pt.theta, pt.phi = diffuse_angles(pt, cf.side_wall_roughness, normal_theta - pi / 2)

                # Accept the angles only if they do not immediately cause new scattering:
                if no_new_scattering(pt, cf):
                    break

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the hole to use in the plots"""
        eval_xs = linspace(-cf.width / 2, cf.width / 2, 50)
        parabola_ys = eval_xs**2 / (4 * self.focus) + self.tip
        parabola_points = column_stack((eval_xs, parabola_ys))
        polygon_point = vstack((parabola_points, [cf.width / 2, 0], [-cf.width / 2, 0]))
        return Polygon(polygon_point * 1e6, closed=True, facecolor=color_holes,)


class Pillar:
    """Base class of pillars, which stand on the top surface of the structure"""

    def distance_outside(self, x, y, z, cf, depletion=0.0) -> float:
        """Horizontal distance from the point to the wall, negative inside the pillar"""

    def height_at(self, x, y):
        """Height of the pillar material above the point (x, y) of its base plane, zero outside the pillar"""

    def scatter(self, pt, scattering_types, x, y, z, cf, depletion=0.0):
        """Scatter a particle that is in the pillar, or enters it, if its step to (x, y, z) crosses the wall or the top"""

    def get_patch(self, color_holes, cf):
        """Create a matplotlib patch in the shape of the pillar"""


class CircularPillar(Pillar):
    """
    Circular pillar on top of the structure, with a vertical or inclined wall.
    The diameter is given at the base. The wall angle [radians] is measured inside the pillar, between the base
    and the wall: the pillar narrows towards the top below pi/2 and widens above pi/2.
    """

    def __init__(self, x=0, y=0, diameter=200e-9, height=300e-9, wall_angle=pi / 2):
        self.x0 = x
        self.y0 = y
        self.diameter = diameter
        self.height = height
        self.wall_angle = wall_angle
        if not 0 < wall_angle < pi:
            raise ValueError("CircularPillar: wall_angle must be between 0 and pi (in radians)")

        # Change of the radius per unit of height:
        self.slope = 0.0 if wall_angle == pi / 2 else -1 / tan(wall_angle)
        if diameter / 2 + self.slope * height < -1e-12:
            raise ValueError("CircularPillar: walls with this wall_angle meet below the height of the pillar")

    def radius_at(self, z, cf, depletion=0.0):
        """Radius of the pillar at the coordinate z, reduced by the carrier depletion width along the wall normal"""
        return self.diameter / 2 + self.slope * (z - cf.thickness / 2) - depletion / sin(self.wall_angle)

    def height_at(self, x, y):
        """Height of the pillar material above the point (x, y) of its base plane, zero outside the pillar"""
        distance = np.hypot(x - self.x0, y - self.y0)
        base_radius = self.diameter / 2
        top_radius = base_radius + self.slope * self.height
        if self.slope == 0:
            return np.where(distance <= base_radius, self.height, 0.0)

        # Between the radii of the base and the top, the material is below the wall, or above it in a widening pillar:
        wall_height = np.clip((distance - base_radius) / self.slope, 0.0, self.height)
        partial = wall_height if self.slope < 0 else self.height - wall_height
        return np.where(distance <= min(base_radius, top_radius), self.height,
                        np.where(distance <= max(base_radius, top_radius), partial, 0.0))

    def distance_outside(self, x, y, z, cf, depletion=0.0):
        """Horizontal distance from the point to the wall, negative inside the pillar"""
        return sqrt((x - self.x0) ** 2 + (y - self.y0) ** 2) - self.radius_at(z, cf, depletion)

    def wall_crossing(self, pt, step, cf, depletion):
        """Fraction of the step at which the particle crosses the wall on its way out"""
        x, y = pt.x - self.x0, pt.y - self.y0
        radius = self.radius_at(pt.z, cf, depletion)
        radius_change = self.slope * step[2]

        # Solve |r + t*dr| = radius + t*radius_change, for the crossing from inside to outside:
        a = step[0]**2 + step[1]**2 - radius_change**2
        b = x * step[0] + y * step[1] - radius * radius_change
        c = x**2 + y**2 - radius**2
        root = sqrt(max(0.0, b**2 - a * c))
        if b > 0:
            fraction = -c / (b + root)
        else:
            fraction = (root - b) / a if a > 0 else 1.0
        return min(1.0, max(0.0, fraction))

    def scatter(self, pt, scattering_types, x, y, z, cf, depletion=0.0):
        """Scatter a particle that is in the pillar, or enters it, if its step to (x, y, z) crosses the wall or the top"""
        step = (x - pt.x, y - pt.y, z - pt.z)
        base = cf.thickness / 2 - depletion
        top = base + self.height

        # Part of the step before the particle crosses the plane of the top or the base:
        is_above_top = z > top and step[2] > 0
        fraction = 1.0
        if is_above_top:
            fraction = max(0.0, (top - pt.z) / step[2])
        elif z < base < pt.z:
            fraction = (base - pt.z) / step[2]

        # The wall is reached before this plane:
        end = [start + fraction * change for start, change in zip((pt.x, pt.y, pt.z), step)]
        if self.distance_outside(*end, cf, depletion) > 0:
            fraction = self.wall_crossing(pt, step, cf, depletion)
            normal_theta = atan2(self.x0 - pt.x - fraction * step[0], self.y0 - pt.y - fraction * step[1])
            normal_phi = self.wall_angle - pi / 2

            # A particle already returning to the pillar is left alone:
            outward = (cos(pt.theta - normal_theta) * cos(pt.phi) * cos(normal_phi) + sin(pt.phi) * sin(normal_phi)) < 0
            if outward:
                scattering_types.pillars = oriented_surface_scattering(pt, normal_theta, normal_phi, cf.pillar_roughness)

        elif is_above_top:
            scattering_types.top_bottom = in_plane_surface_scattering(pt, cf.pillar_top_roughness)

    def get_patch(self, color_holes, cf):
        """Create a patch in the shape of the pillar base to use in the plots"""
        return Circle((1e6 * self.x0, 1e6 * self.y0), 1e6 * self.diameter / 2, facecolor=color_holes,)


class Plane:
    """Thin layer of another material in a plane, with transmission after the SMMM model"""

    def assign_materials(self, cf):
        """Create the materials from their names on first use"""
        if isinstance(self.inner_material, str):
            self.inner_material = create_material(self.inner_material, cf.temp)
        if isinstance(self.outer_material, str):
            self.outer_material = create_material(self.outer_material, cf.temp)

    def incidence_angle(self, pt):
        """Angle between the particle direction and the plane normal"""
        raise NotImplementedError

    def transmission_probability(self, cf, pt):
        """Calculate probability across the interface"""

        self.assign_materials(cf)

        # Angle of incidence from the interface normal:
        theta_i = self.incidence_angle(pt)

        mat_0 = self.outer_material
        mat_j = self.inner_material
        rho_i = mat_0.density
        rho_j = mat_j.density
        vg_i = pt.speed
        vg_j = pt.speed_in(mat_j)
        omega_i = 2 * np.pi * pt.f
        omega_j = omega_i

        # Electrons have no dispersion branch, so their transmission is 4*m1*m2/(m1+m2)^2:
        if not hasattr(pt, 'branch_number'):
            m_i = mat_0.effective_electron_dos_mass if cf.is_carrier_electron else mat_0.effective_hole_dos_mass
            m_j = mat_j.effective_electron_dos_mass if cf.is_carrier_electron else mat_j.effective_hole_dos_mass
            return 4 * m_i * m_j / (m_i + m_j) ** 2

        return alpha_total_2T(theta_i, vg_i, vg_j, rho_i, rho_j, omega_i, omega_j, mat_0, mat_j, pt.branch_number, cf.interface_roughness)


class VerticalPlane(Plane):
    """Thin layer of another material in the plane x = position_x, with transmission after the SMMM model"""

    def __init__(self, position_x=0, outer_material=None, inner_material=None, depth=None):
        self.position_x = position_x
        self.inner_material = inner_material
        self.outer_material = outer_material
        self.depth = depth

    def is_crossed(self, pt, x, y, z):
        """Check if the particle crosses the plane on this step"""
        return (pt.x < self.position_x <= x) or (pt.x > self.position_x >= x)

    def incidence_angle(self, pt):
        """Angle to the normal x"""
        return np.arccos(abs(np.cos(pt.phi) * np.sin(pt.theta)))

    def scatter(self, pt, cf, scattering_types):
        """Transmission through the layer or reflection from it"""
        transmission = self.transmission_probability(cf, pt)

        if random() < transmission:

            # Scattering on the left wall:
            if pt.x > self.position_x:
                scattering_types.interfaces = vertical_surface_left_scattering_2T(pt, cf.interface_roughness, cf)
                scattering_types.interfaces_transmission = scattering_types.interfaces

            # Scattering on the right wall:
            else:
                scattering_types.interfaces = vertical_surface_right_scattering_2T(pt, cf.interface_roughness, cf)
                scattering_types.interfaces_transmission = scattering_types.interfaces

        # Not crossing the interface:
        else:
            # Scattering on the left wall:
            if pt.x < self.position_x:
                scattering_types.interfaces = vertical_surface_left_scattering(pt, cf.interface_roughness, cf)

            # Scattering on the right wall:
            else:
                scattering_types.interfaces = vertical_surface_right_scattering(pt, cf.interface_roughness, cf)

    def get_patch(self, color_holes, cf):
        """Create a matplotlib patch of a thin line"""
        w = 0.005 * cf.width
        return Rectangle(
            (1e6 * (self.position_x - w/2), 0),
            1e6 * w, 1e6 * cf.length,
            facecolor=color_holes,
        )


class HorizontalPlane(Plane):
    """Thin layer of another material in the plane z = position_z (parallel to the film), with transmission after the SMMM model"""

    def __init__(self, position_z=0, outer_material=None, inner_material=None):
        self.position_z = position_z
        self.inner_material = inner_material
        self.outer_material = outer_material

    def is_crossed(self, pt, x, y, z):
        """Check if the particle crosses the plane on this step"""
        return (pt.z < self.position_z <= z) or (pt.z > self.position_z >= z)

    def incidence_angle(self, pt):
        """Angle to the normal z"""
        return np.arccos(abs(np.sin(pt.phi)))

    def scatter(self, pt, cf, scattering_types):
        """Transmission through the layer or reflection from it"""
        if random() < self.transmission_probability(cf, pt):
            scattering_types.interfaces = horizontal_surface_scattering_2T(pt, cf.interface_roughness, cf)
            scattering_types.interfaces_transmission = scattering_types.interfaces
        else:
            scattering_types.interfaces = in_plane_surface_scattering(pt, cf.interface_roughness)

    def get_patch(self, color_holes, cf):
        """Create a matplotlib patch of a thin line in the side view (y, z)"""
        w = 0.01 * cf.thickness
        return Rectangle(
            (0, 1e6 * (self.position_z - w/2)),
            1e6 * cf.length, 1e6 * w,
            facecolor=color_holes,
        )
