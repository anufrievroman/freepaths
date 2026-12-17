"""
Grid lookup of the holes near a particle (hole_grid.py). The grid only saves time, so it must never
change a result:
  - no point inside a hole, or in its depletion layer, may be missed, for every hole shape,
  - the holes keep the order of the input file,
  - shapes without a (valid) bounding box are checked everywhere,
  - the trajectories are identical to those of a loop over every hole.
"""

import random
from math import pi

import numpy as np
import pytest

import freepaths.scatterers as H
import freepaths.scattering as scattering
from freepaths.hole_grid import HoleGrid
from freepaths.options import ParticleType

from particle_loop import LoopParticle, configure, run
from surface_cases import make_cf


W, L, T = 1000e-9, 1000e-9, 100e-9
WIDTHS = [0.0, 7e-9]


def every_shape():
    """Every hole shape that has a bounding box, including flat and sharp triangles, some overlapping"""
    holes = [H.CircularHole(x=-350e-9, y=150e-9, diameter=130e-9),
             H.RectangularHole(x=-100e-9, y=150e-9, size_x=150e-9, size_y=60e-9),
             H.RectangularHole(x=-60e-9, y=180e-9, size_x=60e-9, size_y=150e-9, depth=40e-9),
             H.CircularHole(x=-330e-9, y=200e-9, diameter=20e-9)]
    for i, (size_x, size_y) in enumerate([(180e-9, 120e-9), (200e-9, 20e-9), (20e-9, 150e-9)]):
        y = (400 + 200 * i) * 1e-9
        holes += [H.TriangularUpHole(x=-400e-9, y=y, size_x=size_x, size_y=size_y),
                  H.TriangularDownHole(x=-200e-9, y=y, size_x=size_x, size_y=size_y),
                  H.TriangularUpHalfHole(x=0, y=y, size_x=size_x, size_y=size_y, is_right_half=True),
                  H.TriangularUpHalfHole(x=0, y=y, size_x=size_x, size_y=size_y, is_right_half=False),
                  H.TriangularDownHalfHole(x=200e-9, y=y, size_x=size_x, size_y=size_y, is_right_half=True),
                  H.TriangularDownHalfHole(x=200e-9, y=y, size_x=size_x, size_y=size_y, is_right_half=False)]
    holes += [H.PointLineHole(x=250e-9, y=150e-9, points=[(i * 10e-9, i * 5e-9) for i in range(-8, 9)], thickness=40e-9, rotation=30),
              H.FunctionLineHole(x=400e-9, y=500e-9, thickness=30e-9, size_x=120e-9, size_y=80e-9, resolution=5e-9)]
    return holes


HOLES = every_shape()
PARABOLA = H.ParabolaTop(tip=980e-9, focus=2e-6)


@pytest.mark.parametrize("depletion", WIDTHS)
@pytest.mark.parametrize("index", range(len(HOLES)), ids=lambda i: f"{i}-{type(HOLES[i]).__name__}")
def test_no_hole_is_missed(index, depletion):
    """Every point of a hole and of its depletion layer is in a cell that lists this hole"""
    hole, cf = HOLES[index], make_cf(width=W, length=L, thickness=T)
    rng = np.random.default_rng(31)
    x_min, x_max, y_min, y_max = hole.bounding_box(depletion)
    margin = 50e-9
    for holes in ([hole], HOLES):
        grid = HoleGrid(holes, depletion)
        inside = 0
        for _ in range(4000):
            x, y = rng.uniform(x_min - margin, x_max + margin), rng.uniform(y_min - margin, y_max + margin)
            if hole.is_inside_depleted(x, y, T / 2, cf, depletion):
                inside += 1
                assert hole in grid.holes_near(x, y)
                assert x_min <= x <= x_max and y_min <= y <= y_max
        assert inside > 20


@pytest.mark.parametrize("depletion", WIDTHS)
def test_order_of_holes_is_kept(depletion):
    holes = HOLES[:10] + [PARABOLA] + HOLES[10:]
    grid = HoleGrid(holes, depletion)
    for cell in list(grid.cells.values()) + [grid.unbounded_holes]:
        positions = [holes.index(hole) for hole in cell]
        assert positions == sorted(set(positions))


def test_grid_is_selective():
    """In an array of holes, only a few of them are checked at each point, and none far from the array"""
    holes = [H.CircularHole(x=i * 400e-9, y=j * 400e-9, diameter=260e-9) for i in range(20) for j in range(20)]
    grid = HoleGrid(holes)
    assert max(len(cell) for cell in grid.cells.values()) <= 4
    assert grid.holes_near(-1e-3, 5.0) == []


def test_number_of_cells_is_limited():
    """Many tiny holes next to a huge one do not make a huge grid"""
    holes = [H.CircularHole(x=i * 20e-9, y=0, diameter=10e-9) for i in range(1000)]
    grid = HoleGrid(holes + [H.RectangularHole(x=0, y=1e-3, size_x=1e-3, size_y=1e-3)])
    assert len(grid.cells) < 1e5


def test_shapes_without_valid_box_are_checked_everywhere():
    """Parabolas, shapes without a box, and shapes that change the boundary of their parent but not its box"""
    class CustomHole(H.Hole):
        def is_inside(self, x, y, z, cf):
            return y > 1

    class LargerHole(H.CircularHole):
        def is_inside(self, x, y, z, cf):
            return abs(x) < 10 * self.diameter

    class RenamedHole(H.CircularHole):
        pass

    circle, renamed = H.CircularHole(), RenamedHole()
    everywhere = [PARABOLA, CustomHole(), LargerHole()]
    grid = HoleGrid([circle, renamed] + everywhere)
    assert grid.holes_near(1.0, 1.0) == everywhere
    assert grid.holes_near(0.0, 0.0) == [circle, renamed] + everywhere


def test_grid_follows_the_configuration(monkeypatch):
    """The grid is renewed when the holes or the depletion width change"""
    first, second = [H.CircularHole(x=0, y=0)], [H.CircularHole(x=1e-6, y=0)]
    monkeypatch.setattr(scattering, "cf", make_cf(holes=first))
    assert scattering.holes_near(0, 0, 0.0) == first
    monkeypatch.setattr(scattering, "cf", make_cf(holes=second))
    assert scattering.holes_near(0, 0, 0.0) == []
    assert scattering.holes_near(1e-6, 0, 0.0) == second
    assert scattering.holes_near(1e-6 + 80e-9, 0, 40e-9) == second


@pytest.mark.parametrize("particle_type, depletion", [(ParticleType.PHONON, 0.0), (ParticleType.ELECTRON, 5e-9)],
                         ids=["phonons", "electrons"])
def test_trajectories_are_identical_to_a_loop_over_every_hole(monkeypatch, particle_type, depletion):
    holes = HOLES[:10] + [PARABOLA] + HOLES[10:]
    configure(monkeypatch, width=W, length=L, thickness=T, holes=holes, number_of_timesteps=5000,
              side_wall_roughness=0.3e-9, top_roughness=0.3e-9, hole_roughness=0.3e-9, depletion_width=depletion)

    def trajectories():
        random.seed(31)
        np.random.seed(31)
        positions, rng = [], np.random.default_rng(31)
        for _ in range(40):
            angle = rng.uniform(-pi / 2, pi / 2)
            start = np.array([rng.uniform(-0.48, 0.48) * W, 10e-9, 0.0])
            particle = LoopParticle(start, np.array([np.sin(angle), np.cos(angle), 0.1]), particle_type)
            run(particle, monkeypatch)
            positions.append(particle.positions)
        return positions

    with_grid = trajectories()
    monkeypatch.setattr(scattering, "holes_near", lambda x, y, depletion: holes)
    assert with_grid == trajectories()
    assert sum(len(p) for p in with_grid) > 20000
