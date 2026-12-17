"""
Module that finds the holes near a given point without checking every hole of the structure.
The holes are sorted once into the cells of a coarse grid by their bounding boxes.
"""


# Margin added to the bounding boxes, much larger than the rounding errors [m]:
MARGIN = 1e-12

# The largest hole is at most this many cells wide, to limit the size of the grid:
MAX_CELLS_PER_HOLE_SIDE = 200


def bounding_box(hole, depletion):
    """
    Bounding box of the hole, or None if the hole has to be checked everywhere.
    A shape that redefines the boundary of its parent class, but not the box, has no valid box.
    """
    for cls in type(hole).__mro__:
        if 'bounding_box' in vars(cls):
            return hole.bounding_box(depletion)
        if 'is_inside' in vars(cls) or 'is_inside_depleted' in vars(cls):
            return None
    return None


class HoleGrid:
    """Grid of cells, each with the holes whose bounding boxes overlap it, in their original order"""

    def __init__(self, holes, depletion=0.0):
        self.holes = holes
        self.depletion = depletion
        boxes = [bounding_box(hole, depletion) for hole in holes]

        # Holes without a box belong to every cell, including the ones outside the grid:
        self.unbounded_holes = [hole for hole, box in zip(holes, boxes) if box is None]

        # Cells are about half of the average hole, so that most of them contain one hole or none:
        sizes = [max(box[1] - box[0], box[3] - box[2]) for box in boxes if box is not None]
        self.cell_size = 1.0
        if sizes:
            self.cell_size = max(sum(sizes) / len(sizes) / 2, max(sizes) / MAX_CELLS_PER_HOLE_SIDE, MARGIN)

        occupied_cells = set()
        cells_of_holes = []
        for box in boxes:
            cells = None if box is None else self.cells_in_box(*box)
            cells_of_holes.append(cells)
            occupied_cells.update(cells or ())

        self.cells = {cell: [] for cell in occupied_cells}
        for hole, cells in zip(holes, cells_of_holes):
            for cell in (occupied_cells if cells is None else cells):
                self.cells[cell].append(hole)

    def cells_in_box(self, x_min, x_max, y_min, y_max):
        """Set of the cells that overlap the box"""
        first_x, last_x = (int(x // self.cell_size) for x in (x_min - MARGIN, x_max + MARGIN))
        first_y, last_y = (int(y // self.cell_size) for y in (y_min - MARGIN, y_max + MARGIN))
        return {(i, j) for i in range(first_x, last_x + 1) for j in range(first_y, last_y + 1)}

    def holes_near(self, x, y):
        """Holes that may contain the point (x, y)"""
        return self.cells.get((x // self.cell_size, y // self.cell_size), self.unbounded_holes)
