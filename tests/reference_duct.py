"""
Independent ray tracer for the transmission through a duct along y with fully diffuse (Lambert) walls
and absorbing ends, used as the reference for the Clausing transmission computed by FreePATHS.
"""

import numpy as np


def lambert_directions(n, rng, normal_axis=1):
    mu = np.sqrt(rng.random(n))
    psi = 2 * np.pi * rng.random(n)
    s = np.sqrt(1 - mu**2)
    d = np.empty((n, 3))
    others = [a for a in range(3) if a != normal_axis]
    d[:, normal_axis] = mu
    d[:, others[0]] = s * np.cos(psi)
    d[:, others[1]] = s * np.sin(psi)
    return d


def reference_transmission(length, cross_section, size, n=200000, seed=31):
    """Independent ray tracer for a duct along y with fully diffuse (Lambert) walls and absorbing ends.
    cross_section "square" (side = size) or "circle" (radius = size). Returns the transmitted fraction."""
    rng = np.random.default_rng(seed)
    if cross_section == "square":
        p = np.column_stack((rng.uniform(-size/2, size/2, n), np.zeros(n), rng.uniform(-size/2, size/2, n)))
    else:
        r = size * np.sqrt(rng.random(n))
        a = 2 * np.pi * rng.random(n)
        p = np.column_stack((r * np.cos(a), np.zeros(n), r * np.sin(a)))
    d = lambert_directions(n, rng)
    transmitted = 0
    while len(p):
        with np.errstate(divide="ignore", invalid="ignore"):
            t_end = np.where(d[:, 1] > 0, (length - p[:, 1]) / d[:, 1], np.where(d[:, 1] < 0, -p[:, 1] / d[:, 1], np.inf))
            if cross_section == "square":
                t_x = np.where(d[:, 0] > 0, (size/2 - p[:, 0]) / d[:, 0], np.where(d[:, 0] < 0, (-size/2 - p[:, 0]) / d[:, 0], np.inf))
                t_z = np.where(d[:, 2] > 0, (size/2 - p[:, 2]) / d[:, 2], np.where(d[:, 2] < 0, (-size/2 - p[:, 2]) / d[:, 2], np.inf))
                t_wall = np.minimum(t_x, t_z)
            else:
                a2 = d[:, 0]**2 + d[:, 2]**2
                b = 2 * (p[:, 0] * d[:, 0] + p[:, 2] * d[:, 2])
                c = p[:, 0]**2 + p[:, 2]**2 - size**2
                t_wall = np.where(a2 > 0, (-b + np.sqrt(np.maximum(b**2 - 4 * a2 * c, 0))) / (2 * a2), np.inf)
        ends = t_end <= t_wall
        transmitted += np.sum(ends & (d[:, 1] > 0))
        keep = ~ends
        p = p[keep] + t_wall[keep, None] * d[keep]
        # New Lambert direction about the inward wall normal:
        if cross_section == "square":
            normal = np.zeros_like(p)
            on_x = np.abs(np.abs(p[:, 0]) - size/2) < np.abs(np.abs(p[:, 2]) - size/2)
            normal[on_x, 0] = -np.sign(p[on_x, 0])
            normal[~on_x, 2] = -np.sign(p[~on_x, 2])
        else:
            normal = np.column_stack((-p[:, 0], np.zeros(len(p)), -p[:, 2])) / size
        t1 = np.column_stack((np.zeros(len(p)), np.ones(len(p)), np.zeros(len(p))))   # y is always tangent
        t2 = np.cross(normal, t1)
        local = lambert_directions(len(p), rng)       # mu along axis 1
        d = local[:, [1]] * normal + local[:, [0]] * t1 + local[:, [2]] * t2
    return transmitted / n
