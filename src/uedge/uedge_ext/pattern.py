"""Sparsity pattern and column colouring for the coloured Jacobian (phase 5, PROTOTYPE_PLAN_ext_exmain.md).

Copied from tests/common/src/topo_pattern.py and solver/jac_colour.py, so that the package does not import from the
tests. Only the Te-only case with iflcore = 0 is covered here; the core-power row (iflcore = 1) is phase 5b.

Pattern[i, j] = True means the equation of cell i may depend on the unknown in cell j. The pattern uses the cut-aware
neighbour tables of UEDGE (bbb.ixm1, bbb.ixp1, bbb.iym1a, bbb.iyp1a): each cell is coupled to itself, its four face
neighbours and its four corner neighbours. The check of this pattern against a probe pattern is in tests/tok_te_dirichlet1.
"""
import numpy as np


def _neighbours(bbb, ix, iy):
    xm, xp = int(bbb.ixm1[ix, iy]), int(bbb.ixp1[ix, iy])
    ym, yp = int(bbb.iym1a[ix, iy]), int(bbb.iyp1a[ix, iy])
    nb = {(ix, iy), (xm, iy), (xp, iy), (ix, ym), (ix, yp)}
    for jy in (ym, yp):
        nb.add((int(bbb.ixm1[ix, jy]), jy))
        nb.add((int(bbb.ixp1[ix, jy]), jy))
    return nb


def build_topology_pattern(bbb, cells):
    """cells: list of (ix, iy) of the unknowns, in the order used for the Jacobian. Returns a boolean (n, n) pattern."""
    n = len(cells)
    pos = {c: k for k, c in enumerate(cells)}
    pattern = np.zeros((n, n), dtype=bool)
    for (ix, iy), i in pos.items():
        for c in _neighbours(bbb, ix, iy):
            if c in pos:
                pattern[i, pos[c]] = True
    return pattern


def colour_from_pattern(pattern):
    """Greedy column colouring: a column joins the first colour whose row-set it does not touch."""
    n = pattern.shape[1]
    colors = -np.ones(n, dtype=int)
    group_rows = []
    for j in range(n):
        rows_j = pattern[:, j]
        for c, rows_c in enumerate(group_rows):
            if not np.any(rows_j & rows_c):
                colors[j] = c
                group_rows[c] = rows_c | rows_j
                break
        else:
            colors[j] = len(group_rows)
            group_rows.append(rows_j.copy())
    return colors
