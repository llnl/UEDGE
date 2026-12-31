"""Sparsity pattern and column colouring for the coloured Jacobian (phase 5, PROTOTYPE_PLAN_ext_exmain.md).

Copied from tests/common/src/topo_pattern.py and solver/jac_colour.py, so that the package does not import from the
tests. Covers the Te-only case with iflcore = 0, and with iflcore = 1 through add_power_row (the global power-balance row).
From 26 Dec 2026 also the Te+Ti unknowns (build_topology_pattern_fields) and both power rows (add_power_rows).
From 30 Dec 2026 also the ni and up unknowns, with add_up_nonorthog for the non-orthogonal grid.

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


def build_topology_pattern_fields(bbb, cells, fields):
    """Pattern for unknowns of several fields (26 Dec 2026, Te and Ti). cells[k] = (ix, iy), fields[k] in 'e' or 'i'.
    Unknown k is coupled to every unknown of its own cell and of the neighbour cells, in both fields (nearest
    neighbours in the bulk). With all fields 'e' this is the same pattern as build_topology_pattern."""
    n = len(cells)
    pos = {}
    for k, (c, f) in enumerate(zip(cells, fields)):
        pos[(c, f)] = k
    present = sorted(set(fields))
    pattern = np.zeros((n, n), dtype=bool)
    for k, (c, f) in enumerate(zip(cells, fields)):
        for nb in _neighbours(bbb, c[0], c[1]):
            for g in present:
                j = pos.get((nb, g))
                if j is not None:
                    pattern[k, j] = True
    return pattern


def add_up_nonorthog(bbb, cells, fields, pattern):
    """Non-orthogonal grid (com.isnonog = 1), single null: the couplings of the up rows outside the 9-point pattern,
    added in place (30 Dec 2026, Ni+Up; KB/stencil/stencil_note.md). fields[k]: 'n' (ni) or 'u' (up).

    1. Every up row gets ni two cells to the east (cut-aware), rows iy-1..iy+1: the momentum equation uses uu(ix+1),
       which holds vytan(ix+1), which depends on ni at ix+2.
    2. The up rows at the X-point (ix = ixpt1 or ixpt2, iy = iysptrx or iysptrx+1) get further ni and up entries, from
       the isnfmiy = 1 X-point momentum flux and from the cut connectivity. These were read from the diagnostic
       tests/tok_ni_up/diag_pattern_ni_up.py on one grid (58 x 32); offsets are plain index offsets."""
    from uedge import com
    pos = {(c, f): k for k, (c, f) in enumerate(zip(cells, fields))}

    def add(row, cell, field):
        j = pos.get((cell, field))
        if j is not None:
            pattern[row, j] = True

    for k, ((ix, iy), f) in enumerate(zip(cells, fields)):
        if f != 'u':
            continue
        for jy in (int(bbb.iym1a[ix, iy]), iy, int(bbb.iyp1a[ix, iy])):
            add(k, (int(bbb.ixp1[int(bbb.ixp1[ix, jy]), jy]), jy), 'n')

    x1, x2 = int(com.ixpt1[0]), int(com.ixpt2[0])
    s = int(com.iysptrx1[0])
    for p, q in ((x1, x2), (x2, x1)):
        extra = {
            s:     {'n': [(p + 1, s), (q, s), (q, s + 1), (q + 1, s + 1), (q + 2, s + 1)],
                    'u': [(q, s), (q, s + 1), (q + 1, s + 1)]},
            s + 1: {'n': [(p + 1, s), (p + 2, s), (q, s), (q, s + 1), (q + 1, s + 1)],
                    'u': [(p + 1, s), (q, s), (q, s + 1)]},
        }
        for iy, by_field in extra.items():
            row = pos.get(((p, iy), 'u'))
            if row is None:
                continue
            for field, cols in by_field.items():
                for cell in cols:
                    add(row, cell, field)


def add_power_row(bbb, cells, pattern):
    """iflcore = 1: add the global power-balance row (boundary.m, lines 486-505 and 544).

    The residual row at ix_fl_bc (iy 0) is feeytotc - pcoree = 0, where feeytotc sums feey(ii, 0) over the core-boundary
    cells from ii = ixpt1(1)+1 to ix_fl_bc along ixp1 at iy 0. So that row depends on the temperatures of those cells
    at iy 0 and 1. The rule adds those couplings to the row (in place). Returns (rowk, cols): the position of the power
    row and the positions of its core-boundary columns (the support of the row, whether or not already in the pattern).
    Verified in tests/tok_te_dirichlet1 (diag_pattern_completeness.py --power-rule): the 54 missed entries of the
    topology pattern are exactly these.
    """
    from uedge import com
    pos = {c: k for k, c in enumerate(cells)}
    ixfl = min(int(com.ixpt2[0]), int(com.nx))              # boundary.m line 112 (single null)
    rowk = pos[(ixfl, 0)]
    ii = int(com.ixpt1[0]) + 1                              # boundary.m line 491
    chain = []
    while True:
        chain.append(ii)
        if ii == ixfl or ii > int(com.nx) + 1:
            break
        ii = int(bbb.ixp1[ii, 0])                           # boundary.m line 495
    n_added = 0
    cols = []
    for ii in chain:
        for iy in (0, 1):
            k = pos.get((ii, iy))
            if k is None:
                continue
            cols.append(k)
            if not pattern[rowk, k]:
                pattern[rowk, k] = True
                n_added += 1
    return rowk, cols


def add_power_rows(bbb, cells, fields, pattern):
    """iflcore = 1 (26 Dec 2026, step 2): the power-balance rows, electron and, with istion = 1, ion.

    Electron row at (ix_fl_bc, 0): feeytotc - pcoree, and ion row: feiytotc - pcorei, each summed over the core-boundary
    cells from ixpt1+1 to ix_fl_bc at iy 0 (boundary.m lines ~486-505, 544 for Te; ~570-595 for Ti). Each row gets the
    support of the chain: every unknown (both fields) of those cells at iy = 0 and 1. The support is added to the
    pattern in place. Returns a list of dict(row=position, cols=[positions], field='e' or 'i'), one per power row."""
    from uedge import com
    pos = {}
    for k, (c, f) in enumerate(zip(cells, fields)):
        pos[(c, f)] = k
    present = sorted(set(fields))
    ixfl = min(int(com.ixpt2[0]), int(com.nx))              # boundary.m line 112 (single null)
    ii = int(com.ixpt1[0]) + 1                              # boundary.m line 491
    chain = []
    while True:
        chain.append(ii)
        if ii == ixfl or ii > int(com.nx) + 1:
            break
        ii = int(bbb.ixp1[ii, 0])                           # boundary.m line 495
    rows = []
    for f in present:
        rk = pos.get(((ixfl, 0), f))
        if rk is None:
            continue
        cols = []
        for jj in chain:
            for iy in (0, 1):
                for g in present:
                    k = pos.get(((jj, iy), g))
                    if k is None:
                        continue
                    cols.append(k)
                    pattern[rk, k] = True
        rows.append(dict(row=rk, cols=cols, field=f))
    return rows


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
