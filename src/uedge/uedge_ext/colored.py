"""Coloured finite-difference Jacobian and row scaling for ext_exmain() (phase 5, 24 Dec 2026).

The Jacobian of the time-dependent residual F(yl) (flag -1, as in newton._resid) is built by colour groups: the
columns of one group are perturbed together, and each column is read at the rows of its pattern. The perturbation
size is UEDGE's dyl (oderhs.m jac_calc): dl * (|yl| + dylconst / suscal). With a colouring of about 9 groups, one
build costs about 10 residual calls, against 2040 for the dense build used by newton._jac.

The row scaling sfscal_i = 1 / max_j |J_ij / suscal_j| (UEDGE's sfsetnk rule) is built from the same coloured
Jacobian at the start of the step. It replaces bbb.sfsetnk in the coloured method, so the coloured step builds no
dense Jacobian at all.

Two storage forms (linsolve.get_linsolve()):
  'dense'  : the neq x neq numpy array (the reference path).
  'sparse' : a scipy.sparse CSC matrix holding only the pattern entries (about 17,800 of 4.2 million for the 10 eV case).
             Solved with splu in newton.solve.

Scope: unknowns Te, Ti, ni and up, with one ion species and one momentum equation, single null. Every unknown must be
one of these. With iflcore = 1 the electron and ion power-balance rows are added (add_power_rows); this is implemented
for Te and Ti only. With up unknowns and com.isnonog = 1 the up rows get a wider stencil (add_up_nonorthog); up with
isnonog = 0 uses the 9-point pattern and is untested. Other cases raise NotImplementedError.
"""
import numpy as np
from scipy import sparse as sp

from uedge import bbb, com

from .pattern import build_topology_pattern_fields, colour_from_pattern, add_power_rows, add_up_nonorthog
from .newton import _resid
from .linsolve import get_linsolve

_cache = {}


def setup():
    """Cell list, unknown map, pattern and colouring for the current grid. Built once per grid (cached).

    Unknowns: all Te cells first (isteonxy = 1), then Ti, ni and up, so that the Te positions are the first entries of
    the list (the power-row code uses them). Te-only and Te+Ti: the same order as before.
    """
    neq = int(bbb.neq)
    nxpt = int(com.nxpt)
    key = (neq, int(com.nx), int(com.ny), int(bbb.iflcore), int(bbb.isteon), int(bbb.istion),
           int(bbb.isnion[0]), int(bbb.isupon[0]), int(com.isnonog), nxpt,
           int(com.ixpt1[0]), int(com.ixpt2[0]), int(com.iysptrx1[0]))
    if key in _cache:
        return _cache[key]
    rng = [(ix, iy) for iy in range(int(com.ny) + 2) for ix in range(int(com.nx) + 2)]
    cells_e = [c for c in rng if int(bbb.isteonxy[c[0], c[1]]) == 1] if int(bbb.isteon) == 1 else []
    cells_i = [c for c in rng if int(bbb.istionxy[c[0], c[1]]) == 1] if int(bbb.istion) == 1 else []
    cells_n = [c for c in rng if int(bbb.isnionxy[c[0], c[1], 0]) == 1] if int(bbb.isnion[0]) == 1 else []
    cells_u = [c for c in rng if int(bbb.isuponxy[c[0], c[1], 0]) == 1] if int(bbb.isupon[0]) == 1 else []
    if (cells_n or cells_u) and (int(com.nisp) != 1 or int(com.nusp) != 1):
        raise NotImplementedError('coloured method: ni and up are implemented for one ion species and one momentum '
                                  'equation only; nisp = %d, nusp = %d' % (int(com.nisp), int(com.nusp)))
    if cells_u and nxpt != 1:
        raise NotImplementedError('coloured method: up is implemented for a single X-point only; nxpt = %d' % nxpt)
    if (cells_n or cells_u) and int(bbb.iflcore) == 1:
        raise NotImplementedError('coloured method: iflcore = 1 is not implemented with ni or up unknowns')
    cells = cells_e + cells_i + cells_n + cells_u
    fields = ['e'] * len(cells_e) + ['i'] * len(cells_i) + ['n'] * len(cells_n) + ['u'] * len(cells_u)
    idx = np.array([int(bbb.idxte[c[0], c[1]]) - 1 for c in cells_e]
                   + [int(bbb.idxti[c[0], c[1]]) - 1 for c in cells_i]
                   + [int(bbb.idxn[c[0], c[1], 0]) - 1 for c in cells_n]
                   + [int(bbb.idxu[c[0], c[1], 0]) - 1 for c in cells_u], dtype=int)
    n = idx.size
    if n != neq or len(set(idx.tolist())) != n or idx.min() != 0 or idx.max() != neq - 1:
        raise NotImplementedError('coloured method: every unknown must be a Te, Ti, ni or up unknown; neq = %d, '
                                  'Te cells = %d, Ti cells = %d, ni cells = %d, up cells = %d'
                                  % (neq, len(cells_e), len(cells_i), len(cells_n), len(cells_u)))
    pattern = build_topology_pattern_fields(bbb, cells, fields)
    if cells_u and int(com.isnonog) == 1:
        add_up_nonorthog(bbb, cells, fields, pattern)
    pr_rows = []
    cpat = pattern
    if int(bbb.iflcore) == 1:
        pr_rows = add_power_rows(bbb, cells, fields, pattern)   # electron and ion power rows, support in the pattern
        cpat = pattern.copy()
        for r in pr_rows:
            cpat[r['row'], :] = False                            # the power rows are left out of the colouring
    e_rows = [r for r in pr_rows if r['field'] == 'e']
    pr_row = e_rows[0]['row'] if e_rows else None
    pr_cols = e_rows[0]['cols'] if e_rows else []
    colors = colour_from_pattern(cpat)
    data = dict(
        idx=idx,
        cells=cells,
        fields=fields,                                           # 'e' (Te), 'i' (Ti), 'n' (ni) or 'u' (up)
        pattern=pattern,
        rows=[np.nonzero(cpat[:, j])[0] for j in range(n)],
        groups=[np.nonzero(colors == c)[0] for c in range(int(colors.max()) + 1)],
        ngroups=int(colors.max()) + 1,
        nnz=int(pattern.sum()),
        pr_row=pr_row,                                           # electron power row position (None if iflcore 0)
        pr_cols=pr_cols,                                         # its support columns
        pr_rows=pr_rows,                                         # all power rows: dict(row, cols, field)
    )
    # Per-group index arrays for the vectorised assembly in jacobian() (28 Dec 2026). Within one colour group no two
    # columns read the same row, so all entries of a group can be computed in one step. Built once per grid.
    gdata = []
    for cols in data['groups']:
        rpos = [data['rows'][j] for j in cols]                   # row positions (unknown list) of each column
        cnt = np.array([r.size for r in rpos], dtype=int)
        rposA = np.concatenate(rpos).astype(int)
        cposA = np.repeat(np.asarray(cols, dtype=int), cnt)      # column position of each entry
        kposA = np.repeat(np.arange(len(cols), dtype=int), cnt) # position of the column within the group (for h)
        gdata.append(dict(ucols=idx[cols], rpos=rposA, cpos=cposA, kpos=kposA,
                          rowidx=idx[rposA], gi=idx[rposA], gj=idx[cposA]))
    data['gdata'] = gdata
    _cache[key] = data
    return data


def _power_rows_values(u, neq, d, su, dl, dc):
    """Entries of the power-balance rows (iflcore = 1), by the column method on local pandf1 windows, as in
    tests/common/runner.make_power_row_fill: for each support column of a power row, perturb that unknown (Te or Ti) by
    UEDGE's dyl, call pandf1 on its own cell only, read the residual of each power row it touches, then restore the
    window. The base is evaluated once, at dtreal = 1e20 (no time term, see the isbcwdt step in jacobian()).
    Returns a list of (row position, column position, value)."""
    idx, cells = d['idx'], d['cells']
    rows = d['pr_rows']
    cols_union = sorted(set(k for r in rows for k in r['cols']))
    yl_save = np.array(bbb.yl, copy=True)
    dts = bbb.dtreal
    yl = np.array(u, dtype=float, copy=True)
    yl[neq] = -1.0                                               # residual flag, as in newton._resid
    bbb.dtreal = 1e20
    bbb.yl = yl
    bbb.pandf1(-1, -1, 0, bbb.neq, 0., bbb.yl, bbb.yldot)
    base = np.array(bbb.yldot, dtype=float, copy=True)
    out = []
    for k in cols_union:
        ix, iy = cells[k]
        iv = int(idx[k]) + 1                                     # 1-based index of this unknown, as in UEDGE
        yold = float(yl[iv - 1])
        dyl = dl * (abs(yold) + dc / su[iv - 1])
        yl[iv - 1] = yold + dyl
        bbb.yl = yl
        bbb.yldot[:] = base
        bbb.pandf1(ix, iy, iv, bbb.neq, 0., bbb.yl, bbb.yldot)   # local window only
        for r in rows:
            if k in r['cols']:
                rowiv = int(idx[r['row']])
                out.append((r['row'], k, (float(bbb.yldot[rowiv]) - float(base[rowiv])) / dyl))
        yl[iv - 1] = yold
        bbb.yl = yl
        bbb.yldot[:] = base
        bbb.pandf1(ix, iy, iv, bbb.neq, 0., bbb.yl, bbb.yldot)   # restore this window
    bbb.yl = yl_save
    bbb.dtreal = dts
    return out


def jacobian(u, neq, F0):
    """Coloured Jacobian of the residual at u (full index, length neq). F0 is the residual at u.
    Returns (J, n_res): J is the dense neq x neq array (linsolve 'dense') or a scipy.sparse CSC matrix (linsolve
    'sparse'), zero outside the pattern; n_res is the number of residual calls."""
    d = setup()
    idx, rows = d['idx'], d['rows']
    su = np.array(bbb.suscal[:neq], dtype=float)                 # UEDGE's suscal, as jac_calc uses it
    dl = float(getattr(bbb, 'del'))
    dc = float(bbb.dylconst)
    n = idx.size
    sparse_form = get_linsolve() == 'sparse'
    if not sparse_form:
        Jc = np.zeros((n, n))
    gi_list, gj_list, v_list = [], [], []
    n_res = 0
    for g in d['gdata']:
        ucols = g['ucols']
        yold = u[ucols]
        h = dl * (np.abs(yold) + dc / su[ucols])
        up = np.array(u, dtype=float, copy=True)
        up[ucols] = yold + h
        Fp = _resid(up, neq)
        n_res += 1
        vals = (Fp[g['rowidx']] - F0[g['rowidx']]) / h[g['kpos']]    # all entries of the group at once
        if sparse_form:
            gi_list.append(g['gi'])
            gj_list.append(g['gj'])
            v_list.append(vals)
        else:
            Jc[g['rpos'], g['cpos']] = vals
    if d['pr_rows']:                                             # power-balance rows, by their own column method
        n_res += 1                                               # the base call; the windows are local pandf1 calls
        for rk, k, val in _power_rows_values(u, neq, d, su, dl, dc):
            if sparse_form:
                gi_list.append(np.array([idx[rk]]))
                gj_list.append(np.array([idx[k]], dtype=int))
                v_list.append(np.array([val]))
            else:
                Jc[rk, k] = val
        if int(bbb.isbcwdt) == 1:
            # Time term of each power-balance row on its own diagonal (isbcwdt = 1): jac_calc subtracts 1/dtuse there
            # (bbb/oderhs.m, nksol diagonal rule). The local-window fill above runs at dtreal = 1e20, so it does not
            # include this term. Sparse duplicates are summed by csc_matrix.
            for r in d['pr_rows']:
                rk = r['row']
                dt_term = -1.0 / float(bbb.dtuse[idx[rk]])
                if sparse_form:
                    gi_list.append(np.array([idx[rk]]))
                    gj_list.append(np.array([idx[rk]], dtype=int))
                    v_list.append(np.array([dt_term]))
                else:
                    Jc[rk, rk] += dt_term
    if sparse_form:
        gi = np.concatenate(gi_list)
        gj = np.concatenate(gj_list)
        v = np.concatenate(v_list)
        J = sp.csc_matrix((v, (gi, gj)), shape=(neq, neq))
        return J, n_res
    J = np.zeros((neq, neq))
    J[np.ix_(idx, idx)] = Jc
    return J, n_res


def row_scaling(u, neq, F0):
    """sfscal from the coloured Jacobian at u: sf_i = 1 / max_j |J_ij / suscal_j| (UEDGE's sfsetnk rule).
    Returns (sf, n_res)."""
    J, n_res = jacobian(u, neq, F0)
    su = np.array(bbb.suscal[:neq], dtype=float)
    if sp.issparse(J):
        A = abs(J).tocsc() @ sp.diags(1.0 / su)
        M = np.asarray(A.max(axis=1).todense()).ravel()
    else:
        M = np.max(np.abs(J / su[None, :]), axis=1)
    M[M == 0] = 1.0
    return 1.0 / M, n_res
