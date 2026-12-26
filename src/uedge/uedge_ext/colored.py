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

Scope (see PROTOTYPE_PLAN_ext_exmain.md, phase 5): the Te-only system, with iflcore = 0. Every unknown must be a Te
unknown, so that the Newton vector and the cell list are the same set. Other cases raise NotImplementedError.
"""
import numpy as np
from scipy import sparse as sp

from uedge import bbb, com

from .pattern import build_topology_pattern, colour_from_pattern
from .newton import _resid
from .linsolve import get_linsolve

_cache = {}


def setup():
    """Cell list, unknown map, pattern and colouring for the current grid. Built once per grid (cached)."""
    neq = int(bbb.neq)
    key = (neq, int(com.nx), int(com.ny), int(bbb.iflcore))
    if key in _cache:
        return _cache[key]
    if int(bbb.iflcore) == 1:
        raise NotImplementedError('coloured method: the core-power row (iflcore = 1) is phase 5b, not implemented yet')
    cells = [(ix, iy) for iy in range(int(com.ny) + 2) for ix in range(int(com.nx) + 2)
             if int(bbb.isteonxy[ix, iy]) == 1]
    idx = np.array([int(bbb.idxte[ix, iy]) - 1 for ix, iy in cells], dtype=int)
    n = idx.size
    if n != neq or len(set(idx.tolist())) != n or idx.min() != 0 or idx.max() != neq - 1:
        raise NotImplementedError('coloured method: only the Te-only system (every unknown is a Te unknown) is '
                                  'implemented; neq = %d, Te cells = %d' % (neq, n))
    pattern = build_topology_pattern(bbb, cells)
    colors = colour_from_pattern(pattern)
    data = dict(
        idx=idx,
        pattern=pattern,
        rows=[np.nonzero(pattern[:, j])[0] for j in range(n)],
        groups=[np.nonzero(colors == c)[0] for c in range(int(colors.max()) + 1)],
        ngroups=int(colors.max()) + 1,
        nnz=int(pattern.sum()),
    )
    _cache[key] = data
    return data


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
    for cols in d['groups']:
        ucols = idx[cols]
        yold = u[ucols]
        h = dl * (np.abs(yold) + dc / su[ucols])
        up = np.array(u, dtype=float, copy=True)
        up[ucols] = yold + h
        Fp = _resid(up, neq)
        n_res += 1
        for k, j in enumerate(cols):
            r = rows[j]
            vals = (Fp[idx[r]] - F0[idx[r]]) / h[k]
            if sparse_form:
                gi_list.append(idx[r])
                gj_list.append(np.full(r.size, idx[j], dtype=int))
                v_list.append(vals)
            else:
                Jc[r, j] = vals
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
