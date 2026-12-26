"""Newton iteration for one time step (phase 1 and phase 5 of PROTOTYPE_PLAN_ext_exmain.md).

Two Jacobians:
  'newton'  : full dense Jacobian from jac_calc_interface (the copy-build exposure), rebuilt every iteration.
  'colored' : coloured finite-difference Jacobian (uedge_ext.colored), rebuilt every iteration.

Both use full Newton updates, no line search, the dense LU of the Jacobian, and the stop test max|sf*F| <= ftol
with sf = bbb.sfscal (set in bookkeeping.pre_step). After the test passes, one extra full Newton update is taken
(EXTRA_UPDATES, 24 Dec 2026). Residual flag -1 (time term on); Jacobian flag +1, as nksol uses.

Counts returned: nni (Newton updates), nli (always 0: dense LU), nfe (residual calls, including the coloured
Jacobian's), nje (Jacobian builds).
"""
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import splu

from uedge import bbb

MAXIT = 20
EXTRA_UPDATES = 1   # full Newton updates after the tolerance test passes (see solve)
NNZMX = 2000000
METHODS = ('newton', 'colored')


def _resid(u, neq):
    """Residual F(u) with the residual flag."""
    y = u.copy()
    y[neq] = -1.0
    bbb.yl = y
    bbb.pandf1(-1, -1, 0, bbb.neq, 0., bbb.yl, bbb.yldot)
    return np.array(bbb.yldot[:neq], dtype=float, copy=True)


def _jac_newton(u, neq, F0):
    """Dense Jacobian from jac_calc_interface, with the Jacobian flag. Returns (J, n_res)."""
    y = u.copy()
    y[neq] = 1.0
    bbb.yl = y
    bbb.pandf1(-1, -1, 0, bbb.neq, 0., bbb.yl, bbb.yldot)
    yldot00 = np.array(bbb.yldot, dtype=float, copy=True)
    jv = np.zeros(NNZMX)
    ja = np.zeros(NNZMX, dtype=np.int64)
    ia = np.zeros(neq + 1, dtype=np.int64)
    wk = np.zeros(neq)
    bbb.jac_calc_interface(neq, 0., bbb.yl, yldot00, int(bbb.lbw), int(bbb.ubw), wk, NNZMX, jv, ja, ia)
    base = 1 if ia[0] == 1 else 0
    J = np.zeros((neq, neq))
    for i in range(neq):
        for p in range(int(ia[i]) - base, int(ia[i + 1]) - base):
            J[i, ja[p] - base] += jv[p]
    return J, 1


def _jac_colored(u, neq, F0):
    from . import colored
    return colored.jacobian(u, neq, F0)


def _solve(J, rhs):
    """Newton correction: J du = rhs. Sparse CSC (splu, exact factorisation) or dense (numpy LU)."""
    if sp.issparse(J):
        return splu(J.tocsc()).solve(rhs)
    return np.linalg.solve(J, rhs)


def solve(ftol, method='newton'):
    """Take the Newton iteration from bbb.yl with the scaling bbb.sfscal.

    Returns (ok, counts). ok is True if max|sf*F| <= ftol at the accepted iterate. On return bbb.yl holds the accepted
    (or last) iterate with flag -1, and bbb.yldot holds the residual there.
    """
    if method not in METHODS:
        raise ValueError('newton.solve: method must be one of %s' % (METHODS,))
    jac = _jac_newton if method == 'newton' else _jac_colored

    neq = int(bbb.neq)
    u = np.array(bbb.yl, dtype=float, copy=True)
    sf = np.array(bbb.sfscal[:neq], dtype=float, copy=True)

    nni = nfe = nje = 0
    ok = False
    F = None
    for k in range(MAXIT + 1):
        F = _resid(u, neq)
        nfe += 1
        if float(np.max(np.abs(sf * F))) <= ftol:
            ok = True
            break
        if k == MAXIT:
            break
        J, n_res = jac(u, neq, F)
        nfe += n_res
        nje += 1
        u[:neq] = u[:neq] + _solve(J, -F)
        nni += 1

    # Extra update after the tolerance test passes (24 Dec 2026, Maxim's choice, option 1 of the steady-status gap).
    # The Newton stop test is met at max|sf*F| <= ftol, but the march's steady test is 1e-9, so one more full
    # Newton update brings the endpoint residual down to about 1e-12. F is the residual at the accepted iterate.
    if ok:
        for _ in range(EXTRA_UPDATES):
            J, n_res = jac(u, neq, F)
            nfe += n_res
            nje += 1
            u[:neq] = u[:neq] + _solve(J, -F)
            nni += 1

    u[neq] = -1.0
    bbb.yl[:] = u
    bbb.pandf1(-1, -1, 0, bbb.neq, 0., bbb.yl, bbb.yldot)
    return ok, {'nni': nni, 'nli': 0, 'nfe': nfe, 'nje': nje}
