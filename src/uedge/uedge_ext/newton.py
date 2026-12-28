"""Newton iteration for one time step (phase 1 and phase 5 of PROTOTYPE_PLAN_ext_exmain.md).

Two Jacobians:
  'newton'  : full dense Jacobian from jac_calc_interface (the copy-build exposure), rebuilt every iteration.
  'colored' : coloured finite-difference Jacobian (uedge_ext.colored), rebuilt every iteration.

Both use full Newton updates, no line search, the dense LU of the Jacobian, and the stop test max|sf*F| <= ftol
with sf = bbb.sfscal (set in bookkeeping.pre_step). After the test passes, one extra full Newton update is taken
(EXTRA_UPDATES, 24 Dec 2026). Residual flag -1 (time term on); Jacobian flag +1, as nksol uses.

Counts returned: nni (Newton updates), nli (always 0: dense LU), nfe (residual calls, including the Jacobian's),
nje (Jacobian builds), nfac (factorisations), carried (1 if this solve started from the carried factorisation),
retry (1 if a carried start failed and the solve was repeated from the same start with a fresh Jacobian).
"""
import time

import numpy as np
from scipy import sparse as sp
from scipy.linalg import lu_factor, lu_solve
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


# Linear-solve timers (28 Dec 2026), read from Python for --profile. Seconds, accumulated over all Newton solves:
# 'factor' = splu (sparse) or lu_factor (dense) factorisation, 'solve' = triangular solve, 'n' = solves,
# 'nfac' = factorisations. Python-side only; no change to the numerical path.
TIMERS = {'factor': 0.0, 'solve': 0.0, 'n': 0, 'nfac': 0}

# Lagged Jacobian (28 Dec 2026). JAC_EVERY = 1 rebuilds the Jacobian and factorises it on every Newton iteration
# (the original behaviour). JAC_EVERY = k > 1 rebuilds on iterations 0, k, 2k, ... and reuses the factorisation in
# between. A rebuild is also forced when the residual norm does not fall by at least a factor STALL_RATIO from the
# previous iteration.
JAC_EVERY = 1
STALL_RATIO = 0.5
EXTRA_REUSE = False   # True: the extra update after convergence reuses the lagged factorisation (no fresh build)

# Carry the factorisation across solves (28 Dec 2026, option 2). True: a solve starts from the factorisation left by
# the previous solve (same method and size) and does not rebuild at iteration 0. If that start fails, the solve is
# repeated from the same start with a fresh Jacobian (retry). False (default) keeps the original behaviour.
CARRY_ACROSS_STEPS = False
_CARRY = {'lin': None, 'neq': None, 'method': None}


def _factor(J):
    """Factorise J once. Returns a function rhs -> J^-1 rhs (sparse splu or dense lu_factor)."""
    if sp.issparse(J):
        t0 = time.perf_counter()
        lu = splu(J.tocsc())
        TIMERS['factor'] += time.perf_counter() - t0
        TIMERS['nfac'] += 1

        def _sol(rhs):
            t1 = time.perf_counter()
            x = lu.solve(rhs)
            TIMERS['solve'] += time.perf_counter() - t1
            TIMERS['n'] += 1
            return x
        return _sol
    t0 = time.perf_counter()
    lu = lu_factor(J)
    TIMERS['factor'] += time.perf_counter() - t0
    TIMERS['nfac'] += 1

    def _sol(rhs):
        t1 = time.perf_counter()
        x = lu_solve(lu, rhs)
        TIMERS['solve'] += time.perf_counter() - t1
        TIMERS['n'] += 1
        return x
    return _sol


def _solve(J, rhs):
    """Newton correction: J du = rhs (one factorisation, one solve)."""
    return _factor(J)(rhs)


def _pass(ftol, u0, sf, neq, jac, lin0):
    """One Newton pass from u0. lin0: factorisation to start with (None = build at iteration 0).

    Returns (ok, u, lin, counts). lin is the factorisation in use at the end of the pass.
    """
    nni = nfe = nje = nfac = 0
    ok = False
    u = np.array(u0, dtype=float, copy=True)
    lin = lin0
    carried = lin0 is not None
    F = None
    fnorm_prev = None
    stalled = False
    for k in range(MAXIT + 1):
        F = _resid(u, neq)
        nfe += 1
        fnorm = float(np.max(np.abs(sf * F)))
        if fnorm <= ftol:
            ok = True
            break
        if k == MAXIT:
            break
        if fnorm_prev is not None and fnorm > STALL_RATIO * fnorm_prev:
            stalled = True
        # At iteration 0 a carried factorisation is used as it is; the periodic rebuild starts at k = JAC_EVERY.
        periodic = (k % JAC_EVERY == 0) and not (k == 0 and carried)
        if lin is None or stalled or periodic:
            J, n_res = jac(u, neq, F)
            nfe += n_res
            nje += 1
            lin = _factor(J)
            nfac += 1
            stalled = False
        fnorm_prev = fnorm
        u[:neq] = u[:neq] + lin(-F)
        nni += 1

    # Extra update after the tolerance test passes (24 Dec 2026, Maxim's choice, option 1 of the steady-status gap).
    # The Newton stop test is met at max|sf*F| <= ftol, but the march's steady test is 1e-9, so one more full
    # Newton update brings the endpoint residual down to about 1e-12. F is the residual at the accepted iterate.
    # Always uses a fresh Jacobian, whatever JAC_EVERY is, unless EXTRA_REUSE is set (28 Dec 2026): then it reuses the
    # factorisation in use at the end of the loop, if there is one (default False keeps the original behaviour).
    if ok:
        for _ in range(EXTRA_UPDATES):
            if EXTRA_REUSE and lin is not None:
                u[:neq] = u[:neq] + lin(-F)
            else:
                J, n_res = jac(u, neq, F)
                nfe += n_res
                nje += 1
                nfac += 1
                lin = _factor(J)
                u[:neq] = u[:neq] + lin(-F)
            nni += 1

    return ok, u, lin, {'nni': nni, 'nfe': nfe, 'nje': nje, 'nfac': nfac}


def solve(ftol, method='newton'):
    """Take the Newton iteration from bbb.yl with the scaling bbb.sfscal.

    Returns (ok, counts). ok is True if max|sf*F| <= ftol at the accepted iterate. On return bbb.yl holds the accepted
    (or last) iterate with flag -1, and bbb.yldot holds the residual there.
    """
    if method not in METHODS:
        raise ValueError('newton.solve: method must be one of %s' % (METHODS,))
    jac = _jac_newton if method == 'newton' else _jac_colored

    neq = int(bbb.neq)
    u0 = np.array(bbb.yl, dtype=float, copy=True)     # start of this solve (before any residual call)
    sf = np.array(bbb.sfscal[:neq], dtype=float, copy=True)

    carry = (CARRY_ACROSS_STEPS and _CARRY['lin'] is not None
             and _CARRY['neq'] == neq and _CARRY['method'] == method)
    ok, u, lin, cnt = _pass(ftol, u0, sf, neq, jac, _CARRY['lin'] if carry else None)
    cnt['carried'] = 1 if carry else 0
    cnt['retry'] = 0
    if carry and not ok:
        # the carried factorisation did not converge from this start: repeat from the same start, fresh Jacobian
        ok, u, lin, cnt2 = _pass(ftol, u0, sf, neq, jac, None)
        for key in ('nni', 'nfe', 'nje', 'nfac'):
            cnt[key] += cnt2[key]
        cnt['retry'] = 1

    if CARRY_ACROSS_STEPS:
        _CARRY.update(lin=lin, neq=neq, method=method)

    u[neq] = -1.0
    bbb.yl[:] = u
    bbb.pandf1(-1, -1, 0, bbb.neq, 0., bbb.yl, bbb.yldot)
    return ok, {'nni': cnt['nni'], 'nli': 0, 'nfe': cnt['nfe'], 'nje': cnt['nje'], 'nfac': cnt['nfac'],
                'carried': cnt['carried'], 'retry': cnt['retry']}
