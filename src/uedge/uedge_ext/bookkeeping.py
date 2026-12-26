"""Step bookkeeping that bbb.exmain() / uedriv does around the nonlinear solve (PROTOTYPE_PLAN section 2, phase 0 inventory).

Only exposed UEDGE routines and variables are used (the copy-build exposures of 24 Dec 2026 are listed in
PROTOTYPE_PLAN_ext_exmain.md and bbb.v: sfsetnk, idalg, jac_calc_interface). No UEDGE source is changed by this module.

Python index convention: arrays keep the Fortran index order, e.g. bbb.te[ix, iy], bbb.nist1[istep, ix, iy, ifld],
with 0-based time index istep (Fortran nist1(istep+1, ...)).

Order follows uedriv (odesolve.m) and exmain_f (odesetup.m):
  pre_step:  ijactot = 0 (icntnunk = 0)              [exmain_f, odesetup.m ~6729]
             old-time copies (only if nxold == nx and nyold == ny)   [odesolve.m 130-147]
             ylodt = ylprevc = (1-isyloext)*yl + isyloext*yloext     [odesolve.m 150-153]
             idalg                                    [odesolve.m 155]
             sfsetnk if issfon, icntnunk = 0, isdtsfscal = 0, npes <= 1; else sfscal = 1 if issfon = 0
                                                      [odesolve.m 288-297]
             set_dt(neq, yl, yldot)                   [odesolve.m 299]
             sfsetnk again if isdtsfscal = 1          [odesolve.m 300]
  post_step: iter += 1; convsr_vo, convsr_aux          [odesolve.m 418-422]
             istep_nk, istep, toutlsod if svrpkg = nksol and dtreal < 1e5   [odesolve.m 425-432]
             per-step arrays at istep, with yldnmx from a residual at dtreal = 1e20   [odesolve.m 436-466]
             iwork(10..16) and nni, nli, nfe, nje, npe, nps, ncfl at (1, igrid)   [odesolve.m 401-407]
             exmain_evals += 1 if iterm = 1      [odesolve.m 379]
"""
import numpy as np

from uedge import bbb, com

GRID = 0  # ngrid = 1 in the tests (nni(1, igrid) is written at [0, 0] here)


def _svrpkg():
    """bbb.svrpkg is a character array; Forthon returns it as a list of bytes, e.g. [b'nksol   ']."""
    v = bbb.svrpkg
    if isinstance(v, (list, tuple, np.ndarray)):
        v = v[0] if len(v) else ''
    if isinstance(v, bytes):
        v = v.decode()
    return str(v).strip()


def check_mode():
    """The step replicates only the nksol Newton branch of uedriv (imeth = 1, svrpkg = nksol)."""
    if int(bbb.imeth) != 1:
        raise RuntimeError('ext_exmain: bbb.imeth must be 1 (Newton); got %d' % int(bbb.imeth))
    if _svrpkg() != 'nksol':
        raise RuntimeError("ext_exmain: bbb.svrpkg must be 'nksol'; got %r" % _svrpkg())
    if float(bbb.dtdamp) > 1e-50:
        raise NotImplementedError('ext_exmain: dtdamp > 0 (old/new averaging) is not implemented')
    if int(bbb.nsteps_nk) != 1:
        raise NotImplementedError('ext_exmain: nsteps_nk must be 1 (one call = one step); got %d' % int(bbb.nsteps_nk))


def pre_step(method='newton'):
    neq = int(bbb.neq)

    # uedriv resets these at every call (odesolve.m lines 111, 113, 114)
    bbb.istep = int(bbb.nsteps) - 1
    bbb.istep_nk = 0
    bbb.iter = 0
    # uedriv calls ueinit at every call in the serial branch (odesolve.m line 118). It sets suscal through
    # set_var_norm from the current state, and resets sfscal when icntnunk = 0. Without it suscal goes stale.
    bbb.ueinit()

    if int(bbb.icntnunk) == 0:
        bbb.ijactot = 0

    if int(bbb.nxold) == int(com.nx) and int(bbb.nyold) == int(com.ny):
        bbb.ni0[:] = bbb.nis
        bbb.up0[:] = bbb.ups
        bbb.vy0[:] = bbb.vy
        bbb.ng0[:] = bbb.ngs
        bbb.te0[:] = bbb.tes
        bbb.ti0[:] = bbb.tis
        bbb.phi0[:] = bbb.phis

    # isyloext = 0 gives ylodt = yl; the general form is kept for the same semantics as odesolve.m
    isy = int(bbb.isyloext)
    yl = np.array(bbb.yl, dtype=float, copy=True)
    yle = np.array(bbb.yloext, dtype=float, copy=True)
    ylodt = (1 - isy) * yl + isy * yle
    bbb.ylodt[:neq] = ylodt[:neq]
    bbb.ylprevc[:neq] = ylodt[:neq]

    bbb.idalg()

    if int(bbb.issfon) == 1:
        if int(bbb.icntnunk) == 0 and int(bbb.isdtsfscal) == 0 and int(bbb.npes) <= 1:
            if method == 'colored':
                _sfscal_colored(neq)
            else:
                bbb.sfsetnk(neq, bbb.yl, bbb.suscal, bbb.sfscal)
    else:
        bbb.sfscal[:] = 1.0

    bbb.set_dt(neq, bbb.yl, bbb.yldot)

    if int(bbb.isdtsfscal) == 1:
        bbb.sfsetnk(neq, bbb.yl, bbb.suscal, bbb.sfscal)


def _sfscal_colored(neq):
    """Coloured-method replacement for bbb.sfsetnk (same place in the step: before set_dt, with the previous step's
    dtuse). Builds sfscal from the coloured Jacobian at the start state and sets the side effects sfsetnk sets
    (nufak0, ydt_max0, and the Jacobian build count). The state is restored afterwards."""
    from . import colored, newton
    if int(bbb.isdtsfscal) != 0:
        raise NotImplementedError('coloured method: isdtsfscal = 1 (second sfsetnk after set_dt) is not implemented')
    yl0 = np.array(bbb.yl, dtype=float, copy=True)
    F0 = newton._resid(yl0, neq)
    sf, _ = colored.row_scaling(yl0, neq, F0)
    bbb.sfscal[:neq] = sf
    bbb.ijactot = int(bbb.ijactot) + 1
    bbb.nufak0 = float(bbb.nufak)
    bbb.ydt_max0 = float(com.cutlo)
    newton._resid(yl0, neq)      # restore the derived state at the start state


def post_step(iterm, counts):
    neq = int(bbb.neq)

    bbb.iter = int(bbb.iter) + 1  # iter was reset to 0 in pre_step
    bbb.convsr_vo(-1, -1, bbb.yl)
    bbb.convsr_aux(-1, -1)

    nsteps = int(bbb.nsteps)
    if float(bbb.dtreal) < 1e5:
        bbb.istep_nk = int(bbb.istep_nk) + 1
        bbb.istep = min(int(bbb.istep_nk), nsteps) - 1
        k = int(bbb.istep)
        if k == 0:
            bbb.toutlsod[0] = float(bbb.dtreal)
        else:
            bbb.toutlsod[k] = float(bbb.toutlsod[k - 1]) + float(bbb.dtreal)

    k = int(bbb.istep)  # 0-based slot for Fortran index istep+1
    bbb.nist1[k, :, :, :] = bbb.ni
    bbb.upst1[k, :, :, :] = bbb.up
    bbb.test1[k, :, :] = bbb.te
    bbb.tist1[k, :, :] = bbb.ti
    bbb.ngst1[k, :, :, :] = bbb.ng
    bbb.phist1[k, :, :] = bbb.phi

    _yldnmx(k, neq)

    bbb.istep = k + 1  # odesolve.m line 544: istep = istep + 1 at the end of the pass

    iw = bbb.iwork
    iw[9] = counts['nni']
    iw[10] = counts['nli']
    iw[11] = counts['nfe']
    iw[12] = counts['nje']
    iw[13] = 0  # npe: no preconditioner in the dense Newton step
    iw[14] = 0  # nps
    iw[15] = 0  # ncfl
    bbb.nni[0, GRID] = counts['nni']
    bbb.nli[0, GRID] = counts['nli']
    bbb.nfe[0, GRID] = counts['nfe']
    bbb.nje[0, GRID] = counts['nje']
    bbb.npe[0, GRID] = 0
    bbb.nps[0, GRID] = 0
    bbb.ncfl[0, GRID] = 0

    if int(iterm) == 1:
        bbb.exmain_evals = int(bbb.exmain_evals) + 1
        # exmain_f (odesetup.m 6749-6755, isnintp = 1 by default) saves the accepted state after a success:
        # nxold = nx, then gridseq, which copies the plasma state to nis, ups, ngs, tes, tis, phis. The next
        # ueinit restarts from these saved arrays, so the Python step must do the same.
        bbb.nxold = int(com.nx)
        bbb.nyold = int(com.ny)
        bbb.gridseq()


def _yldnmx(k, neq):
    """Max relative rate of change at the accepted state, as odesolve.m 452-466 (one residual call at dtreal = 1e20)."""
    dtreal_sav = float(bbb.dtreal)
    bbb.dtreal = 1.e20
    y0 = np.zeros(len(bbb.yldot))
    bbb.ffun(neq, 0., bbb.yl, y0)
    bbb.dtreal = dtreal_sav

    yl = np.array(bbb.yl, dtype=float, copy=True)
    cutlo = float(com.cutlo)
    r = np.abs(y0[:neq] / (yl[:neq] + cutlo))
    best = float(r[0])
    ibest = 1  # 1-based, as Fortran
    mask = (np.array(bbb.iseqalg[:neq]) == 0) & (np.array(bbb.icnstr[:neq]) == 1)
    mask[0] = False  # index 1 is always the starting candidate
    if mask.any():
        rm = np.where(mask, r, -np.inf)
        j = int(np.argmax(rm))
        if rm[j] > best:
            best = float(rm[j])
            ibest = j + 1
    bbb.yldnmx[k] = best
    bbb.iyldnmx[k] = ibest
