"""ext_exmain(): one time step with the external Python solver, replacing bbb.exmain() (PROTOTYPE_PLAN_ext_exmain.md).

Usage:
    from uedge import bbb
    from uedge.uedge_ext import ext_exmain, set_method
    iterm = ext_exmain()                  # default method ('newton', or whatever set_method chose)
    iterm = ext_exmain('colored')         # coloured Jacobian (phase 5, Te-only, iflcore = 0)
    set_method('colored')                 # make 'colored' the default for bbb.exmain() with bbb.isextexmain = 1

Returns bbb.iterm: 1 if the step was accepted, 0 if the Newton iteration did not reach ftol.
Requires bbb.exmain() to have been run once (or the setup done) so that the grid and arrays are set up.
"""
from uedge import bbb

from . import bookkeeping, newton

_default = ['newton']


def set_method(method):
    """Default method for ext_exmain() calls without an argument, including the bridge from bbb.exmain()."""
    if method not in newton.METHODS:
        raise ValueError('set_method: method must be one of %s' % (newton.METHODS,))
    _default[0] = method


def ext_exmain(method=None):
    method = _default[0] if method is None else method
    if method not in newton.METHODS:
        raise ValueError('ext_exmain: method must be one of %s; got %r' % (newton.METHODS, method))

    bookkeeping.check_mode()
    bookkeeping.pre_step(method)
    ok, counts = newton.solve(float(bbb.ftol), method)
    iterm = 1 if ok else 0
    bbb.iterm = iterm
    bookkeeping.post_step(iterm, counts)
    return iterm
