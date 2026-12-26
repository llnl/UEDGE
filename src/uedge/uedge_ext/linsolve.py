"""Choice of linear solver for the coloured Newton step (sparse LU or dense LU).

'dense'  : the coloured Jacobian is assembled as a dense neq x neq array and solved with numpy.linalg.solve.
           This is the reference path used before the sparse option was added.
'sparse' : the coloured Jacobian is assembled as a scipy.sparse CSC matrix on the topology pattern, and solved with
           scipy.sparse.linalg.splu. The factorisation is exact, so the iterates agree with 'dense' to roundoff.

The default is 'sparse' (24 Dec 2026, after the one-step and check C tests passed; decision: sparse becomes the default
after the checks). The newton method (full Jacobian from jac_calc_interface) always uses dense LU.
"""

LINSOLVES = ('dense', 'sparse')
_state = {'linsolve': 'sparse'}


def set_linsolve(name):
    """Choose the linear solver for the coloured method: 'dense' or 'sparse'."""
    if name not in LINSOLVES:
        raise ValueError('set_linsolve: name must be one of %s; got %r' % (LINSOLVES, name))
    _state['linsolve'] = name


def get_linsolve():
    return _state['linsolve']
