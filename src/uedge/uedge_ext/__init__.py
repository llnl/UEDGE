"""uedge_ext: external Python time step for UEDGE, a replacement for bbb.exmain().

Exports ext_exmain(), set_method() and set_linsolve(). See PROTOTYPE_PLAN_ext_exmain.md in the Claude_UEDGE folder for the plan and phases.
"""
from .step import ext_exmain, set_method
from .linsolve import set_linsolve

__all__ = ['ext_exmain', 'set_method', 'set_linsolve']
