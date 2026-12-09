#!/usr/bin/env python
# -*- coding: utf-8 -*-
# Python GetFEM interface
#
# Copyright (C) 2026 Yves Renard.
#
# This file is a part of GetFEM
#
# GetFEM  is  free software;  you  can  redistribute  it  and/or modify it
# under  the  terms  of the  GNU  Lesser General Public License as published
# by  the  Free Software Foundation;  either version 3 of the License,  or
# (at your option) any later version along with the GCC Runtime Library
# Exception either version 3.1 or (at your option) any later version.
# This program  is  distributed  in  the  hope  that it will be useful,  but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or  FITNESS  FOR  A PARTICULAR PURPOSE.  See the GNU Lesser General Public
# License and GCC Runtime Library Exception for more details.
# You  should  have received a copy of the GNU Lesser General Public License
# along  with  this program.  If not, see https://www.gnu.org/licenses/.
"""  Test of Newton's method with a scaled residual norm (md.solve with
     'rtol', 'atol' or 'methods'): a nonlinear problem (with simplified or
     multiplier Dirichlet conditions), two equations of very different
     scales (a one-way coupling), an internal variable condensed, a scalar
     equation where full Newton steps cycle, an equation without solution,
     a linear model, a tolerance below round-off, the options.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)
gf.util_warning_level(0)

m = gf.Mesh('regular simplices', np.linspace(0, 1, 11), np.linspace(0, 1, 11))
m.set_region(1, m.outer_faces())
mf = gf.MeshFem(m, 1)
mf.set_classical_fem(2)
mim = gf.MeshIm(m, 4)


def nonlinear(multiplier=False):
    """-div((1 + u^2) grad u) = 10, u = 0 on the boundary."""
    md = gf.Model('real')
    md.add_fem_variable('u', mf)
    md.add_nonlinear_term(mim, '(1+u*u)*Grad_u.Grad_Test_u - 10*Test_u')
    if multiplier:
        md.add_Dirichlet_condition_with_multipliers(mim, 'u', mf, 1)
    else:
        md.add_Dirichlet_condition_with_simplification('u', 1)
    return md


for multiplier in (False, True):
    ref = nonlinear(multiplier)
    ref.solve('max_res', 1e-12)
    md = nonlinear(multiplier)
    nit, converged, info = md.solve('rtol', 1e-10)
    assert converged and nit <= 6 and info == ''
    assert np.abs(md.variable('u') - ref.variable('u')).max() < 1e-9


def joule():
    """A, of residuals of order 1e-6, heats T by 1e14 |grad A|^2."""
    md = gf.Model('real')
    md.add_fem_variable('A', mf)
    md.add_fem_variable('T', mf)
    md.add_linear_term(mim, 'Grad_A.Grad_Test_A - 1.2566*Test_A')
    md.add_nonlinear_term(mim, 'Grad_T.Grad_Test_T - 1e14*Norm_sqr(Grad_A)*Test_T')
    md.add_Dirichlet_condition_with_simplification('A', 1)
    md.add_Dirichlet_condition_with_simplification('T', 1)
    return md


ref = joule()        # the reference: A, then T (each one linear)
ref.disable_variable('T')
assert ref.solve('rtol', 1e-12)[1]
ref.enable_variable('T')
ref.disable_variable('A')
assert ref.solve('rtol', 1e-12)[1]
md = joule()
nit, converged, info = md.solve('rtol', 1e-8)
assert converged and nit <= 4
T, Tref = md.variable('T'), ref.variable('T')
assert np.abs(T - Tref).max() < 1e-8 * np.abs(Tref).max()


# an internal variable q = 50 u^3, condensed or not
def internal(condensed):
    md = gf.Model('real')
    md.add_fem_variable('u', mf)
    mimd = gf.MeshImData(mim)
    if condensed:
        md.add_internal_im_variable('q', mimd)
    else:
        md.add_im_variable('q', mimd)
    md.add_nonlinear_term(mim, 'Grad_u.Grad_Test_u + q*Test_u - 10*Test_u'
                               ' + (q - 50*u*u*u)*Test_q')
    md.add_Dirichlet_condition_with_simplification('u', 1)
    return md


ref = internal(False)
assert ref.solve('rtol', 1e-10)[1]
for condensed in (False, True):
    md = internal(condensed)
    nit, converged, info = md.solve('rtol', 1e-10)
    assert converged and nit <= 8 and info == ''
    assert np.abs(md.variable('u') - ref.variable('u')).max() < 1e-12
md = internal(True)  # (the classical solver, with the full rhs corrected)
assert md.solve('max_res', 1e-10)[1]
assert np.abs(md.variable('u') - ref.variable('u')).max() < 1e-12


def scalar(expr, x0):
    md = gf.Model('real')
    md.add_variable('x', 1)
    md.add_nonlinear_term(mim, f'({expr})*Test_x')
    md.set_variable('x', [x0])
    return md


# atan(x) = 1/2 from x = 10: full Newton steps cycle, NLEQ-ERR converges
md = scalar('atan(x) - 0.5', 10.)
nit, converged, info = md.solve('rtol', 1e-10)
assert converged and abs(md.variable('x')[0] - np.tan(0.5)) < 1e-10
md = scalar('atan(x) - 0.5', 10.)
assert not md.solve('rtol', 1e-10, 'methods', 'newton')[1]
md = scalar('atan(x) - 0.5', 10.)
assert md.solve('rtol', 1e-10, 'methods', 'nleq_res')[1]

# no solution
md = scalar('x*x + 1', 1.)
nit, converged, info = md.solve('rtol', 1e-8, 'max_iter', 100)
assert not converged and info.startswith('no convergence') and nit <= 100

# a linear model: one linear solve
md = gf.Model('real')
md.add_fem_variable('u', mf)
md.add_linear_term(mim, 'Grad_u.Grad_Test_u - Test_u')
md.add_Dirichlet_condition_with_simplification('u', 1)
assert md.solve('rtol', 1e-8) == (1, 1, '')

# a tolerance below round-off
md = nonlinear()
nit, converged, info = md.solve('rtol', 1e-30)
assert converged and 'round-off' in info

# an absolute tolerance only
md = nonlinear()
nit, converged, info = md.solve('rtol', 0., 'atol', 1e-6)
assert converged and nit < 6

# options of the classical solver refused
try:
    nonlinear().solve('rtol', 1e-8, 'lsearch', 'basic')
    raise AssertionError('lsearch accepted')
except RuntimeError:
    pass
try:
    nonlinear().solve('methods', 'newton,newtonian')
    raise AssertionError('a bad method accepted')
except RuntimeError:
    pass

print('check_scaled_newton: ok')
