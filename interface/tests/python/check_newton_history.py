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
"""  Test of the history of a nonlinear solve (md.solve(..., 'history')):
     one row per accepted step, its method, residuals, step and counts, for
     the standard solver (step control, line searches) and the scaled one
     (full Newton, NLEQ-ERR, NLEQ-RES).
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
METHOD, RES, SCALED, DX, STEP, LOAD, EVALS, SOLVES = range(8)


def nonlinear():
    """-div((1 + u^2) grad u) = 400, u = 0 on the boundary: damped steps."""
    md = gf.Model('real')
    md.add_fem_variable('u', mf)
    md.add_nonlinear_term(mim, '(1+u*u)*Grad_u.Grad_Test_u - 400*Test_u')
    md.add_Dirichlet_condition_with_multipliers(mim, 'u', mf, 1)
    return md


def check(h, nit, method, scaled):
    assert h.shape == (nit, 8) and np.all(h[:, METHOD] == method)
    assert np.all(h[:, EVALS] >= 1) and np.all(h[:, SOLVES] >= 1)
    assert np.all((h[:, STEP] > 0) & (h[:, STEP] <= 1)) and np.all(h[:, DX] > 0)
    assert h[-1, RES] < 1e-6 * h[0, RES]
    assert np.all(h[:, SCALED] >= 0) if scaled else np.all(h[:, SCALED] == -1)


# Newton with step control ('max_res', 'lsearch' or the line search options)
nit, converged, info, h = nonlinear().solve('max_res', 1e-10, 'history')
assert converged and info == ''
check(h, nit, 1, False)
assert h[0, STEP] < 1 and h[0, EVALS] > 1 and np.all(h[:, LOAD] == 1)
for lsearch in ('simplest', 'basic', 'systematic', 'quadratic'):
    nit, converged, info, h = nonlinear().solve('max_res', 1e-10, 'lsearch', lsearch, 'history')
    assert converged
    check(h, nit, 0, False)
    if lsearch == 'quadratic':          # the step found is taken, after 10 tries at most
        assert h[0, STEP] < 1 and h[:, EVALS].max() <= 11
nit, converged = nonlinear().solve('max_res', 1e-10)    # (no history: as before)
assert converged

# the default: the scaled solver (full Newton, with a watchdog), two outputs
nit, converged = nonlinear().solve()
assert converged
nit, converged, info, h = nonlinear().solve('history')
assert converged and info == ''
check(h, nit, 2, True)

# the scaled solver: one linear solve a full Newton step
nit, converged, info, h = nonlinear().solve('rtol', 1e-10, 'history')
assert converged
check(h, nit, 2, True)
assert np.all(h[:, STEP] == 1) and np.all(h[:, SOLVES] == 1)
nit, converged, info, h = nonlinear().solve('rtol', 1e-10, 'methods', 'nleq_err', 'history')
assert converged
check(h, len(h), 3, True)
assert h[0, STEP] < 0.5 and h[:, SOLVES].sum() == nit     # (with the simplified corrections)
nit, converged, info, h = nonlinear().solve('rtol', 1e-10, 'methods', 'nleq_res', 'history')
assert converged
check(h, nit, 4, True)

# the steps of the methods tried in turn: atan(x) = 1/2 from x = 10
md = gf.Model('real')
md.add_variable('x', 1)
md.add_nonlinear_term(mim, '(atan(x) - 0.5)*Test_x')
md.set_variable('x', [10.])
nit, converged, info, h = md.solve('rtol', 1e-10, 'history')
assert converged and h[0, METHOD] == 2 and h[-1, METHOD] == 3
assert h[:, SOLVES].sum() <= nit

# a linear model: no step
md = gf.Model('real')
md.add_fem_variable('u', mf)
md.add_linear_term(mim, 'Grad_u.Grad_Test_u - Test_u')
md.add_Dirichlet_condition_with_simplification('u', 1)
nit, converged, info, h = md.solve('history')
assert converged and np.size(h) == 0

print('check_newton_history: ok')
