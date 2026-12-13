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
"""  Test of the admissibility brick: 1/x = 1/2 from x = 5, whose first Newton
     step leaves the domain x > 0 (to x = -2.5, a residual still finite, and
     Newton diverging from there). With the brick, the residual out of the
     domain is NaN: the solvers reduce their step and find x = 2. The
     brick adds nothing to the tangent matrix.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)
gf.util_warning_level(0)

m = gf.Mesh('cartesian', [0., 1.], [0., 1.])
mim = gf.MeshIm(m, 2)


def model(admissibility):
    md = gf.Model('real')
    md.add_variable('x', 1)
    md.add_nonlinear_term(mim, '(1/x - 0.5)*Test_x')
    if admissibility:
        md.add_admissibility_brick(mim, 'x')
    md.set_variable('x', [5.])
    return md


md = model(True)
md.assembly('build_all')
K = md.tangent_matrix().full()
md.set_variable('x', [-1.])
md.assembly('build_rhs')
assert np.isnan(md.rhs()).any()                           # out of the domain: NaN
md.set_variable('x', [5.])
md.assembly('build_all')
assert np.allclose(md.tangent_matrix().full(), K)         # (nothing in the matrix)
assert np.isfinite(md.rhs()).all()

options = [['max_res', 1e-12], ['max_res', 1e-12, 'lsearch', 'simplest'],
           ['max_res', 1e-12, 'lsearch', 'basic'], ['max_res', 1e-12, 'lsearch', 'systematic'],
           ['max_res', 1e-12, 'lsearch', 'quadratic'], ['rtol', 1e-12]]
md = model(False)                         # (basic: the first step whole, out of the domain)
try:
    assert not md.solve('max_iter', 30, 'max_res', 1e-12, 'lsearch', 'basic')[1]
except RuntimeError:
    pass
for opts in options:
    md = model(True)                                       # kept in the domain
    nit, converged = md.solve('max_iter', 50, *opts)[:2]
    assert converged and abs(md.variable('x')[0] - 2) < 1e-8, (opts, md.variable('x'))

print('check_admissibility: ok')
