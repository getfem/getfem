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
     brick adds nothing to the tangent matrix. Then the GWFL function
     Admissible in the term of a law.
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

# the GWFL function Admissible in the term of a law, on a vector variable:
# the residual NaN for an inverted element, the tangent matrix unchanged
m2 = gf.Mesh('regular simplices', np.linspace(0, 1, 4), np.linspace(0, 1, 4))
mf = gf.MeshFem(m2, 2)
mf.set_classical_fem(2)
mim2 = gf.MeshIm(m2, 4)
law = '((Id(meshdim)+Grad_u)*(Saint_Venant_Kirchhoff_PK2(Grad_u,[1;1]))):Grad_Test_u'
U = np.zeros(mf.nbdof())
U[0::2] = -2*mf.basic_dof_nodes()[0, 0::2]                   # det F = -1
res, mat = [], []
for expr in (law, law + ' + Admissible(Det(Id(meshdim)+Grad_u))*Test_u.[1;0]'):
    md = gf.Model('real')
    md.add_fem_variable('u', mf)
    md.add_nonlinear_term(mim2, expr)
    md.set_variable('u', U)
    md.assembly('build_all')
    res.append(md.rhs())
    mat.append(md.tangent_matrix().full())
assert np.isfinite(res[0]).all() and np.isnan(res[1]).any()
assert np.isfinite(mat[1]).all() and np.allclose(mat[0], mat[1])

# a term reduced to a NaN constant is kept (not taken for an equal one)
md = gf.Model('real')
md.add_variable('x', 1)
md.set_variable('x', [-3.])
assert np.isnan(gf.asm('generic', mim, 1, '2*Test_x + log(x)*Test_x', -1, md)).all()

print('check_admissibility: ok')
