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
#
############################################################################
"""  Meshes of quadrilaterals and hexahedra made by splitting the simplices
     of a mesh (MESH:INIT('parallelepipeds')): conforming (the boundary of
     the mesh is that of the domain), positively oriented, curved like the
     simplices, the regions transferred; a Poisson problem in Q2 on them.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)
pi = np.pi
MO = gf.MesherObject


def measure(m, region=-1):
  d = m.dim()
  im = ('IM_GAUSS_PARALLELEPIPED(%d,6)' % d if 'QK' in m.geotrans()[0].char()
        else 'IM_TRIANGLE(6)' if d == 2 else 'IM_TETRAHEDRON(5)')
  return gf.asm('generic', gf.MeshIm(m, gf.Integ(im)), 0, '1', region)


def jacobians(q):
  """Smallest determinant of the Jacobian at the nodes of a cell, relative
  to its mean on the cell (negative for a cell negatively oriented)."""
  gt = q.geotrans()[0]
  d, K = q.dim(), 2 if gt.char().endswith(',2)') else 1
  fem = gf.Fem('FEM_QK(%d,%d)' % (d, K))       # (its nodes: those of gt)
  R = gt.pts()
  dB = [np.reshape(fem.grad_base_value(R[:, j]), (R.shape[1], d))
        for j in range(R.shape[1])]
  P = q.pts()
  lo = np.inf
  for cv in range(q.nbcvs()):
    X = P[:, q.pid_from_cvid(cv)[0]]
    dets = np.array([np.linalg.det(X @ g) for g in dB])
    lo = min(lo, dets.min() / abs(dets.mean()))
  return lo


for name, mo, h, K, vol, bnd in [
    ('square', MO('rectangle', [0, 0], [1, 1]), 0.1, 1, 1., 4.),
    ('disk', MO('ball', [0, 0], 1.), 0.2, 2, pi, 2*pi),
    ('cube', MO('rectangle', [0, 0, 0], [1, 1, 1]), 0.25, 1, 1., 6.),
    ('ball', MO('ball', [0, 0, 0], 1.), 0.35, 2, 4*pi/3, 4*pi)]:
  m = gf.Mesh('generate', mo, h, K)
  d = m.dim()
  m.set_region(1, m.outer_faces_with_direction([1.] + [0.]*(d-1), 0.3))
  m.set_region(2, [0, 1, 2])
  q = gf.Mesh('parallelepipeds', m)
  q.set_region(3, q.outer_faces())
  v, b, r = measure(q), measure(q, 3), jacobians(q)
  print('%s: %d simplices, %d %s, measure %.8g (exact %.8g), of the '
        'boundary %.8g (exact %.8g), Jacobian ratio %.3f'
        % (name, m.nbcvs(), q.nbcvs(), q.geotrans()[0].char(), v, vol, b,
           bnd, r))
  assert q.nbcvs() == (d+1) * m.nbcvs()
  # the domain of the simplices (curved: the Q2 interpolation of the map of
  # the simplex composed with the multilinear one, of degree 4, is close)
  tol = 1e-10 if K == 1 else 1e-4
  assert abs(v - measure(m)) < tol * vol
  assert abs(v/vol - 1) < 1e-3 and abs(b/bnd - 1) < 1e-3
  assert q.outer_faces().shape[1] == d * m.outer_faces().shape[1]   # conforming
  assert r > 0.1                                # positively oriented, valid
  assert q.region(2).shape[1] == 3 * (d+1)      # the regions
  assert abs(measure(q, 1) - measure(m, 1)) < tol * bnd

# A Poisson problem in Q2 on the curved quadrilaterals of a disk: u harmonic
errors = []
for h in [0.4, 0.2]:
  q = gf.Mesh('parallelepipeds', gf.Mesh('generate', MO('ball', [0, 0], 1.), h, 2))
  q.set_region(1, q.outer_faces())
  mf = gf.MeshFem(q, 1)
  mf.set_fem(gf.Fem('FEM_QK(2,2)'))
  mim = gf.MeshIm(q, gf.Integ('IM_GAUSS_PARALLELEPIPED(2,7)'))
  md = gf.Model('real')
  md.add_fem_variable('u', mf)
  md.add_linear_term(mim, 'Grad(u).Grad(Test_u)')
  md.add_initialized_fem_data('g', mf, mf.eval('np.sin(x)*np.exp(y)', globals()))
  md.add_Dirichlet_condition_with_multipliers(mim, 'u', mf, 1, 'g')
  md.solve('lsolver', 'superlu')
  errors.append(np.sqrt(gf.asm('generic', mim, 0,
                               'sqr(u - sin(X(1))*exp(X(2)))', -1, md)))
print('Poisson, Q2: L2 errors %.3e, %.3e (ratio %.1f)'
      % (errors[0], errors[1], errors[0] / errors[1]))
assert errors[1] < 1e-4 and errors[0] / errors[1] > 6
