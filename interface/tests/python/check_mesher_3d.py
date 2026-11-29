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
"""  Robustness of the mesher in 3D: no crack nor hole in the meshes (the
     measure of the boundary of the mesh is the one of the domain) and no
     folded curved element (positive Jacobian determinant at the nodes).
     Each of these cases failed with the cubic initial grid, the strict
     selection of the elements or the plain projection of the nodes.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)
pi = np.pi


def measures(m):
  mim = gf.MeshIm(m, gf.Integ('IM_TETRAHEDRON(5)'))
  m.set_region(1, m.outer_faces())
  return gf.asm('generic', mim, 0, '1', -1), gf.asm('generic', mim, 0, '1', 1)


def min_jacobian_ratio(m):
  """Minimum over the elements of the ratio between the smallest Jacobian
  determinant at the nodes of the element and the one of the straight
  element (the elements are all GT_PK(3,2))."""
  gt = gf.GeoTrans('GT_PK(3,2)')
  R = gt.pts()                                   # nodes, reference element
  x, y, z = R
  one = np.ones_like(x)
  V = np.array([one, x, y, z, x*x, x*y, x*z, y*y, y*z, z*z]).T
  C = np.linalg.inv(V)                           # basis = monomials @ C
  # gradients of the monomials at the nodes: (node, monomial, direction)
  zero = np.zeros_like(x)
  dM = np.array([[zero, zero, zero], [one, zero, zero], [zero, one, zero],
                 [zero, zero, one], [2*x, zero, zero], [y, x, zero],
                 [z, zero, x], [zero, 2*y, zero], [zero, z, y],
                 [zero, zero, 2*z]]).transpose(2, 0, 1)
  dB = np.einsum('kmd,mb->kbd', dM, C)           # (node, basis, direction)
  P = m.pts()
  ratio = np.inf
  for cv in range(m.nbcvs()):
    X = P[:, m.pid_from_cvid(cv)[0]]             # 3 x 10
    J = np.einsum('ib,kbd->kid', X, dB)          # Jacobians at the nodes
    d = np.linalg.det(J)
    E = X[:, [2, 5, 9]] - X[:, [0]]              # vertices 0, 2, 5, 9
    ratio = min(ratio, d.min() / np.linalg.det(E))
  return ratio


# A cube, meshed with few points: the Delaunay triangulation of a cubic
# grid is degenerate and the removal of its flat tetrahedra left cracks.
for h in [0.3, 0.2*(1+1e-6)]:
  m = gf.Mesh('generate', gf.MesherObject('rectangle', [0, 0, 0], [1, 1, 1]), h, 1)
  vol, area = measures(m)
  print('cube, h = %g: volume %g (exact 1), area %g (exact 6), quality %g'
        % (h, vol, area, m.quality().min()))
  assert abs(vol - 1) < 1e-10 and abs(area - 6) < 1e-10
  assert m.quality().min() > 0.2

# An extruded L shaped profile
L = np.array([[0, 0], [0, 1], [0.5, 1], [0.5, 0.5], [1, 0.5], [1, 0]], float).T
m = gf.Mesh('generate', gf.MesherObject('extrusion', gf.MesherObject('polygon', L),
                                        0, 0.5), 0.2*(1+1e-6), 1)
vol, area = measures(m)
print('extruded L: volume %g (exact 0.375), area %g (exact 3.5)' % (vol, area))
assert abs(vol - 0.375) < 1e-10 and abs(area - 3.5) < 1e-10

# A torus, degree 2: the projection of the nodes on its saddle shaped
# inner part folded some tetrahedra having two faces on the boundary.
m = gf.Mesh('generate', gf.MesherObject('torus', 1., 0.35), 0.25, 2)
vol, area = measures(m)
r = min_jacobian_ratio(m)
print('torus: volume %g (exact %g), area %g (exact %g), Jacobian ratio %g'
      % (vol, 2*pi**2*0.35**2, area, 4*pi**2*0.35, r))
assert r > 0.03
assert abs(vol / (2*pi**2*0.35**2) - 1) < 2e-3
assert abs(area / (4*pi**2*0.35) - 1) < 2e-3

# A plate with a hole, extruded: elements with a face on the hole were
# removed because their center of gravity was in the hole by the sag of
# that face.
mo = gf.MesherObject('extrusion', gf.MesherObject('set minus',
                     gf.MesherObject('rectangle', [0., 0.], [2., 1.]),
                     gf.MesherObject('ball', [1., 0.5], 0.3)), 0., 0.5)
m = gf.Mesh('generate', mo, 0.15*1.000001, 2)
vol, area = measures(m)
exact_vol, exact_area = 0.5*(2 - pi*0.09), 2*(2 - pi*0.09) + 0.5*(6 + 2*pi*0.3)
print('extruded plate with a hole: volume %g (exact %g), area %g (exact %g)'
      % (vol, exact_vol, area, exact_area))
assert abs(vol / exact_vol - 1) < 1e-4 and abs(area / exact_area - 1) < 1e-4
assert min_jacobian_ratio(m) > 0.03
