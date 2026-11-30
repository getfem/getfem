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
"""  Meshes of the boundary only ('generate surface'): closed (each edge in
     two triangles), with the right area (exact for a polyhedral domain,
     its sharp edges being followed), well shaped triangles and a number
     of triangles corresponding to the size h.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)
pi = np.pi
MO = gf.MesherObject


def measure(m):
  im = 'IM_TRIANGLE(6)' if m.dim() == 3 else 'IM_GAUSS1D(6)'
  return gf.asm('generic', gf.MeshIm(m, gf.Integ(im)), 0, '1', -1)


def quality(m):
  """Minimum over the (straight) triangles of 4 sqrt(3) area / sum of the
  squared lengths of the edges (1 for an equilateral triangle)."""
  P = m.pts()
  q = 1.
  for cv in range(m.nbcvs()):
    pid = m.pid_from_cvid(cv)[0]
    X = P[:, pid[[0, 2, 5]] if len(pid) == 6 else pid]   # the vertices
    a, b = X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]
    area = 0.5*np.linalg.norm(np.cross(a, b))
    l2 = (a @ a) + (b @ b) + ((b - a) @ (b - a))
    q = min(q, 4*np.sqrt(3)*area/l2)
  return q


def check(name, mo, h, K, exact, tol, nb_ideal=None):
  m = gf.Mesh('generate surface', mo, h, K)
  area, q = measure(m), quality(m)
  free = m.outer_faces().shape[1]
  print('%s, h = %g, K = %d: %d triangles, area %.10g (exact %.10g), '
        'quality %.3f, %d free edges' % (name, h, K, m.nbcvs(), area, exact,
                                         q, free))
  assert m.dim() == 3 and free == 0
  assert abs(area/exact - 1) < tol
  assert q > 0.3
  if nb_ideal:   # number of equilateral triangles of size h
    assert 0.6 < m.nbcvs() / nb_ideal < 1.4
  return m


h = 0.15*(1+1e-6)
eq = np.sqrt(3)/4*h*h
check('cube', MO('rectangle', [0, 0, 0], [1, 1, 1]), h, 1, 6., 1e-10, 6/eq)
# a union with coincident faces, a reentrant edge
check('two boxes', MO('union', MO('rectangle', [0, 0, 0], [1, 1, 0.5]),
                      MO('rectangle', [0, 0, 0], [0.5, 1, 1])),
      h, 1, 5.5, 1e-10, 5.5/eq)
check('ball', MO('ball', [0, 0, 0], 1.), 0.2, 2, 4*pi, 1e-4,
      4*pi/(np.sqrt(3)/4*0.04))
check('torus', MO('torus', 1., 0.35), 0.15, 2, 4*pi**2*0.35, 1e-3)
check('cube minus a ball', MO('set minus', MO('rectangle', [0, 0, 0], [1, 1, 1]),
                              MO('ball', [0.5, 0.5, 1.], 0.35)),
      h, 2, 6 + pi*0.35**2, 1e-3)

# in 2D, a mesh of the boundary curve
m = gf.Mesh('generate surface', MO('ball', [0, 0], 1.), 0.1, 2)
print('circle: %d segments, length %.10g (exact %.10g)'
      % (m.nbcvs(), measure(m), 2*pi))
assert m.dim() == 2 and m.outer_faces().shape[1] == 0
assert abs(measure(m)/(2*pi) - 1) < 1e-4
assert 0.8 < m.nbcvs() / (2*pi/0.1) < 1.2
