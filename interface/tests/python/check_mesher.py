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
"""  The GetFEM mesher (Mesh('generate') and Mesh('generate surface')):
     its robustness in 3D, the local sizes of the elements, the meshes of the
     boundary only.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)


def robustness_3d():
  """Robustness of the mesher in 3D: no crack nor hole in the meshes (the
  measure of the boundary of the mesh is the one of the domain) and no
  folded curved element (positive Jacobian determinant at the nodes).
  Each of these cases failed with the cubic initial grid, the strict
  selection of the elements or the plain projection of the nodes."""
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


def local_sizes():
  """Local sizes of the GetFEM mesher (Mesh('generate', ...,
  size_points, sizes, growth)): a square with a hole, finer around the
  hole; the elements there have the size asked for, those far from it
  the global size, and their quality stays good."""
  h, s, growth = 0.1, 0.01, 1.3
  mo = gf.MesherObject('set minus', gf.MesherObject('rectangle', [0, 0], [1, 1]),
                       gf.MesherObject('ball', [0.5, 0.5], 0.15))
  th = np.linspace(0, 2*np.pi, 200, endpoint=False)
  P = np.array([0.5 + 0.15*np.cos(th), 0.5 + 0.15*np.sin(th)])     # the hole, sampled
  m = gf.Mesh('generate', mo, h, 1, np.zeros((2, 0)), P, np.full(P.shape[1], s), growth)
  uniform = gf.Mesh('generate', mo, h, 1)

  def edge_lengths(m):
    """The middles and lengths of the edges of the mesh."""
    X = m.pts()
    E = set()
    for cv in m.cvid():
      p = m.pid_from_cvid(cv)[0]
      E |= {tuple(sorted((p[i], p[j]))) for i in range(3) for j in range(i + 1, 3)}
    E = np.array(sorted(E)).T
    return 0.5*(X[:, E[0]] + X[:, E[1]]), np.linalg.norm(X[:, E[0]] - X[:, E[1]], axis=0)

  C, L = edge_lengths(m)
  d = np.abs(np.hypot(C[0] - 0.5, C[1] - 0.5) - 0.15)        # distance to the hole
  near, far = L[d < 0.005], L[d > (h - s)/(growth - 1) + h]
  print("edges near the hole: %d, mean length %g; far from it: %d, mean %g"
        % (len(near), near.mean(), len(far), far.mean()))
  assert 0.6*s < near.mean() < 1.6*s
  assert 0.75*h < far.mean() < 1.25*h
  assert m.nbcvs() > 2*uniform.nbcvs()
  q = m.quality()
  print("quality: min %g, mean %g" % (q.min(), q.mean()))
  assert q.min() > 0.3 and q.mean() > 0.7

  # a size not smaller than the global one: the same as without sizes
  m2 = gf.Mesh('generate', mo, h, 1, np.zeros((2, 0)), P, np.full(P.shape[1], 2*h))
  assert abs(m2.nbcvs() - uniform.nbcvs()) <= 0.1*uniform.nbcvs()


def surface_meshes():
  """Meshes of the boundary only ('generate surface'): closed (each edge in
  two triangles), with the right area (exact for a polyhedral domain,
  its sharp edges being followed), well shaped triangles and a number
  of triangles corresponding to the size h."""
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


for test in (robustness_3d, local_sizes, surface_meshes):
  test()
