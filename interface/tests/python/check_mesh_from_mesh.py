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
"""  Meshes made from a mesh: the mesh of its faces (Mesh('faces')), its
     simplices split into parallelepipeds (Mesh('parallelepipeds')), its
     triangles recombined into quadrilaterals (Mesh('quadrangles')).
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)


def faces():
  """gf.Mesh('faces'): the boundary of 3D meshes (tetrahedra of
  degree 1 and 2, hexahedra, prisms) as surface meshes; their area, the
  points shared, the faces given in an order kept."""
  def area(m):
    mim = gf.MeshIm(m, 0)
    gts, cv2gt = m.geotrans()
    gts = gts if isinstance(gts, list) else [gts]
    for i, gt in enumerate(gts):
      integ = 'IM_TRIANGLE(6)' if 'PK' in gt.char() else 'IM_GAUSS_PARALLELEPIPED(2,6)'
      mim.set_integ(gf.Integ(integ), m.cvid()[np.asarray(cv2gt).ravel() == i])
    return gf.asm_generic(mim, 0, '1', -1)

  def gt_names(m):
    gts = m.geotrans()[0]
    return [g.char() for g in (gts if isinstance(gts, list) else [gts])]

  # a cube of tetrahedra, degree 1: 12 triangles on its boundary, area 6
  m = gf.Mesh('regular simplices', np.linspace(0, 1, 3), np.linspace(0, 1, 3), np.linspace(0, 1, 3))
  outer = m.outer_faces()
  s = gf.Mesh('faces', m)
  assert s.dim() == 3 and s.nbcvs() == outer.shape[1] == 6 * 2 * 4
  assert s.nbpts() == 26                                           # the boundary points only, shared
  assert abs(area(s) - 6) < 1e-12
  assert gt_names(s) == ['GT_PK(2,1)']
  # faces given: in their order (the i-th element is the i-th face)
  top = m.outer_faces_with_direction([0, 0, 1], 0.1)
  s2 = gf.Mesh('faces', m, top[:, ::-1])
  assert s2.nbcvs() == top.shape[1] and abs(area(s2) - 1) < 1e-12
  for i in range(top.shape[1]):
    P = s2.pts(s2.pid_from_cvid(i)[0])
    Q = m.pts(m.pid_in_faces(top[:, ::-1][:, i:i + 1]))
    assert np.allclose(np.sort(P, axis=1), np.sort(Q, axis=1))

  # degree 2 (a ball): curved faces, closer to the sphere
  mo = gf.MesherObject('ball', [0, 0, 0], 1.0)
  for K in (1, 2):
    mb = gf.Mesh('generate', mo, 0.4, K)
    sb = gf.Mesh('faces', mb)
    assert gt_names(sb) == ['GT_PK(2,%d)' % K]
    A = area(sb)
    if K == 1:
      A1 = A
  assert abs(A - 4 * np.pi) < abs(A1 - 4 * np.pi) and abs(A - 4 * np.pi) < 0.02

  # hexahedra (Q1, Q2 and its incomplete version), prisms
  for gt in ('GT_QK(3,1)', 'GT_QK(3,2)', 'GT_Q2_INCOMPLETE(3)', 'GT_PRISM(3,1)'):
    if gt == 'GT_PRISM(3,1)':
      mq = gf.Mesh('prismatic', gf.Mesh('triangles grid', np.linspace(0, 2, 3), np.linspace(0, 1, 2)), 2)
      expected = 2 * (2 + 2 + 1)
    else:
      mq = gf.Mesh('cartesian', np.linspace(0, 1, 3), np.linspace(0, 1, 3), np.linspace(0, 1, 3))
      if gt != 'GT_QK(3,1)':
        mq = gf.Mesh('empty', 3)
        g = gf.GeoTrans(gt)
        mq.add_convex(g, g.pts())
      expected = 6
    sq = gf.Mesh('faces', mq)
    assert abs(area(sq) - expected) < 1e-12, (gt, area(sq))

  print('mesh faces: ok')


def parallelepipeds_and_quadrangles():
  """Meshes of quadrilaterals and hexahedra made by splitting the simplices
  of a mesh (MESH:INIT('parallelepipeds')), and of quadrilaterals made
  by recombining triangles (MESH:INIT('quadrangles')): conforming (the
  boundary of the mesh is that of the domain), positively oriented,
  curved like the simplices, the regions transferred; a Poisson problem
  in Q2 on them."""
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

  def angle_deviation(q):
    """The largest deviation of the angles of each quadrilateral from the
    right angle, in degrees."""
    P, out = q.pts(), []
    for cv in range(q.nbcvs()):
      pid = q.pid_from_cvid(cv)[0]
      K = int(round(np.sqrt(len(pid)))) - 1
      X = P[:, [pid[0], pid[K], pid[-1], pid[-1-K]]]   # counterclockwise
      dev = 0.
      for j in range(4):
        u, v = X[:, (j+1) % 4] - X[:, j], X[:, (j+3) % 4] - X[:, j]
        c = u @ v / np.linalg.norm(u) / np.linalg.norm(v)
        dev = max(dev, abs(np.degrees(np.arccos(c)) - 90))
      out.append(dev)
    return np.array(out)

  # Quadrilaterals by recombination: a disk (curved) and a plate with a hole
  for name, mo, h, area, length in [
      ('disk', MO('ball', [0, 0], 1.), 0.2, pi, 2*pi),
      ('plate', MO('set minus', MO('rectangle', [0, 0], [2, 1]),
                   MO('ball', [1, 0.5], 0.25)), 0.1, 2 - pi/16, 6 + pi/2)]:
    m = gf.Mesh('generate', mo, h, 2)
    q = gf.Mesh('quadrangles', m)
    q.set_region(3, q.outer_faces())
    dev = angle_deviation(q)
    print('%s: %d triangles, %d quadrilaterals, area %.8g (exact %.8g), '
          'perimeter %.8g (exact %.8g), Jacobian ratio %.3f, deviation of '
          'the angles: max %.0f, mean %.0f degrees'
          % (name, m.nbcvs(), q.nbcvs(), measure(q), area, measure(q, 3),
             length, jacobians(q), dev.max(), dev.mean()))
    assert 2*m.nbcvs() < q.nbcvs() <= 3*m.nbcvs()   # 4 per pair, 3 per triangle
    assert q.outer_faces().shape[1] == 2 * m.outer_faces().shape[1]  # conforming
    assert abs(measure(q)/area - 1) < 1e-3 and abs(measure(q, 3)/length - 1) < 1e-3
    assert jacobians(q) > 0.1 and dev.max() < 70 and dev.mean() < 25

  # The regions: no recombination across an interface, the regions followed
  m = gf.Mesh('generate', MO('rectangle', [0, 0], [1, 1]), 0.1, 1)
  P = m.pts()
  left = [cv for cv in range(m.nbcvs())
          if P[0, m.pid_from_cvid(cv)[0]].mean() < 0.5]
  m.set_region(2, left)
  m.set_region(3, m.outer_faces(left))
  q = gf.Mesh('quadrangles', m)
  assert abs(measure(q, 2) - measure(m, 2)) < 1e-12
  assert abs(measure(q, 3) - measure(m, 3)) < 1e-12
  q.set_region(4, q.outer_faces(q.region(2)[0]))   # the sides of the left cells
  assert abs(measure(q, 4) - measure(m, 3)) < 1e-12
  print('regions: area %.6g, length of the sides %.6g' % (measure(q, 2),
                                                          measure(q, 3)))

  # A Poisson problem in Q2 on the recombined quadrilaterals of a disk
  errors = []
  for h in [0.4, 0.2]:
    q = gf.Mesh('quadrangles', gf.Mesh('generate', MO('ball', [0, 0], 1.), 2*h, 2))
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
  print('Poisson, Q2, recombined: L2 errors %.3e, %.3e (ratio %.1f)'
        % (errors[0], errors[1], errors[0] / errors[1]))
  assert errors[0] / errors[1] > 6


for test in (faces, parallelepipeds_and_quadrangles):
  test()
