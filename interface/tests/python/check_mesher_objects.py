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
"""  The geometries of the GetFEM mesher (MesherObject): polygons (with
     curved sides), ellipses, ellipsoids, extrusions and revolutions, placed
     objects, the distance to them and the projection on them; the
     measures of the meshes generated.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(0)


def polygons():
  """The 'polygon' mesher object: measures of the generated meshes (non
  convex polygons, with curved sides, one of them extruded)."""
  def measures(m, integ):
    mim = gf.MeshIm(m, gf.Integ(integ))
    m.set_region(1, m.outer_faces())
    return gf.asm('generic', mim, 0, '1', -1), gf.asm('generic', mim, 0, '1', 1)

  # L shaped domain, vertices given clockwise
  L = np.array([[0, 0], [0, 1], [0.5, 1], [0.5, 0.5], [1, 0.5], [1, 0]]).T
  m = gf.Mesh('generate', gf.MesherObject('polygon', L), 0.1, 1)
  area, perimeter = measures(m, 'IM_TRIANGLE(6)')
  print('L: area %g (exact 0.75), perimeter %g (exact 4)' % (area, perimeter))
  assert abs(area - 0.75) < 1e-8 and abs(perimeter - 4) < 1e-8

  # Star with ten vertices (counterclockwise)
  a = 2*np.pi*np.arange(10)/10
  r = np.where(np.arange(10) % 2, 0.45, 1.)
  S = np.array([r*np.cos(a), r*np.sin(a)])
  m = gf.Mesh('generate', gf.MesherObject('polygon', S), 0.1, 1)
  area, perimeter = measures(m, 'IM_TRIANGLE(6)')
  exact_area = 5*np.sin(2*np.pi/10)*0.45
  exact_perimeter = 10*np.linalg.norm(S[:, 1] - S[:, 0])
  print('star: area %g (exact %g), perimeter %g (exact %g)'
        % (area, exact_area, perimeter, exact_perimeter))
  assert abs(area - exact_area) < 1e-8 and abs(perimeter - exact_perimeter) < 1e-8

  # Curved sides: cubic Bezier curves (a column of NaN: a straight side).
  # A unit square whose right side is an S and whose top side bulges.
  def bezier_outline(V, C, n=4000):
    """Points along the boundary (exact area and length by Green's formula
    and the sum of the chords, for n large)."""
    pts = []
    for j in range(V.shape[1]):
      A, B = V[:, j], V[:, (j+1) % V.shape[1]]
      if np.isnan(C[0, j]):
        pts.append(A[None, :])
      else:
        t = np.linspace(0, 1, n, endpoint=False)[:, None]; s = 1 - t
        pts.append(s**3*A + 3*s*s*t*C[0:2, j] + 3*s*t*t*C[2:4, j] + t**3*B)
    Q = np.vstack(pts); R = np.roll(Q, -1, axis=0)
    return (0.5*np.sum(Q[:, 0]*R[:, 1] - R[:, 0]*Q[:, 1]),
            np.sum(np.linalg.norm(R - Q, axis=1)))

  V = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float).T
  C = np.full((4, 4), np.nan)
  C[:, 1] = [1.3, 0.3, 0.7, 0.7]       # right side: an S
  C[:, 2] = [0.7, 1.4, 0.3, 1.4]       # top side: a bulge
  exact_area, exact_perimeter = bezier_outline(V, C)
  m = gf.Mesh('generate', gf.MesherObject('polygon', V, C), 0.1, 2)
  area, perimeter = measures(m, 'IM_TRIANGLE(6)')
  print('curved square: area %g (exact %g), perimeter %g (exact %g)'
        % (area, exact_area, perimeter, exact_perimeter))
  assert abs(area - exact_area) < 1e-5 and abs(perimeter - exact_perimeter) < 1e-4

  # the same, without curved side: the polygon
  m = gf.Mesh('generate', gf.MesherObject('polygon', V, np.full((4, 4), np.nan)), 0.2, 1)
  area, perimeter = measures(m, 'IM_TRIANGLE(6)')
  assert abs(area - 1) < 1e-8 and abs(perimeter - 4) < 1e-8

  # extruded
  m = gf.Mesh('generate', gf.MesherObject('extrusion', gf.MesherObject('polygon', V, C),
                                          0, 0.5), 0.15, 2)
  vol, area = measures(m, 'IM_TETRAHEDRON(5)')
  print('extruded curved square: volume %g (exact %g)' % (vol, 0.5*exact_area))
  assert abs(vol - 0.5*exact_area) < 1e-3


def ellipse():
  """The 'ellipse' mesher object: area and perimeter of a mesh of
  an inclined ellipse with an elliptic hole."""
  a, b, angle = 1.0, 0.5, 0.4
  E = gf.MesherObject('ellipse', [0.2, -0.1], a, b, angle)
  H = gf.MesherObject('ellipse', [0.2, -0.1], 0.2, 0.3)
  m = gf.Mesh('generate', gf.MesherObject('set minus', E, H), 0.08, 3)
  mim = gf.MeshIm(m, gf.Integ('IM_TRIANGLE(10)'))
  m.set_region(1, m.outer_faces())
  area = gf.asm('generic', mim, 0, '1', -1)
  perimeter = gf.asm('generic', mim, 0, '1', 1)

  def ellipse_perimeter(a, b):
    t = np.linspace(0, 2*np.pi, 200001)
    trapezoid = getattr(np, "trapezoid", None) or np.trapz    # (NumPy < 2: trapz)
    return trapezoid(np.hypot(a*np.sin(t), b*np.cos(t)), t)

  exact_area = np.pi*(a*b - 0.2*0.3)
  exact_perimeter = ellipse_perimeter(a, b) + ellipse_perimeter(0.2, 0.3)
  print('ellipse: area %g (exact %g), perimeter %g (exact %g)'
        % (area, exact_area, perimeter, exact_perimeter))
  assert abs(area - exact_area) < 1e-3 and abs(perimeter - exact_perimeter) < 1e-3


def ellipsoids():
  """The 'ellipsoid' mesher object: volume and area of a mesh of an
  inclined ellipsoid with a spherical hole, and of a spheroid."""
  trapezoid = getattr(np, "trapezoid", None) or np.trapz    # (NumPy < 2: trapz)

  def ellipsoid_area(a, b, c, n=300):          # (relative error 1e-5)
    u = np.linspace(0, np.pi, n)
    v = np.linspace(0, 2*np.pi, 2*n)
    U, V = np.meshgrid(u, v, indexing="ij")
    Xu = np.stack([a*np.cos(U)*np.cos(V), b*np.cos(U)*np.sin(V), -c*np.sin(U)])
    Xv = np.stack([-a*np.sin(U)*np.sin(V), b*np.sin(U)*np.cos(V), 0*U])
    J = np.linalg.norm(np.cross(Xu, Xv, axis=0), axis=0)
    return trapezoid(trapezoid(J, v, axis=1), u)

  def measures(obj, h):
    m = gf.Mesh('generate', obj, h, 2)
    mim = gf.MeshIm(m, gf.Integ('IM_TETRAHEDRON(6)'))
    m.set_region(1, m.outer_faces())
    return gf.asm('generic', mim, 0, '1', -1), gf.asm('generic', mim, 0, '1', 1)

  # an ellipsoid turned about z, less a ball
  a, b, c, th, r = 1.0, 0.6, 0.35, 0.5, 0.15
  axes = np.array([[np.cos(th), -np.sin(th), 0.], [np.sin(th), np.cos(th), 0.], [0., 0., 1.]])
  E = gf.MesherObject('ellipsoid', [0.1, 0.2, -0.1], [a, b, c], axes)
  H = gf.MesherObject('ball', [0.3, 0.3, -0.1], r)
  volume, area = measures(gf.MesherObject('set minus', E, H), 0.12)
  exact_volume = 4/3*np.pi*(a*b*c - r**3)
  exact_area = ellipsoid_area(a, b, c) + 4*np.pi*r**2
  print('ellipsoid: volume %g (exact %g), area %g (exact %g)' % (volume, exact_volume, area, exact_area))
  assert abs(volume - exact_volume) < 3e-4 and abs(area - exact_area) < 2e-3*exact_area

  # a spheroid (two equal semi-axes), along the axes
  volume, area = measures(gf.MesherObject('ellipsoid', [0., 0., 0.], [0.5, 0.5, 0.8]), 0.12)
  exact_volume, exact_area = 4/3*np.pi*0.5*0.5*0.8, ellipsoid_area(0.5, 0.5, 0.8)
  print('spheroid: volume %g (exact %g), area %g (exact %g)' % (volume, exact_volume, area, exact_area))
  assert abs(volume - exact_volume) < 3e-4 and abs(area - exact_area) < 2e-3*exact_area


def revolution():
  """The 'revolution' mesher object: volume and area of the generated
  mesh (the extrusions: in polygons(), and in check_mesher.py)."""
  def measures(m):
    mim = gf.MeshIm(m, gf.Integ('IM_TETRAHEDRON(5)'))
    m.set_region(1, m.outer_faces())
    return gf.asm('generic', mim, 0, '1', -1), gf.asm('generic', mim, 0, '1', 1)

  # Revolution about z of a rectangle in the (r, z) plane: a thick tube
  tube = gf.MesherObject('revolution',
                         gf.MesherObject('rectangle', [1., 0.], [1.5, 1.]))
  m = gf.Mesh('generate', tube, 0.2, 2)
  vol, area = measures(m)
  exact_vol = np.pi*(1.5**2 - 1.)
  exact_area = 2.*np.pi*(1.5 + 1.) + 2.*exact_vol
  print('revolution: volume %g (exact %g), area %g (exact %g)'
        % (vol, exact_vol, area, exact_area))
  assert abs(vol - exact_vol) < 1e-2 and abs(area - exact_area) < 5e-2


def placed():
  """The 'placed' mesher object (a rigid motion): an extrusion
  placed in an oblique plane, a 2D rectangle turned; volume, area and
  position of the generated meshes."""
  c = 1. / np.sqrt(2.)

  # A 1 x 0.5 rectangle extruded by 0.2, placed with its origin at (1, 2, 3),
  # its x axis along (1, 1, 0) and its y axis along z: the extrusion goes
  # along x ^ y = (1, -1, 0) / sqrt(2)
  e = gf.MesherObject('extrusion', gf.MesherObject('rectangle', [0., 0.], [1., 0.5]), 0., 0.2)
  p = gf.MesherObject('placed', e, [1., 2., 3.], [1., 1., 0.], [0., 0., 1.])
  m = gf.Mesh('generate', p, 0.05, 1)
  mim = gf.MeshIm(m, gf.Integ('IM_TETRAHEDRON(2)'))
  m.set_region(1, m.outer_faces())
  vol = gf.asm('generic', mim, 0, '1', -1)
  area = gf.asm('generic', mim, 0, '1', 1)
  P = m.pts()
  print('placed extrusion: volume %g (exact 0.1), area %g (exact 1.6)' % (vol, area))
  print('  points in [%s], [%s]' % (P.min(axis=1), P.max(axis=1)))
  assert abs(vol - 0.1) < 2e-3 and abs(area - 1.6) < 2e-2
  assert np.allclose(P.min(axis=1), [1., 2. - 0.2*c, 3.], atol=1e-6)
  assert np.allclose(P.max(axis=1), [1. + 1.2*c, 2. + c, 3.5], atol=1e-6)

  # In 2D: a rectangle turned by 30 degrees about (1, 1)
  t = np.pi / 6.
  r2 = gf.MesherObject('placed', gf.MesherObject('rectangle', [0., 0.], [2., 1.]),
                       [1., 1.], [np.cos(t), np.sin(t)])
  m = gf.Mesh('generate', r2, 0.1, 1)
  mim = gf.MeshIm(m, gf.Integ('IM_TRIANGLE(2)'))
  area = gf.asm('generic', mim, 0, '1', -1)
  print('placed rectangle: area %g (exact 2)' % area)
  assert abs(area - 2.) < 1e-6


def distance_and_projection():
  """The 'distance' and 'project' of a mesher object: the nodes of
  the boundary of a refined mesh projected on the geometry (a square
  with a hole, a ball), the area and volume then closer to the exact ones."""
  mo = gf.MesherObject('set minus', gf.MesherObject('rectangle', [0, 0], [1, 1]),
                       gf.MesherObject('ball', [0.5, 0.5], 0.2))
  d = mo.distance(np.array([[0.5, 0.5, 0.0, 0.5], [0.5, 0.71, 0.0, 1.5]]))
  assert np.allclose(d, [0.2, -0.01, 0.0, 0.5])
  Q = mo.project(np.array([[0.69, 0.0, 0.5], [0.29, 0.5, 1.2]]))   # on the hole, on a side, on the top
  u = np.array([0.19, -0.21]) / np.hypot(0.19, 0.21)
  assert np.allclose(Q, [[0.5 + 0.2*u[0], 0.0, 0.5], [0.5 + 0.2*u[1], 0.5, 1.0]])

  def measure(m):
    mim = gf.MeshIm(m, gf.Integ('IM_TRIANGLE(6)' if m.dim() == 2 else 'IM_TETRAHEDRON(5)'))
    mf = gf.MeshFem(m, 1)
    mf.set_fem(gf.Fem('FEM_PK(%d,1)' % m.dim()))
    return gf.asm_generic(mim, 0, '1', -1, 'u', 1, mf, np.zeros(mf.nbdof()))

  def refined_and_projected(mo, h):
    m = gf.Mesh('generate', mo, h, 1)
    m.refine()
    before = measure(m)
    P = m.pts()
    B = m.pid_in_faces(m.outer_faces())
    P[:, B] = mo.project(P[:, B])
    m.set_pts(P)
    assert np.abs(mo.distance(m.pts()[:, B])).max() < 1e-10
    return before, measure(m)

  exact = 1 - np.pi * 0.2**2
  before, after = refined_and_projected(mo, 0.1)
  print("square with a hole: area %g refined, %g projected (exact %g)" % (before, after, exact))
  assert abs(after - exact) < 0.3 * abs(before - exact)

  ball = gf.MesherObject('ball', [0, 0, 0], 1)
  before, after = refined_and_projected(ball, 0.4)
  print("ball: volume %g refined, %g projected (exact %g)" % (before, after, 4 * np.pi / 3))
  assert abs(after - 4 * np.pi / 3) < 0.5 * abs(before - 4 * np.pi / 3)


for test in (polygons, ellipse, ellipsoids, revolution, placed, distance_and_projection):
  test()
