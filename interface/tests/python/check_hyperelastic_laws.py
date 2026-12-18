#!/usr/bin/env python
# -*- coding: utf-8 -*-
# Python GetFEM interface
#
# Copyright (C) 2026-2026 Yves Renard.
#
# This file is a part of GetFEM
#
# GetFEM  is  free software;  you  can  redistribute  it  and/or modify it
# under  the  terms  of the  GNU  Lesser General Public License as published
# by  the  Free Software Foundation;  either version 2.1 of the License,  or
# (at your option) any later version.
# This program  is  distributed  in  the  hope  that it will be useful,  but
# WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or  FITNESS  FOR  A PARTICULAR PURPOSE.  See the GNU Lesser General Public
# License for more details.
# You  should  have received a copy of the GNU Lesser General Public License
# along  with  this program;  if not, write to the Free Software Foundation,
# Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301, USA.
#
############################################################################
"""  Check of the hyperelastic laws of GWFL: the residual given by the PK2
  tensor is the derivative of the potential, and the tangent (including the
  derivative with respect to a parameter depending on a variable) agrees
  with finite differences.
"""
import numpy as np

import getfem as gf

gf.util_trace_level(1)

LAWS = [  # (name, dimension, parameters)
  ('Saint_Venant_Kirchhoff', 3, [1.2, 0.8]),
  ('Plane_Strain_Saint_Venant_Kirchhoff', 2, [1.2, 0.8]),
  ('Generalized_Blatz_Ko', 3, [1., 1., 1.5, -0.5, 1.5]),
  ('Ciarlet_Geymonat', 3, [1.2, 0.8, 0.2]),
  ('Plane_Strain_Ciarlet_Geymonat', 2, [1.2, 0.8, 0.2]),
  ('Incompressible_Mooney_Rivlin', 3, [0.6, 0.3]),
  ('Plane_Strain_Compressible_Mooney_Rivlin', 2, [0.6, 0.3, 1.5]),
  ('Incompressible_Neo_Hookean', 3, [0.6]),
  ('Compressible_Neo_Hookean', 3, [0.6, 1.5]),
  ('Plane_Strain_Compressible_Neo_Hookean_Bonet', 2, [1.2, 0.8]),
  ('Compressible_Neo_Hookean_Ciarlet', 3, [1.2, 0.8]),
]

rng = np.random.default_rng(1)

for law, N, params in LAWS:
  m = gf.Mesh('regular simplices', *[np.linspace(0, 1, 3)] * N)
  mf = gf.MeshFem(m, N); mf.set_classical_fem(2)
  mfp = gf.MeshFem(m, 1); mfp.set_classical_fem(1)
  mim = gf.MeshIm(m, 4)
  md = gf.Model('real')
  md.add_fem_variable('u', mf)
  md.add_fem_variable('p', mfp)
  x = mf.basic_dof_nodes()               # smooth displacement, det(F) > 0
  U = 0.1 * (rng.uniform(-1, 1, (N, N)) @ x + np.sin(3 * x[::-1]))
  md.set_variable('u', U[np.arange(mf.nbdof()) % N, np.arange(mf.nbdof())])
  md.set_variable('p', 0.1 * rng.random(mfp.nbdof()))
  md.add_initialized_data('params', params)
  P = '[%s]' % ';'.join(['params(1)*(1+p)'] + ['params(%d)' % (i + 1)
                                              for i in range(1, len(params))])
  if len(params) == 1: P = 'params*(1+p)'

  W = '%s_potential(Grad_u, %s)' % (law, P)
  R = '((Id(meshdim)+Grad_u)*%s_PK2(Grad_u, %s)):Grad_Test_u' % (law, P)
  S = '(%s_sigma(Grad_u, %s)-%s_PK2(Grad_u, %s)):Id(meshdim)' % (law, P, law, P)

  dW = gf.asm('generic', mim, 1, W, -1, md)
  r = gf.asm('generic', mim, 1, R, -1, md)
  I = slice(md.interval_of_variable('u')[0], md.interval_of_variable('u')[0]
            + md.interval_of_variable('u')[1])
  if np.abs(dW[I] - r[I]).max() > 1e-11 * np.abs(r).max():
    print('%s: the residual is not the derivative of the potential' % law)
    exit(1)
  if abs(gf.asm('generic', mim, 0, S, -1, md)) > 1e-14:
    print('%s: sigma and PK2 differ' % law); exit(1)

  # tangent of the potential against finite differences of its derivative
  x0 = md.from_variables()
  d = rng.standard_normal(x0.size)
  h = 1e-6
  md.to_variables(x0 + h * d); g1 = gf.asm('generic', mim, 1, W, -1, md)
  md.to_variables(x0 - h * d); g2 = gf.asm('generic', mim, 1, W, -1, md)
  md.to_variables(x0)
  K = gf.asm('generic', mim, 2, W, -1, md).full()
  fd = (g1 - g2) / (2 * h)
  err = np.abs(K @ d - fd).max() / np.abs(fd).max()
  print('%-44s tangent / finite differences: %.1e' % (law, err))
  if err > 1e-6:
    print('%s: wrong tangent' % law); exit(1)
