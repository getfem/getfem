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
"""The Newton solvers of GetFEM and GetFEM-rs (module getfem_rs) on the same
difficult cases, written in GWFL only (GetFEM-rs has no bricks): the steps
converged, the linear solves, the time.

The cases (see newton_robustness.py; the contact ones in GWFL):
  atan      atan(x) = 1/2 from x = 10.
  cubic     -div((1 + u^2) grad u) = 400.
  obstacle  -Laplacian(u) = f under u <= 0, augmented Lagrangian
            lambda = pos_part(lambda + r u), from u = lambda = 0 (a kink).
  ring      the two-layer hyperelastic ring pressed on a rigid ground,
            augmented Lagrangian on its outer face, 20 steps.
  ring_block  the ring pressed on an elastic block (E = 1e4) by 40 in 20
            steps, contact between the two deformed bodies by raytracing,
            augmented Lagrangian; ring_block_5: in 5 steps; ring_block_soft:
            E = 1e3, by 60 in 4 steps; ring_block_hard: by 80 in 3 steps.
  torsion   a compressible Mooney-Rivlin bar bent and twisted, 10 steps
            (torsion+adm: with the admissibility term det F > 0, GetFEM).
  necking   finite strain plasticity of Simo and Miehe with softening, the
            expressions of GetFEM's brick, 40 steps (necking+adm: with the
            admissibility terms det F > 0 and 1 - 2 ksi > 0, GetFEM).

Usage: python compare_getfem_rs.py [--cases ring,torsion] [--max_iter 100]
"""
import argparse
import importlib
import time

import numpy as np


class Lib:
    """The few calls that differ between GetFEM and GetFEM-rs."""

    def __init__(self, name):
        self.name = name
        self.rs = name == 'getfem_rs'
        self.gf = importlib.import_module(name)
        if not self.rs:
            self.gf.util_trace_level(0)
            self.gf.util_warning_level(0)

    def mesh(self, kind, *args):
        names = {'regular simplices': 'regular_simplices'} if self.rs else {}
        if kind == 'structured':
            return self.gf.Mesh(*(('structured',) if self.rs else ('import', 'structured')), *args)
        return self.gf.Mesh(names.get(kind, kind), *args)

    def mesh_fem(self, m, q, k=None, fem=None):
        mf = self.gf.MeshFem(m, q)
        if fem:
            (mf.set_finite_element if self.rs else mf.set_fem)(self.gf.Fem(fem))
        else:
            (mf.set_classical_finite_element if self.rs else mf.set_classical_fem)(k)
        return mf

    def nb_dof(self, mf):
        return mf.nb_dof() if self.rs else mf.nbdof()

    def model(self):
        return self.gf.Model() if self.rs else self.gf.Model('real')

    def dirichlet(self, md, mim, u, mf, region, data=None):
        f = (md.add_Dirichlet_condition_with_multiplier if self.rs
             else md.add_Dirichlet_condition_with_multipliers)
        return f(mim, u, mf, region, *((data,) if data else ()))

    def convex_points(self, m, cv):
        if self.rs:
            return m.points_of_convex(int(cv))
        P, idx = m.pts_from_cvid([cv])
        return P

    def cvids(self, m):
        return np.arange(m.nb_convexes()) if self.rs else m.cvid()

    def solve(self, md, max_iter):
        """(linear solves, converged, message)."""
        try:
            if self.rs:
                nit, conv, info = md.solve(rtol=1e-8, max_iter=max_iter)
                return int(nit), bool(conv), info.get('message') or info.get('hint') or ''
            nit, conv, msg = md.solve('rtol', 1e-8, 'max_iter', max_iter)
            return int(nit), bool(conv), msg
        except (RuntimeError, ValueError) as e:
            return 0, False, str(e).splitlines()[-1]


# --------------------------------------------------------------------------
# The cases: (md, load(k), steps, keep)
# --------------------------------------------------------------------------

def atan(L):
    m = L.mesh('cartesian', [0., 1.])
    mim = L.gf.MeshIm(m, 1)
    md = L.model()
    md.add_variable('x', 1)
    md.add_nonlinear_term(mim, '(atan(x) - 0.5)*Test_x')
    md.set_variable('x', [10.])
    return md, lambda k: None, 0, (m, mim)


def cubic(L):
    m = L.mesh('regular simplices', np.linspace(0, 1, 11), np.linspace(0, 1, 11))
    m.set_region(1, m.outer_faces())
    mf = L.mesh_fem(m, 1, 2)
    mim = L.gf.MeshIm(m, 4)
    md = L.model()
    md.add_fem_variable('u', mf)
    md.add_nonlinear_term(mim, '(1+u*u)*Grad_u.Grad_Test_u - 400*Test_u')
    L.dirichlet(md, mim, 'u', mf, 1)
    return md, lambda k: None, 0, (m, mf, mim)


def obstacle(L):
    m = L.mesh('regular simplices', np.linspace(0, 1, 21), np.linspace(0, 1, 21))
    m.set_region(1, m.outer_faces())
    mfu, mfl = L.mesh_fem(m, 1, 2), L.mesh_fem(m, 1, 1)
    mim = L.gf.MeshIm(m, 4)
    md = L.model()
    md.add_fem_variable('u', mfu)
    md.add_fem_variable('lambda', mfl)
    md.add_nonlinear_term(mim, 'Grad_u.Grad_Test_u - 40*sin(2*pi*X(1))*sin(pi*X(2))*Test_u'
                               ' + lambda*Test_u + (lambda - pos_part(lambda + u))*Test_lambda')
    L.dirichlet(md, mim, 'u', mfu, 1)
    return md, lambda k: None, 0, (m, mfu, mfl, mim)


def ring_mesh(L, ri=90., t1=5., t2=5., g0=20.):
    """The two-layer ring (inner radius ri, layers t1, t2) at g0 above y = 0:
    its mesh, its regions CONTACT (outer face), DIRICHLET (ends), RING1,
    RING2 (the layers)."""
    CONTACT, DIRICHLET, RING1, RING2 = 1, 3, 11, 12
    m = L.mesh('structured', 'GT="GT_QK(2,2)";ORG=[-1,-1];SIZES=[2,1];NSUBDIV=[64,2]')
    m.set_region(CONTACT, m.outer_faces_with_direction([0., -1.], 0.1))
    left = m.outer_faces_with_direction([-1., 0.], 0.1)
    right = m.outer_faces_with_direction([1., 0.], 0.1)
    m.set_region(DIRICHLET, np.append(left, right, axis=1))
    top = [cv for cv in L.cvids(m) if np.all(L.convex_points(m, cv)[1] > -0.501)]
    m.set_region(RING1, np.array(top))
    m.set_region(RING2, np.array([cv for cv in L.cvids(m) if cv not in set(top)]))
    P = m.pts()
    x, y = P[0].copy(), P[1].copy()          # the strip [-1,1]x[-1,0] bent
    rho = np.where(y >= -0.5, ri - 2*t1*y, ri + t1 - 2*t2*(y + 0.5))
    P[0] = rho*np.sin(np.pi*x/2)
    P[1] = g0 + ri + t1 + t2 - rho*np.cos(np.pi*x/2)
    m.set_pts(P)
    return m


def lame(E, nu):
    return [E*nu/((1+nu)*(1-2*nu)), E/(2*(1+nu))]


NEO_HOOKE = ('((Id(meshdim)+Grad_{u})*(Plane_Strain_Compressible_Neo_Hookean_Ciarlet_PK2'
             '(Grad_{u},{p}))):Grad_Test_{u}')


def ring_block(L, steps=20, E_block=1e4, depth=40.):
    """The ring pressed on an elastic block (260 x 50, neo-Hookean, E_block),
    frictionless contact by raytracing from the ring's outer face to the
    block's top, augmented Lagrangian in the deformed configuration on the
    deformed normal of the ring (as GetFEM's large sliding brick)."""
    g0 = 20.
    CONTACT, DIRICHLET, RING1, RING2 = 1, 3, 11, 12
    TOP, BOTTOM = 5, 7
    mR = ring_mesh(L, g0=g0)
    mB = L.mesh('structured', 'GT="GT_QK(2,2)";ORG=[-130,-50];SIZES=[260,50];NSUBDIV=[52,10]')
    mB.set_region(TOP, mB.outer_faces_with_direction([0., 1.], 0.1))
    mB.set_region(BOTTOM, mB.outer_faces_with_direction([0., -1.], 0.1))
    mfuR, mfl, mfuB = L.mesh_fem(mR, 2, 2), L.mesh_fem(mR, 1, 1), L.mesh_fem(mB, 2, 2)
    mimR, mimB = L.gf.MeshIm(mR, 4), L.gf.MeshIm(mB, 4)
    md = L.model()
    md.add_fem_variable('uR', mfuR)
    md.add_filtered_fem_variable('lam', mfl, CONTACT)
    md.add_fem_variable('uB', mfuB)
    md.add_initialized_data('p1', lame(1e5, 0.3))
    md.add_initialized_data('p2', lame(1e3, 0.3))
    md.add_initialized_data('pB', lame(E_block, 0.3))
    md.add_nonlinear_term(mimR, NEO_HOOKE.format(u='uR', p='p1'), RING1)
    md.add_nonlinear_term(mimR, NEO_HOOKE.format(u='uR', p='p2'), RING2)
    md.add_nonlinear_term(mimB, NEO_HOOKE.format(u='uB', p='pB'))
    md.add_initialized_data('dirichlet', [0., 0.])
    L.dirichlet(md, mimR, 'uR', mfuR, DIRICHLET, 'dirichlet')
    L.dirichlet(md, mimB, 'uB', mfuB, BOTTOM)
    md.add_raytracing_transformation('cont', 5.)
    md.add_master_contact_boundary_to_raytracing_transformation('cont', mB, 'uB', TOP)
    md.add_slave_contact_boundary_to_raytracing_transformation('cont', mR, 'uR', CONTACT)
    md.add_initialized_data('r', 300.)
    n = 'Transformed_unit_vector(Grad_uR, Normal)'      # (outward of the ring)
    g = '(Interpolate(X,cont)+Interpolate(uB,cont)-X-uR).%s' % n
    md.add_nonlinear_term(mimR, 'Interpolate_filter(cont, lam*%s.(Test_uR-Interpolate(Test_uB,cont))'
                                ' + (lam - pos_part(lam - r*%s))*Test_lam/r, 1)'
                                ' + Interpolate_filter(cont, lam*Test_lam/r, 0)' % (n, g), CONTACT)

    def load(k):
        md.set_variable('dirichlet', [0., -g0 - depth*k/steps])
    return md, load, steps, (mR, mB, mfuR, mfl, mfuB, mimR, mimB)


def ring(L, steps=20):
    ri, t1, t2, g0 = 90., 5., 5., 20.        # inner radius, layers, gap
    CONTACT, DIRICHLET, RING1, RING2 = 1, 3, 11, 12
    m = L.mesh('structured', 'GT="GT_QK(2,2)";ORG=[-1,-1];SIZES=[2,1];NSUBDIV=[64,2]')
    m.set_region(CONTACT, m.outer_faces_with_direction([0., -1.], 0.1))
    left = m.outer_faces_with_direction([-1., 0.], 0.1)
    right = m.outer_faces_with_direction([1., 0.], 0.1)
    m.set_region(DIRICHLET, np.append(left, right, axis=1))
    top = [cv for cv in L.cvids(m) if np.all(L.convex_points(m, cv)[1] > -0.501)]
    m.set_region(RING1, np.array(top))
    m.set_region(RING2, np.array([cv for cv in L.cvids(m) if cv not in set(top)]))
    P = m.pts()
    x, y = P[0].copy(), P[1].copy()          # the strip [-1,1]x[-1,0] bent
    rho = np.where(y >= -0.5, ri - 2*t1*y, ri + t1 - 2*t2*(y + 0.5))
    P[0] = rho*np.sin(np.pi*x/2)
    P[1] = g0 + ri + t1 + t2 - rho*np.cos(np.pi*x/2)
    m.set_pts(P)
    mfu, mfl = L.mesh_fem(m, 2, 2), L.mesh_fem(m, 1, 1)
    mim = L.gf.MeshIm(m, 4)
    md = L.model()
    md.add_fem_variable('u', mfu)
    md.add_filtered_fem_variable('lam', mfl, CONTACT)

    def lame(E, nu):
        return [E*nu/((1+nu)*(1-2*nu)), E/(2*(1+nu))]
    md.add_initialized_data('p1', lame(1e5, 0.3))
    md.add_initialized_data('p2', lame(1e3, 0.3))
    for p, rg in (('p1', RING1), ('p2', RING2)):
        md.add_nonlinear_term(mim, '((Id(meshdim)+Grad_u)*(Plane_Strain_Compressible_Neo_Hookean_Ciarlet_PK2'
                                   '(Grad_u,%s))):Grad_Test_u' % p, rg)
    md.add_initialized_data('dirichlet', [0., 0.])
    L.dirichlet(md, mim, 'u', mfu, DIRICHLET, 'dirichlet')
    md.add_initialized_data('r', 300.)   # the ground y = 0: gap X(2)+u(2)
    md.add_nonlinear_term(mim, '-lam*Test_u(2) + (lam - pos_part(lam - r*(X(2)+u(2))))*Test_lam/r',
                          CONTACT)

    def load(k):
        md.set_variable('dirichlet', [0., -g0 - 40.*k/steps])
    return md, load, steps, (m, mfu, mfl, mim)


def torsion(L, steps=10, admissible=False):
    h = 20.
    m = L.mesh('cartesian', np.arange(-0.5, 0.51, 0.5), np.arange(0., h + 0.1, h/4),
               np.arange(-1.5, 1.51, 1.5))
    mfu = L.mesh_fem(m, 3, fem='FEM_QK(3,2)')
    mfd = L.mesh_fem(m, 3, fem='FEM_QK(3,1)')
    mim = L.gf.MeshIm(m, L.gf.Integ('IM_GAUSS_PARALLELEPIPED(3,4)'))
    ftop = m.outer_faces_with_direction([0., 1., 0.], 0.5)
    fbot = m.outer_faces_with_direction([0., -1., 0.], 0.5)
    m.set_region(1, ftop)
    m.set_region(2, fbot)
    m.set_region(3, np.append(ftop, fbot, axis=1))
    md = L.model()
    md.add_fem_variable('u', mfu)
    md.add_initialized_data('params', [1., 1., 2.])
    law = '((Id(meshdim)+Grad_u)*(Compressible_Mooney_Rivlin_PK2(Grad_u,params))):Grad_Test_u'
    if admissible:
        law += ' + Admissible(Det(Id(meshdim)+Grad_u))*Test_u(1)'
    md.add_nonlinear_term(mim, law)
    md.add_fem_data('DirichletData', mfd)
    md.add_Dirichlet_condition_with_penalization(mim, 'u', 1e4, 3, 'DirichletData')
    nodes = mfd.basic_dof_nodes()[:, 0::3]
    i_top = mfd.basic_dof_on_region(1)[0::3] // 3
    i_bot = mfd.basic_dof_on_region(2)[0::3] // 3

    def rotation(A, B, theta):
        n = (np.array(B) - np.array(A))/np.linalg.norm(np.array(B) - np.array(A))
        K = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
        T = np.eye(4)
        T[:3, :3] = np.eye(3) + np.sin(-theta)*K + (1 - np.cos(theta))*K @ K
        T[:3, 3] = np.array(A) - T[:3, :3] @ np.array(A)
        return T

    def load(k):
        if k == 0:
            return
        w, a, b = 3.*k/steps, np.pi, np.pi/2
        if w < 1:
            t1, t2 = w*a, np.sqrt(w)*b
        elif w < 2:
            t1, t2 = (2 - w)*a, w*b
        else:
            t1, t2 = 0., (3 - w)*2*b
        RT = rotation([0, .75*h, 0], [0, .75*h, 1], t1) @ rotation([0, 0, 0], [0, 1, 0], t2)
        RB = rotation([0, .25*h, 0], [0, .25*h, 1], -t1) @ rotation([0, 0, 0], [0, 1, 0], t2).T
        R = np.zeros((3, nodes.shape[1]))
        for ii, M in ((i_top, RT), (i_bot, RB)):
            Q = np.vstack([nodes[:, ii], np.ones(len(ii))])
            R[:, ii] = (M @ Q)[:3] - nodes[:, ii]
        md.set_variable('DirichletData', R.T.flatten())
    return md, load, steps, (m, mfu, mfd, mim)


def simo_miehe(K, G, sigma_y):
    """The GWFL expressions of the finite strain elastoplasticity of Simo
    and Miehe in 2D (plane strain), mixed (displacement u, pressure p,
    plastic multiplier ksi; plastic strain gamma0 and inverse plastic right
    Cauchy-Green tensor invCp0 at the previous step), as built by GetFEM's
    brick (getfem_plasticity.cc): the term, the new plastic strain, the new
    invCp."""
    F = '(Id(2)+Grad_u)'
    J = 'Det' + F
    INVCP0 = ('([[[1,0,0],[0,0,0],[0,0,0]],[[0,0,0],[0,1,0],[0,0,0]],'
              '[[0,0,0],[0,0,0],[0,0,1]],[[0,1,0],[1,0,0],[0,0,0]]].invCp0)')
    F3d = "(Id(3)+[[1,0,0],[0,1,0]]*Grad_u*[[1,0,0],[0,1,0]]')"
    DEVLOGBETR3D = "(Deviator(Logm(%s*%s*%s')))" % (F3d, INVCP0, F3d)
    DEVLOGBETR = ('([[[[1,0],[0,0]],[[0,1],[0,0]],[[0,0],[0,0]]],'
                  '[[[0,0],[1,0]],[[0,0],[0,1]],[[0,0],[0,0]]],'
                  '[[[0,0],[0,0]],[[0,0],[0,0]],[[0,0],[0,0]]]]:%s)' % DEVLOGBETR3D)
    DEVTAUTR = '(%s*%s)' % (G, DEVLOGBETR)
    DEVTAU = '((1-2*ksi)*%s)' % DEVTAUTR
    TAU = '(-p*%s*Id(2)+%s)' % (J, DEVTAU)
    PLAST = '(gamma0+ksi*Norm%s)' % DEVLOGBETR3D
    expr = ('%s:(Grad_Test_u*Inv%s)+(p/(%s)+log(%s)/%s)*Test_p'
            '+(Norm%s-min(%s(%s),Norm%s+1e-12*ksi))*Test_ksi'
            % (TAU, F, K, J, J, DEVTAU, sigma_y, PLAST, DEVTAUTR))
    E = "(Inv%s*Expm(-ksi*%s)*%s)" % (F3d, DEVLOGBETR3D, F3d)
    invcp = ('[[[1,0,0,0.0],[0,0,0,0.5],[0,0,0,0]],[[0,0,0,0.5],[0,1,0,0.0],[0,0,0,0]],'
             "[[0,0,0,0.0],[0,0,0,0.0],[0,0,1,0]]]:(%s*%s*%s')" % (E, INVCP0, E))
    return expr, PLAST, invcp


def necking(L, steps=40, admissible=False):
    """After demo_finite_strain_plasticity.py (the necking of
    newton_robustness.py), the normal Dirichlet condition on the right end
    written with a multiplier."""
    Lx, H = 2*26.667, 2*6.413
    dH = 0.018*H
    E, nu = 206.9e3, 0.29
    sigma_0, sigma_inf, h1, h2 = 0.45e3, 0.715e3, 16.93, -0.012924e3
    m = L.mesh('structured', 'GT="GT_QK(2,2)";ORG=[0,0];SIZES=[%f,%f];NSUBDIV=[20,10]' % (Lx/2, H/2))
    LEFT, RIGHT, BOTTOM = 3, 4, 5
    m.set_region(LEFT, m.outer_faces_with_direction([-1., 0.], 0.1))
    m.set_region(RIGHT, m.outer_faces_with_direction([1., 0.], 0.1))
    m.set_region(BOTTOM, m.outer_faces_with_direction([0., -1.], 0.1))
    P = m.pts()                              # refined at the center, notched
    dy, y0 = 0.2, 0.04
    x0 = y0/dy
    b2 = (1 - dy)/(x0 - 1)**2
    b1 = dy - 2*b2*x0
    b0 = 1 - b1 - b2
    t = 2*np.abs(P[0])/Lx
    P[0] = np.where(t < x0, P[0]*dy, (b0 + b1*t + b2*t**2)*np.sign(P[0])*Lx/2)
    P[1] -= P[1]*dH/(2*H)*(1 + np.cos(2*np.pi*P[0]/Lx))
    m.set_pts(P)
    mf1, mfN = L.mesh_fem(m, 1, 2), L.mesh_fem(m, 2, 2)
    fixed = np.union1d(mfN.basic_dof_on_region(LEFT)[0::2], mfN.basic_dof_on_region(BOTTOM)[1::2])
    mfu = L.gf.MeshFem('partial', mfN, np.setdiff1d(np.arange(mfN.nb_basic_dof()), fixed))
    mfp = L.mesh_fem(m, 1, 1)
    mim = L.gf.MeshIm(m, 5)
    mimd1 = L.gf.MeshImData(mim, -1, [1]) if not L.rs else L.gf.MeshImData(mim, -1, 1)
    mimd4 = L.gf.MeshImData(mim, -1, [4]) if not L.rs else L.gf.MeshImData(mim, -1, 4)
    md = L.model()
    md.add_fem_variable('u', mfu)
    md.add_fem_variable('p', mfp)
    md.add_fem_variable('ksi', mf1)
    md.add_filtered_fem_variable('mult', mf1, RIGHT)
    md.add_im_data('gamma0', mimd1)
    md.add_im_data('invCp0', mimd4)
    md.set_variable('invCp0', np.tile([1., 1., 1., 0.], mimd4.nb_points() if L.rs else mimd4.nbpts()))
    md.add_initialized_data('disp', 0.)
    hard = '({}+{}*(1-exp(-{}*t))+{}*t)'.format(np.sqrt(2/3)*sigma_0, np.sqrt(2/3)*(sigma_inf - sigma_0),
                                                 np.sqrt(2/3)*h1, 2/3*h2)
    if L.rs:
        L.gf.define_gwfl_function('hardening_law', 1, hard)
    else:
        L.gf.asm_define_function('hardening_law', 1, hard)
    K, G = '%.17g' % (E/(3*(1 - 2*nu))), '%.17g' % (E/(2*(1 + nu)))
    expr, plast, invcp = simo_miehe(K, G, 'hardening_law')
    if admissible:
        expr += ' + Admissible(Det(Id(2)+Grad_u))*Test_u(1) + Admissible(1-2*ksi)*Test_ksi'
    md.add_nonlinear_term(mim, expr)
    md.add_nonlinear_term(mim, 'mult*Test_u(1) + (u(1) - disp)*Test_mult', RIGHT)

    def load(k):
        md.set_variable('disp', 5.*k/steps)

    def after(k):
        g, c = md.interpolation(plast, mimd1), md.interpolation(invcp, mimd4)
        md.set_variable('gamma0', g)
        md.set_variable('invCp0', c)
    return md, load, steps, (m, mf1, mfN, mfu, mfp, mim, mimd1, mimd4), after


CASES = {'atan': atan, 'cubic': cubic, 'obstacle': obstacle, 'ring': ring,
         'ring_block': ring_block,
         'ring_block_5': lambda L: ring_block(L, steps=5),
         'ring_block_soft': lambda L: ring_block(L, steps=4, E_block=1e3, depth=60.),
         'ring_block_hard': lambda L: ring_block(L, steps=3, depth=80.),
         'torsion': torsion,
         'torsion+adm': lambda L: torsion(L, admissible=True), 'necking': necking,
         'necking+adm': lambda L: necking(L, admissible=True)}


def run(L, name, max_iter):
    case = CASES[name](L)
    md, load, steps = case[:3]
    after = case[4] if len(case) > 4 else (lambda k: None)
    t, solves, msg = time.time(), [], ''
    for k in range(steps + 1):
        load(k)
        nit, conv, msg = L.solve(md, max_iter)
        solves.append(nit)
        if not conv:
            break
        after(k)
    ok = len(solves) - (not conv)
    return ok, steps + 1, sum(solves), time.time() - t, '' if conv else 'step %d: %s' % (k, msg)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--cases', default=','.join(CASES))
    ap.add_argument('--max_iter', type=int, default=100)
    a = ap.parse_args()
    libs = [Lib('getfem'), Lib('getfem_rs')]
    print('%-12s %-10s %7s %8s %8s  %s' % ('case', 'library', 'steps', 'solves', 'time', 'failure'))
    for name in a.cases.split(','):
        for L in libs:
            if name.endswith('+adm') and L.rs:
                continue                    # (no Admissible in GetFEM-rs)
            ok, n, s, t, why = run(L, name, a.max_iter)
            print('%-12s %-10s %3d/%-3d %8d %7.1fs  %s' % (name, L.name, ok, n, s, t, why[:90]),
                  flush=True)


if __name__ == '__main__':
    main()
