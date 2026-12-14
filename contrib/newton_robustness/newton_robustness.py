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
"""Robustness of the Newton solver of GetFEM on difficult cases.

Each case is solved over its load path with md.solve (the default solver,
or the options given), and compared with the reference results
(newton_robustness_ref.json): a step that converged in the reference and no
longer converges, or a case that costs much more linear solves, is a
regression. To be run before and after a change of the nonlinear solvers.

The cases:
  atan     atan(x) = 1/2 from x = 10: full Newton diverges (one step).
  cubic    -div((1 + u^2) grad u) = 400: full Newton overshoots (one step).
  obstacle -Laplacian(u) = f under u <= 0 (basic contact brick, as
           contrib/xfem_contact), from u = 0, on the kink of the
           complementarity: no step along the first Newton direction
           decreases the residual (one step).
  ring     a two-layer hyperelastic ring pressed on a block, contact in
           large deformations (large sliding contact, augmented
           Lagrangian), 20 steps: the residual rises at each change of
           contact status.
  torsion  a compressible Mooney-Rivlin bar bent and twisted, 10 steps:
           full Newton inverts elements (det F <= 0).
  necking  finite strain plasticity with softening (Simo-Miehe), necking of
           a bar in tension, 40 steps: the plastic multiplier leaves its
           domain (1 - 2 ksi > 0); the late steps need a load substepping
           (not converged in the reference from some step on).

Usage:
  python newton_robustness.py [--quick] [--cases ring,torsion]
                              [--options "lsearch,simplest,alpha min,0.15"]
                              [--substeps 6] [--update]
  --quick    the cases atan, cubic, obstacle and torsion only (also when the
             environment variable NEWTON_ROBUSTNESS_QUICK is set: make check)
  --options  options of md.solve, separated by commas (numbers converted),
             for instance to compare another strategy with the reference
  --substeps a step that does not converge cut into substeps, halved up to
             this number of times (as the transient solver of GetFEM Lab; the
             reference is without)
  --update   write the results as the new reference
"""
import argparse
import json
import os
import sys
import time

import numpy as np

import getfem as gf

gf.util_trace_level(0)
gf.util_warning_level(0)

REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'newton_robustness_ref.json')
MAX_ITER = 100          # cap on the linear solves of one step
SLOWER = 1.5            # a case is slower beyond SLOWER x its reference solves (+ 5)


# --------------------------------------------------------------------------
# The cases: each returns (md, load(step), after(step), steps); step 0 is
# the initial state (solved too).
# --------------------------------------------------------------------------

def atan():
    md = gf.Model('real')
    md.add_variable('x', 1)
    mim = gf.MeshIm(gf.Mesh('cartesian', [0., 1.]), 1)    # (an integral on [0, 1])
    md.add_nonlinear_term(mim, '(atan(x) - 0.5)*Test_x')
    md.set_variable('x', [10.])
    return md, lambda k, keep=mim: None, lambda k: None, 0


def cubic():
    m = gf.Mesh('regular simplices', np.linspace(0, 1, 11), np.linspace(0, 1, 11))
    m.set_region(1, m.outer_faces())
    mf = gf.MeshFem(m, 1)
    mf.set_classical_fem(2)
    mim = gf.MeshIm(m, 4)
    md = gf.Model('real')
    md.add_fem_variable('u', mf)
    md.add_nonlinear_term(mim, '(1+u*u)*Grad_u.Grad_Test_u - 400*Test_u')
    md.add_Dirichlet_condition_with_multipliers(mim, 'u', mf, 1)
    return md, lambda k, keep=(m, mf, mim): None, lambda k: None, 0


def obstacle():
    m = gf.Mesh('regular simplices', np.linspace(0, 1, 21), np.linspace(0, 1, 21))
    m.set_region(1, m.outer_faces())
    mfu, mfm = gf.MeshFem(m, 1), gf.MeshFem(m, 1)
    mfu.set_classical_fem(2)
    mfm.set_classical_fem(1)
    mim = gf.MeshIm(m, 4)
    md = gf.Model('real')
    md.add_fem_variable('u', mfu)
    md.add_linear_term(mim, 'Grad_u.Grad_Test_u - 40*sin(2*pi*X(1))*sin(pi*X(2))*Test_u')
    md.add_Dirichlet_condition_with_multipliers(mim, 'u', mfu, 1)
    md.add_variable('mult_n', mfm.nbdof())
    md.add_initialized_data('r', [1.])
    md.add_initialized_data('gap', [0.])
    md.set('add_basic_contact_brick', 'u', 'mult_n', 'r',      # B u <= 0
           gf.asm_mass_matrix(mim, mfm, mfu), 'gap')
    return md, lambda k, keep=(m, mfu, mfm, mim): None, lambda k: None, 0


def ring(steps=20):
    """After demo_elastic_ring_contact.py: the ring moved down by 40 after
    closing its initial gap of 20."""
    ri, t1, t2, g0 = 90., 5., 5., 20.        # inner radius, layers, gap
    lx, ly = 260., 50.                       # block
    CONTACT_R, DIRICHLET_R, CONTACT_B, DIRICHLET_B, RING1, RING2 = 1, 3, 5, 7, 11, 12

    def lame(E, nu):
        return [E*nu/((1+nu)*(1-2*nu)), E/(2*(1+nu))]

    mR = gf.Mesh('import', 'structured',
                 'GT="GT_QK(2,2)";ORG=[-1,-1];SIZES=[2,1];NSUBDIV=[64,2]')
    mB = gf.Mesh('import', 'structured',
                 'GT="GT_QK(2,2)";ORG=[%f,%f];SIZES=[%f,%f];NSUBDIV=[52,10]'
                 % (-lx/2, -ly, lx, ly))
    fR = mR.outer_faces()
    nR = mR.normal_of_faces(fR)
    mR.set_region(CONTACT_R, fR[:, np.nonzero(nR[1] < -0.95)[0]])
    mR.set_region(DIRICHLET_R, fR[:, np.nonzero(np.abs(nR[0]) > 0.99)[0]])
    P = mR.pts()
    cv = mR.cvid()
    pid, idx = mR.pid_from_cvid(cv)
    top = [c for i, c in enumerate(cv) if np.all(P[1, pid[idx[i]:idx[i+1]]] > -0.501)]
    mR.set_region(RING1, np.array(top, ndmin=2))
    mR.set_region(RING2, np.array(np.setdiff1d(cv, top), ndmin=2))
    x, y = P[0].copy(), P[1].copy()          # the strip [-1,1]x[-1,0] bent
    inner = y >= -0.5
    rho = np.where(inner, ri - 2*t1*y, ri + t1 - 2*t2*(y + 0.5))
    P[0] = rho*np.sin(np.pi*x/2)
    P[1] = g0 + ri + t1 + t2 - rho*np.cos(np.pi*x/2)
    mR.set_pts(P)
    fB = mB.outer_faces()
    nB = mB.normal_of_faces(fB)
    mB.set_region(CONTACT_B, fB[:, np.nonzero(nB[1] > 0.95)[0]])
    mB.set_region(DIRICHLET_B, fB[:, np.nonzero(nB[1] < -0.95)[0]])

    mfuR, mflR, mfuB = gf.MeshFem(mR, 2), gf.MeshFem(mR, 2), gf.MeshFem(mB, 2)
    mfuR.set_classical_fem(2)
    mflR.set_classical_fem(1)
    mfuB.set_classical_fem(2)
    mimR, mimB = gf.MeshIm(mR, 4), gf.MeshIm(mB, 4)

    md = gf.Model('real')
    md.add_fem_variable('uR', mfuR)
    md.add_filtered_fem_variable('lambda_ring', mflR, CONTACT_R)
    md.add_fem_variable('uB', mfuB)
    law = 'neo Hookean Ciarlet'
    md.add_initialized_data('params_ring1', lame(1e5, 0.3))
    md.add_initialized_data('params_ring2', lame(1e3, 0.3))
    md.add_initialized_data('params_block', lame(1e8, 0.))
    md.add_nonlinear_elasticity_brick(mimR, 'uR', law, 'params_ring1', RING1)
    md.add_nonlinear_elasticity_brick(mimR, 'uR', law, 'params_ring2', RING2)
    md.add_nonlinear_elasticity_brick(mimB, 'uB', law, 'params_block')
    md.add_initialized_data('dirichlet_ring', [0., 0.])
    md.add_Dirichlet_condition_with_multipliers(mimR, 'uR', mfuR, DIRICHLET_R, 'dirichlet_ring')
    md.add_initialized_data('dirichlet_block', [0., 0.])
    md.add_Dirichlet_condition_with_multipliers(mimB, 'uB', mfuB, DIRICHLET_B, 'dirichlet_block')
    md.add_initialized_data('r', 300.)
    md.add_initialized_data('alpha', 1.)
    md.add_initialized_data('f', 0.)
    ibc = md.add_integral_large_sliding_contact_brick_raytracing('r', 5., 'f', 'alpha', 0)
    md.add_slave_contact_boundary_to_large_sliding_contact_brick(ibc, mimR, CONTACT_R, 'uR', 'lambda_ring')
    md.add_master_contact_boundary_to_large_sliding_contact_brick(ibc, mimB, CONTACT_B, 'uB')

    keep = (mR, mB, mfuR, mflR, mfuB, mimR, mimB)

    def load(k, keep=keep):              # (keep: the objects alive)
        md.set_variable('dirichlet_ring', [0., -g0 - 40.*k/steps])
    return md, load, lambda k: None, steps


def torsion(steps=10):
    """After demo_nonlinear_elasticity.py: a bar bent and twisted by its
    ends (penalized Dirichlet condition), in `steps` steps of w = 3 step /
    steps (the demo: 40)."""
    h = 20.
    m = gf.Mesh('cartesian', np.arange(-0.5, 0.51, 0.5), np.arange(0., h + 0.1, h/4),
                np.arange(-1.5, 1.51, 1.5))
    mfu = gf.MeshFem(m, 3)
    mfu.set_fem(gf.Fem('FEM_QK(3,2)'))
    mfd = gf.MeshFem(m, 1)
    mfd.set_fem(gf.Fem('FEM_QK(3,1)'))
    mim = gf.MeshIm(m, gf.Integ('IM_GAUSS_PARALLELEPIPED(3,4)'))
    ftop = m.outer_faces_with_direction([0., 1., 0.], 0.5)
    fbot = m.outer_faces_with_direction([0., -1., 0.], 0.5)
    m.set_region(1, ftop)
    m.set_region(2, fbot)
    m.set_region(3, np.append(ftop, fbot, axis=1))
    md = gf.Model('real')
    md.add_fem_variable('u', mfu)
    md.add_initialized_data('params', [1., 1., 2.])
    md.add_finite_strain_elasticity_brick(mim, 'Compressible Mooney Rivlin', 'u', 'params')
    md.add_fem_data('DirichletData', mfd, 3)
    md.add_Dirichlet_condition_with_penalization(mim, 'u', 1e4, 3, 'DirichletData')
    P = mfd.basic_dof_nodes()
    i_top, i_bot = mfd.basic_dof_on_region(1), mfd.basic_dof_on_region(2)

    def rotation(A, B, theta):
        """The rotation of angle theta around the axis (A, B), homogeneous."""
        n = (np.array(B) - np.array(A))/np.linalg.norm(np.array(B) - np.array(A))
        K = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
        R = np.eye(3) + np.sin(-theta)*K + (1 - np.cos(theta))*K @ K
        T = np.eye(4)
        T[:3, :3] = R
        T[:3, 3] = np.array(A) - R @ np.array(A)
        return T

    def load(k, keep=(m, mfu, mim)):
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
        R = np.zeros((3, mfd.nbdof()))
        for ii, M in ((i_top, RT), (i_bot, RB)):
            Q = np.vstack([P[:, ii], np.ones(len(ii))])
            R[:, ii] = (M @ Q)[:3] - P[:, ii]
        md.set_variable('DirichletData', R)
    return md, load, lambda k: None, steps


def necking(steps=40):
    """After demo_finite_strain_plasticity.py: a quarter of a bar with a
    slight notch, stretched by 10 (the demo: 200 steps)."""
    L, H = 2*26.667, 2*6.413
    dH = 0.018*H
    E, nu = 206.9e3, 0.29
    sigma_0, sigma_inf, h1, h2 = 0.45e3, 0.715e3, 16.93, -0.012924e3
    m = gf.Mesh('import', 'structured',
                'GT="GT_QK(2,2)";ORG=[0,0];SIZES=[%f,%f];NSUBDIV=[20,10]' % (L/2, H/2))
    f = m.outer_faces()
    n = m.normal_of_faces(f)
    LEFT, RIGHT, BOTTOM = 3, 4, 5
    m.set_region(LEFT, f[:, np.nonzero(n[0] < -0.95)[0]])
    m.set_region(RIGHT, f[:, np.nonzero(n[0] > 0.95)[0]])
    m.set_region(BOTTOM, f[:, np.nonzero(n[1] < -0.95)[0]])
    P = m.pts()                              # refined at the center, notched
    dy, y0 = 0.2, 0.04
    x0 = y0/dy
    b2 = (1 - dy)/(x0 - 1)**2
    b1 = dy - 2*b2*x0
    b0 = 1 - b1 - b2
    t = 2*np.abs(P[0])/L
    P[0] = np.where(t < x0, P[0]*dy, (b0 + b1*t + b2*t**2)*np.sign(P[0])*L/2)
    P[1] -= P[1]*dH/(2*H)*(1 + np.cos(2*np.pi*P[0]/L))
    m.set_pts(P)
    mf1, mfN = gf.MeshFem(m, 1), gf.MeshFem(m, 2)
    mf1.set_classical_fem(2)
    mfN.set_classical_fem(2)
    fixed = np.union1d(mfN.basic_dof_on_region(LEFT)[0::2], mfN.basic_dof_on_region(BOTTOM)[1::2])
    mfu = gf.MeshFem('partial', mfN, np.setdiff1d(np.arange(mfN.nb_basic_dof()), fixed))
    mfp = gf.MeshFem(m, 1)
    mfp.set_classical_fem(1)
    mim = gf.MeshIm(m, 5)
    mimd1, mimd4 = gf.MeshImData(mim, -1, [1]), gf.MeshImData(mim, -1, [4])
    md = gf.Model('real')
    md.add_fem_variable('u', mfu)
    md.add_fem_variable('p', mfp)
    md.add_fem_variable('ksi', mf1)
    md.add_im_data('gamma0', mimd1)
    md.add_im_data('invCp0', mimd4)
    md.set_variable('invCp0', np.tile([1, 1, 1, 0], mimd4.nbpts()))
    md.add_fem_data('dirichlet_data', mf1)
    ibdir = md.add_normal_Dirichlet_condition_with_multipliers(mim, 'u', mf1, RIGHT, 'dirichlet_data')
    gf.asm_define_function('hardening_law', 1, '({}+{}*(1-exp(-{}*t))+{}*t)'.format(
        np.sqrt(2/3)*sigma_0, np.sqrt(2/3)*(sigma_inf - sigma_0), np.sqrt(2/3)*h1, 2/3*h2))
    K, mu = '%.17g' % (E/(3*(1 - 2*nu))), '%.17g' % (E/(2*(1 + nu)))
    args = ('Simo_Miehe', 'displacement_and_plastic_multiplier_and_pressure',
            'u', 'ksi', 'p', 'gamma0', 'invCp0', K, mu, 'hardening_law')
    md.add_finite_strain_elastoplasticity_brick(mim, *args)
    mfm = md.mesh_fem_of_variable(md.mult_varname_Dirichlet(ibdir))
    X = mfm.basic_dof_nodes()[0]

    def load(k, keep=(m, mfu, mfp, mim, mimd1, mimd4)):
        md.set_variable('dirichlet_data', 10./L/steps*k*X)

    def after(k):
        md.finite_strain_elastoplasticity_next_iter(mim, *args)
    return md, load, after, steps


CASES = {'atan': atan, 'cubic': cubic, 'obstacle': obstacle, 'ring': ring,
         'torsion': torsion, 'necking': necking}
QUICK = ('atan', 'cubic', 'obstacle', 'torsion')


# --------------------------------------------------------------------------

def solve(md, options):
    """md.solve: (linear solves, converged, message)."""
    try:
        out = md.solve('max_iter', MAX_ITER, *options)
    except RuntimeError as e:               # (a failed linear solve...)
        out = (0, False, str(e).splitlines()[-1])
    return int(out[0]), bool(out[1]), out[2] if len(out) > 2 else ''


def cut(md, load, after, k, options, halvings):
    """The load step from k-1 to k in substeps, halved at each failure (at
    most `halvings` times), doubled again after two successes (as the
    transient solver of GetFEM Lab). Returns (converged, linear solves,
    substeps)."""
    tau, h, level, n, easy, nit = k - 1, 0.5, 1, 0, 0, 0
    while True:
        last = tau + h >= k - 1e-9
        if last:
            h = k - tau
        x = md.from_variables().copy()
        load(tau + h)
        s, converged, _ = solve(md, options)
        nit += s
        if not converged:
            md.to_variables(x)
            level, easy = level + 1, 0
            if level > halvings:
                return False, nit, n
            h /= 2
            continue
        tau, n, easy = tau + h, n + 1, easy + 1
        if last:
            return True, nit, n
        after(tau)
        if easy >= 2 and level > 1:
            h, level, easy = 2 * h, level - 1, 0


def run(name, options, halvings=0):
    """Solve the case over its load path (a step that does not converge cut
    into substeps, if halvings); stops at the first step that does not
    converge. Returns {'solves': [per step], 'converged': steps converged,
    'steps': steps, 'time': s}."""
    md, load, after, steps = CASES[name]()
    t, solves = time.time(), []
    for k in range(steps + 1):
        x = md.from_variables().copy()
        load(k)
        nit, converged, message = solve(md, options)
        if not converged and halvings and k > 0:
            md.to_variables(x)
            converged, more, n = cut(md, load, after, k, options, halvings)
            nit += more
            message = 'cut into %d substeps' % n if converged else 'not even in substeps'
        solves.append(nit)
        print('  %-8s step %3d: %s %4d linear solves%s'
              % (name, k, 'ok' if converged else 'NO', nit,
                 ('  ' + message) if message else ''), flush=True)
        if not converged:
            break
        after(k)
    return {'solves': solves, 'converged': len(solves) - (not converged),
            'steps': steps + 1, 'time': round(time.time() - t, 1)}


def option_list(text):
    def value(s):
        try:
            return int(s)
        except ValueError:
            try:
                return float(s)
            except ValueError:
                return s
    return [value(s.strip()) for s in text.split(',')] if text else []


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--cases', default='')
    ap.add_argument('--options', default='')
    ap.add_argument('--substeps', type=int, default=0)
    ap.add_argument('--update', action='store_true')
    a = ap.parse_args()
    quick = a.quick or 'NEWTON_ROBUSTNESS_QUICK' in os.environ
    names = a.cases.split(',') if a.cases else (QUICK if quick else list(CASES))
    options = option_list(a.options)
    ref = json.load(open(REF)) if os.path.exists(REF) else {}
    results, regressions = {}, []
    for name in names:
        r = results[name] = run(name, options, a.substeps)
        line = '%-8s %3d/%d steps, %5d linear solves, %6.1f s' % (
            name, r['converged'], r['steps'], sum(r['solves']), r['time'])
        if name in ref:
            f = ref[name]
            line += '   (reference: %d/%d steps, %d linear solves)' % (
                f['converged'], f['steps'], sum(f['solves']))
            if r['converged'] < f['converged']:
                regressions.append('%s: step %d no longer converges' % (name, r['converged']))
            else:
                n = f['converged']
                now, before = sum(r['solves'][:n]), sum(f['solves'][:n])
                if now > SLOWER*before + 5:
                    regressions.append('%s: %d linear solves for the steps of the '
                                       'reference instead of %d' % (name, now, before))
        print(line, flush=True)
    if a.update:
        ref.update(results)
        with open(REF, 'w') as f:
            json.dump(ref, f, indent=1)
        print('reference written:', REF)
    elif regressions:
        print('REGRESSIONS:\n  ' + '\n  '.join(regressions))
        sys.exit(1)
    print('newton_robustness: ok')


if __name__ == '__main__':
    main()
