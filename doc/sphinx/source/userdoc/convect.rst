.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-convect:

A pure convection method
========================

A method to compute a pure convection is defined in the file
:file:`getfem/getfem_convect.h`. The call of the function is::

  getfem::convect(mf, U, mf_v, V, dt, nt, option = CONVECT_EXTRAPOLATION);

where ``mf`` is a variable of type |gf_mf|, ``U`` is a vector which represents the
field to be convected, ``mf_v`` is a |gf_mf| for the velocity field, ``V`` is the
dof vector for the velocity field, ``dt`` is the pseudo time of convection and
``nt`` the number of iterations for the computation of characteristics. ``option`` is an option for the boundary condition where the convection is re-entrant. The possibilities are getfem::CONVECT_EXTRAPOLATION (extrapolation of the field on the nearest element) or getfem::CONVECT_UNCHANGED (no change of the value on the boundary).

The method integrates the partial differential equation

.. math::

   \frac{\partial U}{\partial t} + V\cdot\nabla U = 0,

on the time interval :math:`[0, dt]`.

The method used is of Galerkin-characteristics kind. It is a very simple version,
which is unconditionally stable but rather dissipative. See [ZT1989]_ and also the FreeFem++ documentation of the convect
command.

For the moment, the method only works if ``mf`` is a pure Lagrange finite element method. The principle is to convect the finite element nodes backward by solving the ordinary differential equation:

.. math::

   \frac{d X}{d t} = -V(X),

with an initial condition corresponding to each node. This convection is made in ``nt`` steps. Then the solution is interpolated on
the convected nodes.

To keep the extrapolation inexpensive, the product :math:`dt\times V`
should not be too large.

Note that this method can be used to solve convection dominated problems, by coupling it with a splitting scheme.

