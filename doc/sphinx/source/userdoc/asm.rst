.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-asm:

Some standard assembly procedures
=================================

Procedures defined in the file :file:`getfem/getfem_assembling.h` allow the
assembly of stiffness matrices, mass matrices and boundary conditions for a small
number of classical partial differential equation problems. All the procedures
have vector and matrix template parameters, so that they can be used with any matrix library. They are implemented with the generic weak form language (GWFL, see :ref:`ud-gasm-high`) and are given for convenience: any of them can be replaced by a direct use of GWFL.

CAUTION: The assembly procedures do not clear the matrix/vector at the beginning of the assembly, so that several assembly operations can be performed on the same matrix/vector. Consequently, one has to clear the matrix/vector before the first assembly operation.


Laplacian (Poisson) problem
---------------------------

An assembly procedure is defined to solve the problem:

.. math::

   -\mbox{div}(a(x)\cdot\mbox{grad}(u(x))) &= f(x)\ \mbox{ in }\Omega,  \\
   u(x) & = U(x)\ \mbox{ on }\Gamma_D, \\
   \frac{\partial u}{\partial\eta}(x) & = F(x)\ \mbox{ on }\Gamma_N,

where :math:`\Omega` is an open domain of arbitrary dimension, :math:`\Gamma_{D}`
and :math:`\Gamma_{N}` are parts of the boundary of :math:`\Omega`, :math:`u(x)`
is the unknown, :math:`a(x)` is a given coefficient, :math:`f(x)` is a given
source term, :math:`U(x)` the prescribed value of :math:`u(x)` on
:math:`\Gamma_{D}` and :math:`F(x)` is the prescribed normal derivative of
:math:`u(x)` on :math:`\Gamma_{N}`. The function to be called to assemble the
stiffness matrix is::

  getfem::asm_stiffness_matrix_for_laplacian(SM, mim, mfu, mfd, A);

where

* ``SM`` is a matrix of any type having the right dimension (i.e.
  ``mfu.nb_dof()``),

* ``mim`` is a variable of type |gf_mim| defining the integration method used,

* ``mfu`` is a variable of type |gf_mf| and should define the finite element
  method for the solution,

* ``mfd`` is a variable of type |gf_mf| (possibly equal to ``mfu``) describing the
  finite element method on which the coefficient :math:`a(x)` is defined,

* ``A`` is the (real or complex) vector of the values of this coefficient on each
  degree of freedom of ``mfd``.

Both |mf| should be defined on the same mesh (i.e. ``&mfu.linked_mesh() ==
&mfd.linked_mesh()``).

It is important to pay attention to the fact that the integration methods stored
in ``mim``, used to compute the elementary matrices, have to be of
sufficient order. The order has to be determined from the polynomial
degrees of the elements of ``mfu`` and ``mfd``, and of the geometric transformations in
nonlinear cases. For example, with linear geometric transformations, if ``mfu``
is a :math:`P_{K}` FEM, and ``mfd`` is a :math:`P_{L}` FEM, the integration method
has to be of order :math:`\geq 2(K-1) + L`, since the elementary integrals
computed during the assembly of ``SM`` are
:math:`\int\nabla\varphi_i\nabla\varphi_j\psi_k` (with :math:`\varphi_i` the basis
functions for ``mfu`` and :math:`\psi_i` the basis functions for ``mfd``).

To assemble the source term, the function to be called is::

  getfem::asm_source_term(B, mim, mfu, mfd, V);

where ``B`` is a vector of any type having the correct dimension (still
``mfu.nb_dof()``), ``mim`` is a variable of type |gf_mim| defining the integration
method used, ``mfd`` is a variable of type |gf_mf| (possibly equal to ``mfu``)
describing the finite element method on which :math:`f(x)` is defined, and ``V``
is the vector of the values of :math:`f(x)` on each degree of freedom of ``mfd``.

The function ``asm_source_term`` also has an optional argument, which is a
reference to a |gf_mr| (or just an integer ``i``, in which case
``mim.linked_mesh().region(i)`` will be considered). Hence for the Neumann
condition on :math:`\Gamma_{N}`, the same function::

  getfem::asm_source_term(B, mim, mfu, mfd, V, nbound);

is used again, where ``nbound`` is the index of the boundary :math:`\Gamma_{N}` in
the linked mesh of ``mim``, ``mfu`` and ``mfd``.

There are two ways (well, not really, since it is also possible to use Lagrange
multipliers or penalization) to take into account the Dirichlet condition
on :math:`\Gamma_{D}`: changing the linear system, or explicitly reducing it to the
kernel of the Dirichlet condition. For the first way, the following function is
defined::

  getfem::assembling_Dirichlet_condition(SM, B, mfu, nbound, R);

where ``nbound`` is the index of the boundary :math:`\Gamma_D` where the Dirichlet
condition is applied, ``R`` is the vector of the values of :math:`R(x)` on each
degree of freedom of ``mfu``. This operation should be the last one because it
transforms the stiffness matrix ``SM``. It works only for Lagrange elements. At
the end, one obtains the discrete system:

.. math::

   [SM] U = B,

where :math:`U` is the discrete unknown.

For the second way, one should use the more general::

  getfem::asm_dirichlet_constraints(H, R, mim, mf_u, mf_mult,
                                    mf_r, r, nbound).

The Dirichlet condition is seen as a general linear constraint which has to be satisfied by the
solution :math:`u`. This function assembles Dirichlet conditions of the
type :math:`\int_{\Gamma} u(x)v(x) = \int_{\Gamma}r(x)v(x)` for all :math:`v` in
the space of multipliers defined by ``mf_mult``. The fem ``mf_mult`` can often be
chosen equal to ``mf_u``, except when ``mf_u`` is too "complex".

This function just assembles these constraints into a new linear system :math:`H
u=R`, with some additional simplifications to obtain a "simple"
constraint matrix.

Then, one should call::

  ncols = getfem::Dirichlet_nullspace(H, N, R, Ud);

which returns a vector :math:`U_d` which satisfies the Dirichlet condition,
and an orthogonal basis :math:`N` of the kernel of :math:`H`. Hence, the discrete
system to be solved is:

.. math::

   (N'[SM]N) U_{int}=N'(B-[SM]U_d),

and the solution is :math:`U=N U_{int}+U_d`. The output matrix :math:`N` should be a
:math:`nbdof \times nbdof` (sparse) matrix but should be resized to ``ncols``
columns. The output vector :math:`U_d` should be a :math:`nbdof` vector. A big
advantage of this approach is that it is generic, and does not require the finite
element method ``mf_u`` to be of Lagrange type. If ``mf_u`` and ``mf_d`` are
different, there is implicitly a projection (with respect to the :math:`L^2` norm)
of the data on the finite element ``mf_u``.

If you want to treat the more general scalar elliptic equation
:math:`\mbox{div}(A(x)\nabla u)`, where :math:`A(x)` is a square matrix, you should
use::

  getfem::asm_stiffness_matrix_for_scalar_elliptic(M, mim, mfu,
                                                   mfdata, A);

The matrix data ``A`` should be defined on ``mfdata``. It is expected as a vector
representing a :math:`n \times n \times nbdof` tensor (in Fortran order), where
:math:`n` is the mesh dimension of ``mfu``, and :math:`nbdof` is the number of dof
of ``mfdata``.


Linear Elasticity problem
-------------------------

The following function assembles the stiffness matrix for linear elasticity::

  getfem::asm_stiffness_matrix_for_linear_elasticity(SM, mim, mfu,
                                                     mfd, LAMBDA, MU);

where ``SM`` is a matrix of any type having the right dimension (i.e. here
``mfu.nb_dof()``), ``mim`` is a variable of type |gf_mim| defining the integration
method used, ``mfu`` is a variable of type |gf_mf| and should define the finite
element method for the solution, ``mfd`` is a variable of type |gf_mf| (possibly
equal to ``mfu``) describing the finite element method on which the Lamé
coefficients are defined, and ``LAMBDA`` and ``MU`` are the vectors of the values of the Lamé
coefficients on each degree of freedom of ``mfd``.

.. caution::

   The linear elasticity problem is a vector problem, so the target dimension of
   ``mfu`` (see ``mf.set_qdim(Q)``) should be the same as the dimension of the
   mesh.

To assemble source terms, Neumann and Dirichlet conditions, the same functions
as in the previous section can be used.


Stokes Problem with mixed finite element method
-----------------------------------------------

The assembly of the mixed term :math:`B = - \int p\nabla.v` is done with::

  getfem::asm_stokes_B(MATRIX &B, const mesh_im &mim,
                       const mesh_fem &mf_u, const mesh_fem &mf_p);


Assembling a mass matrix
------------------------

Assembly of a mass matrix between two finite element methods::

  getfem::asm_mass_matrix(M, mim, mf1, mf2);

It is also possible to obtain a mass matrix on a boundary with the same function::

  getfem::asm_mass_matrix(M, mim, mf1, mf2, nbound);

where ``nbound`` is the region index in ``mim.linked_mesh()``, or a
``mesh_region`` object.
