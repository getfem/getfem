.. $Id: model.rst 3655 2010-07-17 20:42:08Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: models, model bricks

.. _ud-model-linear-elasticity:


Isotropic linearized elasticity brick
-------------------------------------

This brick represents a term

.. math::

   -div(\sigma) = \ldots

with

.. math::

   \sigma &= \lambda\mbox{tr}(\varepsilon(u))I + 2\mu\varepsilon(u) \\
   \varepsilon(u) &= (\nabla u + \nabla u^T)/2

:math:`\varepsilon(u)` is the small strain tensor, :math:`\sigma` is the stress
tensor, :math:`\lambda` and :math:`\mu` are the |Lame| coefficients. This represents
the system of linearized isotropic elasticity. It can also be used with
:math:`\lambda=0` together with the linear incompressible brick to build the
Stokes problem.


Let us recall that the relation between the |Lame| coefficients and Young's modulus :math:`E` and Poisson ratio :math:`\nu` is

.. math::

   \lambda = \dfrac{E\nu}{(1+\nu)(1-2\nu)}, ~~~ \mu = \dfrac{E}{2(1+\nu)},

except for the plane stress approximation (2D model) where

.. math::

   \lambda^* = \dfrac{E\nu}{(1-\nu^2)}, ~~~ \mu = \dfrac{E}{2(1+\nu)},


The function which adds this brick to a model, parametrized with the |Lame| coefficients, is::

  ind_brick = getfem::add_isotropic_linearized_elasticity_brick
              (md, mim, varname, data_lambda, data_mu,
               region = size_type(-1));

where ``dataname_lambda`` and ``dataname_mu`` are the data of the model
representing the |Lame| coefficients.

The function which adds this brick to a model, parametrized with Young's modulus and Poisson's ratio, is::

  ind_brick = getfem::add_isotropic_linearized_elasticity_pstrain_brick
              (md, mim, varname, data_E, data_nu, region);


This brick represents a plane strain approximation when it is applied to a 2D mesh (and a standard model on a 3D mesh). In order to obtain a plane stress approximation for 2D meshes, one can use::

  ind_brick = getfem::add_isotropic_linearized_elasticity_pstress_brick
              (md, mim, varname, data_E, data_nu, region);

For 3D meshes, the two previous bricks give the same result.


The function::

  getfem::compute_isotropic_linearized_Von_Mises_or_Tresca
    (md, varname, dataname_lambda, dataname_mu, mf_vm, VM, tresca_flag);

computes the Von Mises criterion (or Tresca if ``tresca_flag`` is set to true) on
the displacement field stored in ``varname``. The stress is evaluated on the |mf|
``mf_vm`` and stored in the vector ``VM``. It is not valid for the 2D plane stress approximation and is parametrized with the |Lame| coefficients. The functions::

  getfem::compute_isotropic_linearized_Von_Mises_pstrain
    (md, varname, data_E, data_nu, mf_vm, VM);

  getfem::compute_isotropic_linearized_Von_Mises_pstress
    (md, varname, data_E, data_nu, mf_vm, VM);

compute the Von Mises stress, parametrized with Young's modulus and Poisson's ratio, the second one being valid for the 2D plane stress approximation when it is applied on a 2D mesh (the two functions give the same result for 3D problems).




The program :file:`tests/elastostatic.cc` is a good example of the use of the linearized isotropic elasticity brick.


Linear incompressibility (or near incompressibility) brick
------------------------------------------------------------

This brick adds a linear incompressibility condition (or a nearly incompressible
condition) in a problem of type:

.. math::

   \mbox{div}(u) = 0,\quad (\mbox{ or } \mbox{div}(u) = \varepsilon p)

This constraint is enforced with Lagrange multipliers representing the pressure,
introduced in a mixed formulation.

The function adding this incompressibility condition is::

  ind_brick = getfem::add_linear_incompressibility
              (md, mim, varname, multname_pressure, region = size_type(-1),
               dataexpr_penal_coeff = std::string());

where ``varname`` is the variable on which the incompressibility condition is
prescribed, ``multname_pressure`` is a variable which should be described on a
scalar fem representing the multiplier (the pressure) and ``dataexpr_penal_coeff``
is an optional penalization coefficient for the nearly incompressible condition.

In nearly incompressible homogeneous linearized elasticity, one has
:math:`\varepsilon = 1 / \lambda` where :math:`\lambda` is one of the Lamé
coefficients and :math:`\varepsilon` the penalization coefficient.

For instance, the following program defines a Stokes problem with a source term
and a homogeneous Dirichlet condition on boundary 0. ``mf_u``, ``mf_data`` and
``mf_p`` have to be valid finite element methods on the same mesh. ``mim``
should be a valid integration method on the same mesh::

  typedef std::vector<getfem::scalar_type> plain_vector;
  size_type N = mf_u.linked_mesh().dim();

  getfem::model Stokes_model;

  laplacian_model.add_fem_variable("u", mf_u);

  getfem::scalar_type mu = 1.0;
  Stokes_model.add_initialized_data("lambda", plain_vector(1, 0.0));
  Stokes_model.add_initialized_data("mu", plain_vector(1, mu));

  getfem::add_isotropic_linearized_elasticity_brick(Stokes_model, mim,
                                                    "u", "lambda", "mu");

  laplacian_model.add_fem_variable("p", mf_p);
  getfem::add_linear_incompressibility(Stokes_model, mim, "u", "p");

  plain_vector F(mf_data.nb_dof()*N);
  for (int i = 0; i < mf_data.nb_dof()*N; ++i) F(i) = ...;
  Stokes_model.add_initialized_fem_data("VolumicData", mf_data, F);
  getfem::add_source_term_brick(Stokes_model, mim, "u", "VolumicData");

  getfem::add_Dirichlet_condition_with_multipliers(Stokes_model, mim,
                                                   "u", mf_u, 1);

  gmm::iteration iter(residual, 1, 40000);
  getfem::standard_solve(Stokes_model, iter);

  plain_vector U(mf_u.nb_dof());
  gmm::copy(Stokes_model.real_variable("u"), U);

An example of a nearly incompressible condition can be found in the program
:file:`tests/elastostatic.cc`.

