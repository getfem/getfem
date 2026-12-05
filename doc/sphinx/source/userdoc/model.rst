.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: models, model bricks

.. _ud-model:

============================================
The model description and basic model bricks
============================================


The model description of |gf| allows
the quick development of fem applications for complex linear or nonlinear coupled PDE
models. The principle is to provide predefined bricks which can be assembled to
describe a complex situation. A brick can describe either an equation (Poisson
equation, linear elasticity, ...), a boundary condition (Dirichlet, Neumann, ...)
or any relation between two variables. Once a brick is written, it can be
used in very different situations. This makes the code reusable
and allows a growing library of bricks. An effort has been made
to make the definition of a new brick as easy as possible. A brick is
mainly defined by its contribution to the tangent linear system to be solved.

This model description is an evolution of the model bricks of previous versions of
|gf|. Compared to the old system, it is more flexible and more general, makes the
coupling of models (multiphysics) easier and facilitates the writing of new
components. It also facilitates the writing of time integration schemes for evolution
PDEs.

The kernel of the model description is contained in the file
:file:`getfem/getfem_models.h`. The two main objects are the |mo| and the |br|.



.. toctree::
   :maxdepth: 2

   model_object
   model_generic_assembly
   model_generic_elliptic
   model_dirichlet
   model_source_term
   model_solvers
   model_poisson
   model_Nitsche
   model_constraint
   model_explicit
   model_helmholtz
   model_fourier_robin
   model_linear_elasticity
   model_mass
   model_bilaplacian
   model_Mindlin_plate
   model_time_integration
   model_contact_friction
   model_contact_friction_large_sliding

