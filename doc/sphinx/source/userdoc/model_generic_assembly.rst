.. $Id: model_generic_assembly.rst 3655 2010-07-19 20:42:08Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: models, model bricks

.. _ud-model-generic-assembly:


Generic assembly bricks
-----------------------


A way to add a term on one or several variables is to directly use GWFL, the generic weak form language described in Section :ref:`ud-gasm-high`. The most general way is to use::

   size_type getfem::add_nonlinear_term(md, mim, expr,
                         region = -1, is_sym = false, is_coercive = false);

This adds a brick to the model ``md``, with the integration method ``mim`` and the assembly string ``expr``, on the mesh region ``region``. If the result is symmetric, you can specify it with the 5th argument, and if it is coercive, with the 6th argument. These indications of symmetry and coercivity are used to choose the right linear solver. If you are not sure, it is preferable not to indicate anything.

However, this brick considers that the expression is nonlinear. It is especially suited to nonlinear coupling terms between several variables. This means in particular that the assembly of the term is performed at each assembly of the model, and that a Newton algorithm is used to solve the problem. If the term is in fact linear, you should rather use::

  size_type getfem::add_linear_term(md, mim, expr,
                         region = -1, is_sym = false, is_coercive = false);

with the same arguments. Conversely, this brick always assumes that the term corresponding to ``expr`` is linear, and the assembly is performed only once if the data used do not change. Thus, you have to make sure that your expression is indeed linear (affine in fact) with respect to each variable. Otherwise, the result is of course not guaranteed. Source terms in the expression are taken into account. Still for linear problems, a single source term can be assembled with::

  size_type getfem::add_source_term(md, mim, expr, region = -1);

with again the same arguments, except the symmetry and coercivity. This brick assembles the corresponding order 1 term (residual vector) and adds it as a right hand side to the problem. The assembly is performed only once, so the term should not depend on the variables of the model (but it can of course depend on the constants).


For instance, if one wants to solve a Poisson problem on a predefined variable ``u`` of the model, one may use the corresponding predefined bricks (see below) or simply use::

  getfem::add_nonlinear_term(md, mim, "Grad_u.Grad_Test_u - F*Test_u", -1, true, true);

where ``F`` is a predefined constant of the model representing the right hand side. Of course, in that case, Newton's algorithm is called. So, the more appropriate way is to use the linear bricks as follows::

  getfem::add_linear_term(md, mim, "Grad_u.Grad_Test_u", -1, true, true);
  getfem::add_source_term(md, mim, "F*Test_u");






Note that for the moment, the use of GWFL is not possible for complex valued problems.
