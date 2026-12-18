.. $Id: gasm_high.rst -1   $

.. include:: ../replaces.txt

.. highlight:: none

.. index:: asm, generic assembly

.. _ud-gasm-high:

Compute arbitrary terms - high-level generic assembly procedures - Generic Weak-Form Language (GWFL)
====================================================================================================

This section presents what is now the main generic assembly of |gf|. It is a high-level generic assembly in the sense that it is based on the Generic Weak Form Language (GWFL, [GetFEM2020]_) to describe the weak formulation of boundary value problems of partial differential equations. A symbolic differentiation algorithm is used. It greatly simplifies the approximation of nonlinear coupled problems, since only the weak form has to be described, the tangent system being automatically computed. Moreover, GWFL expressions are compiled into optimized instructions before the evaluation at each integration point, to obtain an optimal computational cost.

The header file to be included to use the high-level generic assembly procedures in C++ is :file:`getfem/generic\_assembly.h`.


Overview of GWFL
----------------

Another description of the main principles can be found in [GetFEM2020]_.

A specific weak form language has been developed to describe the weak formulation of boundary value problems. It is intended to be close to the structure of a standard weak formulation, and it has the following components:

  - Variable names: A list of variables should be given. The variables are described on a finite element method or can be a simple vector of unknowns. For instance ``u``, ``v``, ``p``, ``pressure``, ``electric_field`` are valid variable names.

  - Constant names: A list of constants can be given. The rules are the same as for the variables, but no test function can be associated with constants.

  - Test functions: Can be used with respect to any of the variables. They are identified by the prefix ``Test_`` followed by the corresponding variable name. For instance ``Test_u``, ``Test_v``, ``Test_p``, ``Test_pressure``, ``Test_electric_field``. For the tangent system, second order test functions are denoted ``Test2_`` followed by the variable name.

  - Gradients: Spatial gradients of variables or test functions are identified by the prefix ``Grad_`` followed by the variable name or by ``Test_`` or ``Test2_`` followed itself by the variable name. This is available for FEM variables only. For instance ``Grad_u``, ``Grad_pressure``, ``Grad_electric_field`` and ``Grad_Test_u``, ``Grad_Test2_v``. For vector fields, ``Div_u`` and ``Div_Test_u`` are shortcuts for ``Trace(Grad_u)`` and ``Trace(Grad_Test_u)``, respectively.

  - Hessians: The Hessian of a variable or test function is identified by the prefix ``Hess_`` followed by the variable name or by ``Test_`` or ``Test2_`` followed itself by the variable name. This is available for FEM variables only. For instance ``Hess_u``, ``Hess_v``, ``Hess_p``, ``Hess_Test2_v``, ``Hess_Test_p``, ``Hess_Test_pressure``.

  - A number of predefined scalar functions (``sin(t)``, ``cos(t)``, ``pow(t,u)``, ``sqrt(t)``, ``sqr(t)``, ``Heaviside(t)``, ...). A scalar function can be applied to scalar or vector/matrix/tensor expressions. It applies componentwise. For functions with two arguments (``pow(t,u)``, ``min(t,u)``, ...), if two non-scalar arguments are passed, their dimensions have to be the same. For instance "max([1;2],[0;3])" returns "[1;3]".

  - A number of operations: ``+``, ``-``, ``*``, ``/``, ``:``, ``.``, ``.*``, ``./``, ``@``, ``'``, ``Cross_product(v1,v2)``.

  - A number of linear operators: ``Trace(M)``, ``Sym(M)``, ``Skew(M)``, ...

  - A number of nonlinear operators: ``Norm(V)``, ``Det(M)``, ``Sym(M)``, ``Skew(M)``, ...
    
  - Some constants: ``pi``, ``meshdim`` (the dimension of the current mesh), ``qdim(u)`` and ``qdims(u)`` the dimensions of the variable ``u`` (the size for fixed size variables and the dimension of the vector field for FEM variables), ``Id(n)`` the identity :math:`n\times n` matrix.

  - Parentheses can be used to change the order of the operations in a standard way. For instance ``(1+2)*4`` or ``(u+v)*Test_u`` are valid expressions.

  - A component of a vector/matrix/tensor is accessed by following a term with a left parenthesis, the list of indices and a right parenthesis. For instance ``[1,1,2](3)`` is correct and returns ``2``. Note that indices are assumed to begin with 1 (even in C++ and with the Python interface). A colon can replace the value of an index, with a Matlab-like syntax.

  - Explicit vectors: For instance ``[1;2;3;4]`` is an explicit vector of size four. Each component can be an expression.

  - Explicit matrices: For instance ``[1,3;2,4]`` and ``[[1,2],[3,4]]`` denote the same 2x2 matrix. Each component can be an expression.

  - Explicit fourth order tensors: example of an explicit 3x2x2x2 fourth order tensor in the nested format: ``[[[[1,2,3],[1,2,3]],[[1,2,3],[1,2,3]]],[[[1,2,3],[1,2,3]],[[1,2,3],[1,2,3]]]]``.

  - ``X`` is the current coordinate on the real element, ``X(i)`` is its i-th component.

  - ``Normal`` is the outward unit normal vector to a boundary, when integrating on a domain boundary, or the unit normal vector to a level-set when integrating on a level-set with a ``mesh_im_level_set`` method. In the latter case, the normal vector is in the direction of the gradient of the level-set function.

  - ``Reshape(t, i, j, ...)``: reshapes a vector/matrix/tensor. Note that all tensors in |gf| are stored in the Fortran order.

  - A number of linear and nonlinear operators (``Trace``, ``Norm``, ``Det``, ``Deviator``, ``Contract``, ...). The nonlinear operators cannot be applied to test functions.

  - ``Diff(expression, variable)``: the explicit differentiation of an expression with respect to a variable (symbolic differentiation).

  - ``Diff(expression, variable, direction)``: computes the derivative of ``expression`` with respect to ``variable`` in the direction ``direction``.

  - ``Grad(expression)``: when possible, symbolically computes the gradient of the given expression.

  - Macro definitions (in the model, in the ga_workspace object or directly in the assembly string). The macros should be valid expressions; they are expanded inline in the lexical analysis phase (if they are used several times, the computation is automatically factorized at the compilation stage).

  - ``Interpolate(variable, transformation)``: a powerful operation which interpolates the variables or test functions, either on other elements of the same mesh or on another mesh. ``transformation`` is an object stored by the workspace or model object which describes the map from the current point to the point where the interpolation is performed. This feature can be used for instance to prescribe periodic conditions, to compute mortar matrices for two finite element spaces defined on different meshes, or more generally for fictitious domain methods such as fluid-structure interaction.

  - ``Elementary_transformation(variable, transformation, dest)``: a linear transformation defined at the element level (i.e. which cannot be defined at the Gauss point level). This feature has been added mostly to define a reduction for plate elements (projection onto a low-level vector element such as the rotated RT0). ``transformation`` is an object stored by the workspace or model object which describes the transformation for a particular element. ``dest`` is an optional argument referring to a model variable or data whose fem will be the target fem of the transformation. If omitted, the target fem of the transformation is the one of the first variable.

  - Integration on the direct product of two domains, for the computation of double integrals or the coupling of two variables with a kernel / convolution / exchange integral. This allows terms like :math:`\displaystyle\int_{\Omega_1}\int_{\Omega_2}k(x,y)u(x)v(y)dydx` with :math:`\Omega_1` and :math:`\Omega_2` two domains, different or not, having their own meshes, integration methods and with :math:`u` a variable defined on :math:`\Omega_1` and :math:`v` a variable defined on :math:`\Omega_2`. The keyword ``Secondary_domain(variable)`` gives access to the variables on the second domain of integration.

Some basic examples
-------------------

The weak formulation for the Poisson problem on a domain :math:`\Omega`

.. math::

  -\mbox{div } \nabla u = f, \mbox{ in } \Omega,

with Dirichlet boundary conditions :math:`u = 0` on :math:`\partial\Omega` is classically


.. math::

  \int_{\Omega} \nabla u\cdot \nabla v dx = \int_{\Omega} f v dx,

for all test functions :math:`v` vanishing on :math:`\partial\Omega`.
The corresponding assembly string is::

  Grad_u.Grad_Test_u - my_f*Test_u

where ``my_f`` is the expression of the source term. If now the equation is

.. math::

  -\mbox{div } a\nabla u = f, \mbox{ in } \Omega,

for ``a`` a scalar coefficient, the corresponding assembly string is::

  a*Grad_u.Grad_Test_u - my_f*Test_u

where ``a`` has to be declared as a scalar constant or a scalar field. Note that it is also possible to describe it explicitly. For instance the problem

.. math::

  -\mbox{div } \sin(x_1+x_2)\nabla u = f, \mbox{ in } \Omega,

where :math:`x_1, x_2` are the coordinates on the mesh, can be written::

  sin(X(1)+X(2))*Grad_u.Grad_Test_u - my_f*Test_u

Another classical equation is linear elasticity:

.. math::

  -\mbox{div } \sigma(u) = f, \mbox{ in } \Omega,

for :math:`u` a vector field and :math:`\sigma(u) = \lambda \mbox{div } u + \mu (\nabla u + (\nabla u)^T)` when isotropic linear elasticity is considered. The corresponding assembly string to describe the weak formulation can be written::

  "(lambda*Trace(Grad_u)*Id(qdim(u)) + mu*(Grad_u+Grad_u')):Grad_Test_u - my_f.Test_u"

or::

  "lambda*Div_u*Div_Test_u + mu*(Grad_u + Grad_u'):Grad_Test_u - my_f.Test_u"

Here again, the coefficients ``lambda`` and ``mu`` can be given constants, scalar fields, explicit expressions or even expressions depending on other variables, to couple some problems. For instance, if the coefficients depend on a temperature field, one can write::

  "my_f1(theta)*Div_u*Div_Test_u + my_f2(theta)*(Grad_u + Grad_u'):Grad_Test_u - my_f.Grad_Test_u"

where ``theta`` is the temperature, which can be the solution of a Poisson equation::

  "Grad_theta.Grad_Test_theta - my_f*Grad_Test_theta"

and ``my_f1`` and ``my_f2`` are given functions. Note that in that case, the problem is nonlinear because of the coupling, even if the two functions ``my_f1`` and ``my_f2`` are linear.


Derivation order and symbolic differentiation
---------------------------------------------

The derivation order of the assembly string is automatically detected. This means that if no test function is found, the order is considered to be 0 (potential energy), if first order test functions are found, the order is considered to be 1 (weak formulation), and if both first and second order test functions are found, the order is considered to be 2 (tangent system).

To perform an assembly (see the next section), one has to specify the order (0, 1 or 2). If an order 1 string is given and an order 2 assembly is required, a symbolic differentiation of the expression is performed. The same holds if an order 0 string is given and an order 1 or 2 assembly is required. Of course, the converse is not true: if an order 1 expression is given and an order 0 assembly is required, no integration is performed. This would not be possible in general, since an arbitrary weak formulation does not necessarily derive from a potential energy.

The standard way to use the generic assembly is to give order 1 expressions (i.e. a weak formulation). If a potential energy exists, one may give it. However, it is then differentiated twice to obtain the tangent system, which could result in complicated expressions. For nonlinear problems, giving order 2 expressions directly is not allowed. The reason is that the weak formulation is necessary to obtain the residual, so nothing could be done with a tangent term without the corresponding order 1 term.

IMPORTANT REMARK: Note that for coupled problems, a global potential frequently does not exist, so that the parts of a problem directly defined with a potential may be difficult to couple. To illustrate this, if you define a potential with some parameters (elasticity coefficients for instance), and the coupling consists in a variation of these coefficients with respect to another variable, then the weak formulation of course does not consist in the derivative of the potential with respect to the coefficients, which generally has no meaning. This is why the definition through a potential should be the exception.


C++ Call of the assembly
------------------------

Note that the most natural way to use the generic assembly is through the generic assembly bricks of the model object, see Section :ref:`ud-model-generic-assembly`. It is however also possible to use the high level generic assembly on its own.

The generic assembly is driven by the object ``getfem::ga_workspace`` defined in :file:`getfem/getfem\_generic_assembly.h`.

There are two ways to define a ``getfem::ga_workspace`` object. It can depend on a model (see :ref:`ud-model`) and is then declared as::

  getfem::ga_workspace workspace(model);

with ``model`` a previously defined ``getfem::model`` object. In that case, the variables and constants considered are those of the model. The second way is to define an independent ``getfem::ga_workspace`` object with::

  getfem::ga_workspace workspace;

In that case, the variables and constants have to be added to the workspace, with the following methods::

  workspace.add_fem_variable(name, mf, I, V);

  workspace.add_fixed_size_variable(name, I, V);

  workspace.add_fem_constant(name, mf, V);

  workspace.add_fixed_size_constant(name, V);

  workspace.add_im_data(name, imd, V);

where ``name`` is the variable/constant name (see the next sections for the restrictions on the possible names), ``mf`` is the ``getfem::mesh_fem`` object describing the finite element method, ``I`` is an object of class ``gmm::sub_interval`` indicating the interval of the variable on the assembled vector/matrix and ``V`` is a ``getfem::base_vector`` containing the value of the variable/constant. The last method adds a constant defined on an ``im_data`` object ``imd``, which stores scalar/vector/tensor field information at the integration points of a ``mesh_im`` object.


Once the workspace and its variables and constants are declared, assembly strings can be added to the workspace with::

  workspace.add_expression("my expression", mim, rg = all_convexes());

where ``"my expression"`` is the assembly string, ``mim`` is a ``getfem::mesh_im`` object and ``rg`` is an optional valid region of the mesh corresponding to ``mim``.

As explained in the previous section, the order of the string is automatically detected, and a symbolic differentiation is performed to obtain the corresponding tangent term.

Once assembly strings have been added to the workspace, it is possible to call::

  workspace.assembly(order);

where ``order`` should be equal to 0 (potential energy), 1 (residual vector) or 2 (tangent term, or stiffness matrix for linear problems). The result of the assembly is available as follows::

  workspace.assembled_potential() // For order = 0

  workspace.assembled_vector()    // For order = 1

  workspace.assembled_matrix()    // For order = 2

By default, the assembled potential, vector and matrix are initialized to zero at the beginning of the assembly. It is however possible (and recommended) to set the assembly vector and matrix to external ones, to perform an incremental assembly. The two methods::

  workspace.set_assembled_vector(getfem::base_vector &V);

  workspace.set_assembled_matrix(getfem::model_real_sparse_matrix &K);

do so. Be careful to give a vector and a matrix of the right dimensions.


Note also that the method::

  workspace.clear_expressions();

cancels all the given expressions, so that the same workspace can be reused for another assembly.


It is also possible to call the generic assembly from the Python/Scilab/Octave/Matlab interfaces. See the ``gf_asm`` command of the interface for more details.

C++ assembly examples
---------------------

As a first example, consider the assembly of a Poisson problem

.. math::

  -\mbox{div } \nabla u = f, \mbox{ in } \Omega,

the stiffness matrix is given by

.. math::

  K_{i,j} = \int_{\Omega} \nabla \varphi_i \cdot \nabla \varphi_j dx,

and is assembled by the following code::

  getfem::ga_workspace workspace;
  getfem::size_type nbdof = mf.nb_dof();
  getfem::base_vector U(nbdof);
  workspace.add_fem_variable("u", mf, gmm::sub_interval(0, nbdof), U);
  workspace.add_expression("Grad_u.Grad_Test_u", mim);
  getfem::model_real_sparse_matrix K(nbdof, nbdof);
  workspace.set_assembled_matrix(K);
  workspace.assembly(2);

where, of course, ``mf`` is an already declared ``getfem::mesh_fem`` object and ``mim`` an already declared ``getfem::mesh_im`` object on the same mesh. Note that the value of the variable does not matter, because of the linearity of the problem. This is why ``getfem::base_vector(nbdof)`` can be passed as the value of the variable, which is not used. Note also that two other assembly strings giving exactly the same result are ``"Grad_Test2_u.Grad_Test_u"`` (i.e. an order 2 expression) or ``"Norm_sqr(Grad_u)/2"`` (i.e. a potential). In fact, other assembly strings give the same result, such as ``"Grad_u.Grad_u/2"`` or ``"[Grad_u(1), Grad_u(2)].[Grad_Test_u(1), Grad_Test_u(2)]"`` for two-dimensional problems. However, the recommendation is to give an order 1 expression (weak formulation) if there is no particular reason to prefer an order 0 or an order 2 expression.

As a second example, let us consider a coupled problem, for instance the mixed problem of incompressible elasticity given by the equations

.. math::

  -\mbox{div}(\mu(\nabla u + (\nabla u)^T - p I_d)  = f, \mbox{ in } \Omega,

  \mbox{div } u = 0.

where ``u`` is the vector valued displacement and ``p`` the pressure. The matrix of the whole coupled system can be assembled as follows::

  getfem::ga_workspace workspace;
  getfem::size_type nbdofu = mf_u.nb_dof();
  getfem::size_type nbdofp = mf_p.nb_dof();
  getfem::base_vector U(nbdofu);
  getfem::base_vector P(nbdofp);
  getfem::base_vector vmu(1); vmu[0] = mu;
  workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nbdofu), U);
  workspace.add_fem_variable("p", mf_p, gmm::sub_interval(nbdofu, nbdofp), P);
  workspace.add_fixed_size_constant("mu", vmu);
  workspace.add_expression("2*mu*Sym(Grad_u):Grad_Test_u"
                        "- p*Trace(Grad_Test_u) - Test_p*Trace(Grad_u)", mim);
  getfem::model_real_sparse_matrix K(nbdofu+nbdofp, nbdofu+nbdofp);
  workspace.set_assembled_matrix(K);
  workspace.assembly(2);

where ``mf_u`` and ``mf_p`` are already declared ``getfem::mesh_fem`` objects defined on the same mesh, ``mim`` is an already declared ``getfem::mesh_im`` object and ``mu`` is the |Lame| coefficient. It is also possible to assemble the sub-matrices of this system separately.


Let us now see how to assemble a source term. The weak formulation of a volume source term is

.. math::
   \int_{\Omega} fv dx

where :math:`f` is the source term and :math:`v` the test function. The corresponding assembly can be written::

  getfem::ga_workspace workspace;
  getfem::size_type nbdofu = mf_u.nb_dof();
  getfem::base_vector U(nbdofu);
  workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nbdofu), U);
  workspace.add_fem_constant("f", mf_data, F);
  workspace.add_expression("f*Test_u", mim);
  getfem::base_vector L(nbdofu);
  workspace.set_assembled_vector(L);
  workspace.assembly(1);

if the source term is described on a finite element method ``mf_data`` by the corresponding vector of degrees of freedom ``F``. Explicit source terms are also possible. For instance::

  getfem::ga_workspace workspace;
  getfem::size_type nbdofu = mf_u.nb_dof();
  getfem::base_vector U(nbdofu);
  workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nbdofu), U);
  workspace.add_expression("sin(X(1)+X(2))*Test_u", mim);
  getfem::base_vector L(nbdofu);
  workspace.set_assembled_vector(L);
  workspace.assembly(1);

is also valid. If the source term is a boundary term (in the case of a Neumann condition), the only difference is that the mesh region corresponding to the boundary has to be given as follows::

  workspace.add_expression("sin(X(1)+X(2))*Test_u", mim, region);

where ``region`` is the mesh region number.

As another example, let us describe a simple nonlinear elasticity problem. Assume that we consider a Saint-Venant Kirchhoff constitutive law, i.e. the following elastic energy on a body of reference configuration :math:`\Omega`:

.. math::
  \int_{\Omega} \dfrac{\lambda}{2} (\mbox{tr}(E))^2 + \mu \mbox{tr}(E^2) dx

where :math:`\lambda, \mu` are the |Lame| coefficients and :math:`E` is the strain tensor given by :math:`E = (\nabla u + (\nabla u)^T + (\nabla u)^T\nabla u)/2`.

The corresponding tangent problem can be assembled as follows::

  getfem::ga_workspace workspace;
  getfem::size_type nbdofu = mf_u.nb_dof();
  getfem::base_vector vlambda(1); vlambda[0] = lambda;
  getfem::base_vector vmu(1); vmu[0] = mu;
  workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nbdofu), U);
  workspace.add_fixed_size_constant("lambda", vlambda);
  workspace.add_fixed_size_constant("mu", vmu);
  workspace.add_expression("lambda*sqr(Trace(Grad_u+Grad_u'+Grad_u'*Grad_u))"
                           "+ mu*Trace((Grad_u+Grad_u'+Grad_u'*Grad_u)"
                           "*(Grad_u+Grad_u'+Grad_u'*Grad_u))", mim);
  getfem::base_vector L(nbdofu);
  workspace.set_assembled_vector(V);
  workspace.assembly(1);
  getfem::model_real_sparse_matrix K(nbdofu, nbdofu);
  workspace.set_assembled_matrix(K);
  workspace.assembly(2);

and a Newton-Raphson algorithm can be adapted to solve this nonlinear problem. Of course, the expression is rather repetitive, and it would be preferable to define some intermediate nonlinear operators. However, note that repeated expressions are automatically detected and computed only once in the assembly.

The last example is the assembly of the stiffness matrix of an order four problem, the Kirchhoff-Love plate problem::

  getfem::ga_workspace workspace;
  getfem::size_type nbdofu = mf_u.nb_dof();
  getfem::base_vector vD(1); vD[0] = D;
  getfem::base_vector vnu(1); vnu[0] = nu;
  workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nbdofu), U);
  workspace.add_fixed_size_constant("D", vD);
  workspace.add_fixed_size_constant("nu", vnu);
  workspace.add_expression("D*(1-nu)*(Hess_u:Hess_Test_u) -"
                           "D*nu*Trace(Hess_u)*Trace(Hess_Test_u)", mim);
  getfem::model_real_sparse_matrix K(nbdofu, nbdofu);
  workspace.set_assembled_matrix(K);
  workspace.assembly(2);

with ``D`` the flexural modulus and ``nu`` the Poisson ratio.

Script languages call of the assembly
-------------------------------------

For the Python, Scilab, Octave or Matlab interfaces, see their respective documentation, in particular the ``gf_asm`` command and the ``model`` object.


The tensors
-----------

Basically, GWFL manipulates tensors. They can be order 0 tensors in scalar expressions (for instance in ``3+sin(pi/2)``), order 1 tensors in vector expressions (such as ``X.X`` or ``Grad_u`` if u is a scalar variable), order 2 tensors for matrix expressions and so on. For efficiency reasons, the language manipulates tensors up to order six. The language could easily be extended to tensors of order greater than six, but it may lead to inefficient computations. When an expression contains test functions (as in ``Trace(Grad_Test_u)`` for a vector field ``u``), the computation is done for each test function, which means that the tensor implicitly has an additional index. This means that, implicitly, the maximal order of the manipulated tensors is in fact six (in ``Grad_Test_u:Grad_Test2_u``, two indices are implicitly added for the first and second order test functions).

Order four tensors are necessary for instance to express elasticity tensors or in general to obtain the tangent term for vector valued unknowns.


The variables
-------------

A list of variables has to be given to the ``ga_workspace`` object (directly or through a model object). The variables are described on a finite element method or can be a simple vector of unknowns. This means that it is also possible to couple algebraic equations with PDEs in a model. A variable name has to begin with a letter (case sensitive) or an underscore, followed by letters, numbers or underscores. Some names are reserved: this is the case of the operator names (``Det``, ``Norm``, ``Trace``, ``Deviator``, ...), which thus cannot be used as variable names. The name should not begin with ``Test_``, ``Test2_``, ``Grad_``, ``Div_`` or ``Hess_``. The variable name should not correspond to a predefined function (``sin``, ``cos``, ``acos``, ...) nor to a constant (``pi``, ``Normal``, ``X``, ``Id``, ...).

The constants or data
---------------------

A list of constants can also be given to the ``ga_workspace`` object. The rules are the same as for the variables, but no test function can be associated with constants, and there is no symbolic differentiation with respect to constants. Scalar constants are often defined to represent the coefficients of constitutive laws. Additionally, constants can be scalar/vector/tensor fields defined at integration points with an ``im_data`` object (for instance for some implementations of the approximation of constitutive laws such as plasticity).


Test functions
--------------

Each variable is associated with first order and second order test functions.
The first order test functions are used in the weak formulation (which derives from the potential, if it exists) and the second order test functions are used in the tangent system. For a variable ``u``, the associated test functions are ``Test_u`` and ``Test2_u``. The assembly strings have to be linear with respect to the test functions. Because of the presence of the term ``Test_u`` in an assembly string, the expression is evaluated for each shape function of the finite element corresponding to the variable ``u``. On a given element, if the finite element has ``N`` shape functions and if ``u`` is a scalar field, the value of ``Test_u`` is the value of each shape function at the current point. So ``Test_u`` in fact represents a vector of ``N`` values. But of course, this is implicit in the language, so the user does not have to care about it.


Gradient
--------

The gradient of a variable or of test functions is identified by ``Grad_`` followed by the variable name or by ``Test_`` followed itself by the variable name. This is available for FEM variables (or constants) only. For instance ``Grad_u``, ``Grad_v``, ``Grad_p``, ``Grad_pressure``, ``Grad_electric_field`` and ``Grad_Test_u``, ``Grad_Test_v``, ``Grad_Test_p``, ``Grad_Test_pressure``, ``Grad_Test_electric_field``. The gradient is either a vector for scalar variables or a matrix for vector field variables. In the latter case, the first index corresponds to the vector field dimension and the second one to the index of the partial derivative. ``Div_u`` and ``Div_Test_u`` are optimized shortcuts for ``Trace(Grad_u)`` and ``Trace(Grad_Test_u)``, respectively.

Hessian
-------

Similarly, the Hessian of a variable or of test functions is identified by ``Hess_`` followed by the variable name or by ``Test_`` followed itself by the variable name. This is available for FEM variables only. For instance ``Hess_u``, ``Hess_v``, ``Hess_p``, ``Hess_pressure``, ``Hess_electric_field`` and ``Hess_Test_u``, ``Hess_Test_v``, ``Hess_Test_p``, ``Hess_Test_pressure``, ``Hess_Test_electric_field``. The Hessian is either a matrix for scalar variables or a third order tensor for vector field variables. In the latter case, the first index corresponds to the vector field dimension and the two others to the indices of the partial derivatives.


Predefined scalar functions
---------------------------

A number of predefined scalar functions can be used. The exhaustive list is the following; most of them are equivalent to the corresponding C functions:

  - ``sqr(t)`` (the square of t, equivalent to t*t), ``pow(t, u)`` (t to the power u),
    ``sqrt(t)`` (square root of t), ``exp(t)``, ``log(t)``, ``log10(t)``

  - ``sin(t)``, ``cos(t)``, ``tan(t)``, ``asin(t)``, ``acos(t)``, ``atan(t)``, ``atan2(t, u)``

  - ``sinh(t)``, ``cosh(t)``, ``tanh(t)``, ``asinh(t)``, ``acosh(t)``, ``atanh(t)``

  - ``erf(t)``, ``erfc(t)``
  - ``sinc(t)`` (the cardinal sine function sin(t)/t)

  - ``Heaviside(t)`` (:math:`0 \mbox{ for } t < 0, 1 \mbox{ for } t \ge 0`)
  - ``sign(t)``
  - ``abs(t)``
  - ``reg_pos_part(t, eps)`` (:math:`(t-eps/2-t^2/(2eps))H(t-eps) + t^2H(t)/(2eps)`)
  - ``max(t, u)``, ``min(t, u)``
  - ``pos_part(t)`` (:math:`tH(t)`)
  - ``sqr_pos_part(t)`` (:math:`(tH(t))^2`)
  - ``neg_part(t)`` (:math:`-tH(-t)`), ``max(t, u)``, ``min(t, u)``
  - ``sqr_neg_part(t)`` (:math:`(tH(-t))^2`)
  - ``Admissible(t)`` (0 for :math:`t > 0`, NaN otherwise). For one use
    only: the check of the domain of a model in a residual term, as
    ``Admissible(Det(Id(meshdim)+Grad_u))*Test_u(1)`` (see
    :ref:`ud-model-solvers-admissibility`). Its
    derivative is taken as zero, so that the term adds nothing to the
    tangent matrix: it is not a function to differentiate, and in a
    potential (an order 0 expression differentiated by the model) the
    check is lost.

A scalar function can be applied to a scalar expression, but also to a tensor one. If it is applied to a tensor expression, it is applied componentwise and the result is a tensor with the same dimensions. For functions with two arguments (pow(t,u), min(t,u), ...), if two non-scalar arguments are passed, their dimensions have to be the same. For instance "max([1;2],[0;3])" returns "[1;3]".



User defined scalar functions
-----------------------------

It is possible to add a scalar function to the predefined ones. Note that the generic assembly only considers scalar functions with one or two parameters. To add a scalar function to the generic assembly, one has to call::

  ga_define_function(name, nb_args, expr, der1="", der2="");

  ga_define_function(name, getfem::pscalar_func_onearg f1, der1="");

  ga_define_function(name, getfem::pscalar_func_twoargs f2, der1="", der2="");

where ``name`` is the name of the function to be defined, ``nb_args`` is equal to 1 or 2. In the first call, ``expr`` is a string describing the function in GWFL and using ``t`` as the first variable and ``u`` as the second one (if ``nb_args`` is equal to 2). For instance, ``sin(2*t)+sqr(t)`` is a valid expression. Note that it is not possible to refer to constants or data defined in a ``ga_workspace`` object. ``der1`` and ``der2`` are the expressions of the derivatives with respect to ``t`` and ``u``. They are optional. If they are not given, a symbolic differentiation is used when the derivative is needed. If ``der1`` and ``der2`` are just function names, the derivative is understood to be the corresponding function. In the second call, ``f1`` should be a C pointer to a scalar C function with one scalar parameter, and in the third call, ``f2`` should be a C pointer to a scalar C function with two scalar parameters.


Additionally,::

  bool ga_function_exists(name)

returns true if a function ``name`` is already defined, and::

  ga_undefine_function(name)

cancels the definition of an already defined function (it has no effect if the function does not exist), so that a function can be redefined.


Derivatives of defined scalar functions
---------------------------------------

It is possible to refer directly to the derivative of defined functions by adding the prefix ``Derivative_`` to the function name. For instance, ``Derivative_sin(t)`` is equivalent to ``cos(t)``. For functions of two arguments like ``pow(t,u)``, one can refer to the derivative with respect to the second argument with the prefix ``Derivative_2_`` before the function name.


Binary operations
-----------------

A number of binary operations between tensors are available:


    - ``+`` and ``-`` are the standard addition and subtraction of scalars, vectors, matrices or tensors.

    - ``*`` stands for the scalar, matrix-vector, matrix-matrix or (fourth order tensor)-matrix multiplication.

    - ``/`` stands for the division by a scalar.

    - ``.`` stands for the scalar product of vectors, or more generally for the contraction of a tensor with respect to its last index with a vector or with the first index of another tensor. Note that ``*`` and ``.`` are equivalent for matrix-vector or matrix-matrix multiplication.

    - ``:`` stands for the |Frobenius| product of matrices, or more generally for the contraction of a tensor with respect to its last two indices with a matrix or with the first two indices of a higher order tensor. Note that ``*`` and ``:`` are equivalent for (fourth order tensor)-matrix multiplication.

    - ``.*`` stands for the componentwise multiplication of two vectors/matrices/tensors.

    - ``./`` stands for the componentwise division of two vectors/matrices/tensors.

    - ``@`` stands for the tensor product.

    - ``Cross_product(V, W)`` stands for the cross product (vector product) of ``V`` and ``W``. It is defined only for three-dimensional vectors.

    - ``Contract(A, i, B, j)`` stands for the contraction of tensors A and B with respect to the ith index of A and jth index of B. The first index is numbered 1. For instance ``Contract(V,1,W,1)`` is equivalent to ``V.W`` for two vectors ``V`` and ``W``.

    - ``Contract(A, i, j, B, k, l)`` stands for the double contraction of tensors A and B with respect to indices i,j of A and indices k,l of B. The first index is numbered 1. For instance ``Contract(A,1,2,B,1,2)`` is equivalent to ``A:B`` for two matrices ``A`` and ``B``.


Unary operators
---------------

  - ``-`` the unary minus operator: changes the sign of an expression.

  - ``'`` stands for the transpose of a matrix or the row view of a vector. If a tensor ``A`` is of order greater than two, ``A'`` denotes the exchange of its first two indices.

  - ``Contract(A, i, j)`` stands for the contraction of tensor A with respect to its ith and jth indices. The first index is numbered 1. For instance, ``Contract(A, 1, 2)`` is equivalent to ``Trace(A)`` for a matrix ``A``.

  - ``Swap_indices(A, i, j)`` exchanges the indices number i and j. The first index is numbered 1. For instance ``Swap_indices(A, 1, 2)`` is equivalent to ``A'`` for a matrix ``A``.

  - ``Index_move_last(A, i)`` moves the index number i to the last position. For instance, if ``A`` is a fourth order tensor :math:`A_{i_1i_2i_3i_4}`, then the result of ``Index_move_last(A, 2)`` is the tensor :math:`B_{i_1i_3i_4i_2} = A_{i_1i_2i_3i_4}`. For a matrix, ``Index_move_last(A, 1)`` is equivalent to ``A'``.


Parentheses
-----------

Parentheses can be used in a standard way to change the order of the operations. Without parentheses, the usual priority order is used. The operations ``+`` and ``-`` have the lowest priority (with no distinction), then ``*``, ``/``, ``:``, ``.``, ``.*``, ``./``, ``@`` (with no distinction), and the highest priority is reserved for the unary operators ``-`` and ``'``.


Explicit vectors
----------------

GWFL allows the definition of explicit vectors (i.e. order 1 tensors) with the notation ``[a,b,c,d,e]``, i.e. an arbitrary number of components separated by commas (note that the separation by semicolons ``[a;b;c;d;e]`` is also permitted), the whole vector beginning with a left bracket and ending with a right bracket. The components can be numeric constants or valid expressions, and may also contain test functions. In the latter case, the vector has to be homogeneous with respect to the test functions. This means that a construction of the type ``[Test_u; Test_v]`` is not allowed. A valid example, with ``u`` a scalar field variable, is ``[5*Grad_Test_u(2), 2*Grad_Test_u(1)]``. Note also that, with the quote operator (transpose), an expression ``[a,b,c,d,e]'`` stands for a row vector, i.e. a 1x5 matrix.


Explicit matrices
-----------------

Similarly to explicit vectors, it is possible to define explicit matrices (i.e. order 2 tensors) with the notation ``[[a,b],[c,d]]``, i.e. an arbitrary number of column vectors separated by commas (the syntax ``[a,c;b,d]``, with rows separated by semicolons, is also permitted). For instance ``[[11,21],[12,22],[13,23]]`` and ``[11,12,13;21,22,23]`` both represent the same 2x3 matrix. The components can be numeric constants or valid expressions, and may also contain test functions.


Explicit tensors
----------------

Explicit tensors of any order are permitted with the nested format. A tensor of order ``n`` is written as a succession of tensors of order ``n-1`` of equal dimensions, separated by commas. For instance ``[[[[1,2,3],[1,2,3]],[[1,2,3],[1,2,3]]],[[[1,2,3],[1,2,3]],[[1,2,3],[1,2,3]]]]`` is a fourth order tensor. Another possibility is to use the syntax ``Reshape([1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3,1,2,3], 3, 2, 2, 2)`` where the components have to be given in Fortran order.


Access to tensor components
---------------------------
A component of a vector/matrix/tensor is accessed by following a term with a left parenthesis, the list of indices and a right parenthesis. For instance ``[1,1,2](3)`` is correct and returns ``2``, as expected. Note that indices are assumed to begin with 1 (even in C++ and with the Python interface). The expressions ``[1,1;2,3](2,2)`` and ``Grad_u(2,2)`` are also correct, provided that ``u`` is a declared vector valued variable. Note that the indices can be the result of a constant computation. For instance ``[1,1;2,3](1+1,a)`` is correct if ``a`` is a declared constant, but not if it is declared as a variable. A colon can replace the value of an index, with a Matlab-like syntax, for instance to access a row or a column of a matrix. ``[1,1;2,3](1,:)`` denotes the first row of the matrix ``[1,1;2,3]``. It can also be used for a fourth order tensor.

Constant expressions
--------------------

  - Floating point numbers with the standard notations (for instance ``3``, ``1.456``, ``1E-6``)
  - ``pi``: the constant Pi.
  - ``meshdim``: the dimension of the current mesh (i.e. size of geometrical nodes)
  - ``timestep``: the main time step of the model on which this assembly string is evaluated (defined by ``model.set_time_step(dt)``). For a real model, it is a data of the model of size 1 (a reserved name), so that the terms using it are assembled again when the time step changes; for a complex model, a constant (its value when the expression is compiled). It does not work with pure workspaces.
  - ``Id(n)``: the identity matrix of size :math:`n\times n`. `n` should be an integer expression. For instance ``Id(meshdim)`` is allowed.
  - ``qdim(u)``: the total dimension of the variable ``u`` (i.e. the size for fixed size variables and the total dimension of the vector/tensor field for FEM variables)
  - ``qdims(u)``: the dimensions of the variable ``u`` (i.e. the size for fixed size variables and the vector of dimensions of the vector/tensor field for FEM variables)

Special expressions linked to the current position
--------------------------------------------------

  - ``X`` is the current coordinate on the real element (i.e. the position on the mesh of the current Gauss point where the expression is evaluated), ``X(i)`` is its i-th component. For instance ``sin(X(1)+X(2))`` is a valid expression on a mesh of dimension greater than or equal to two.

  - ``Normal`` is the outward unit normal vector to a boundary when an integration on a boundary is performed. Inside the elements of a curve in a 2D mesh or of a surface in a 3D mesh (elements of dimension N-1 in a mesh of dimension N, for instance for shells or membranes), ``Normal`` is the unit normal vector to the element, oriented by the parametrization of the element: :math:`K_1 \times K_2` in 3D and :math:`(K_{21}, -K_{11})` in 2D, where :math:`K_i` is the i-th column of ``element_K``. Elsewhere, ``Normal`` is not defined (an error is raised).

  - ``element_size`` gives an estimate of the current element diameter (using getfem::convex_radius_estimate).

  - ``element_K`` gives the gradient of the geometric transformation (see :ref:`dp-transgeo`) from the reference (parent) element. It can be used only if the mesh does not contain elements of mixed dimensions.

  - ``element_B`` gives the transpose of the pseudo-inverse of the gradient of the geometric transformation (see :ref:`dp-transgeo`) from the reference (parent) element. It can be used only if the mesh does not contain elements of mixed dimensions.

  - ``element_curvature`` gives, on a hypersurface mesh (curve in 2D or surface in 3D, i.e. reference elements of dimension N-1 in a mesh of dimension N), the curvature tensor of the element computed from the second derivatives of the geometric transformation. It is the N x N symmetric matrix :math:`\nabla_s n = -B\, b\, B^T`, where :math:`n` is the unit normal vector oriented by the parametrization of the element (:math:`n = K_{\cdot 1} \times K_{\cdot 2}` in 3D, :math:`n = (K_{21}, -K_{11})` in 2D) and :math:`b_{\alpha\beta} = n \cdot \partial^2 x / \partial\xi_\alpha \partial\xi_\beta` is the second fundamental form. Since the components are expressed in the orthonormal Cartesian basis, this is also the tensor of mixed components of the curvature. The normal vector is in its kernel and its other eigenvalues are the principal curvatures (positive for a sphere with outward normal). For instance, on a surface in 3D, the mean curvature is ``Trace(element_curvature)/2``, the Gauss curvature is ``(sqr(Trace(element_curvature)) - Trace(element_curvature*element_curvature))/2`` and the principal curvatures are :math:`H \pm \sqrt{H^2 - K_G}`. The mixed components :math:`L^\alpha_{~\beta}` of the tensor in the local (covariant) basis of the element are given by ``element_B'*element_curvature*element_K`` (this is :math:`-a^{-1}b`, with :math:`a = K^TK` the metric tensor). The tensor vanishes for linear geometric transformations, so that meshes of degree at least two are needed. Its sign depends on the orientation of each element (the Gauss curvature does not), and it is discontinuous across elements; a projection on a finite element space can be used to obtain a continuous field.




Print command
-------------

For debugging purposes, the command ``Print(a)`` prints the tensor ``a`` and passes it unchanged. For instance ``Grad_u.Print(Grad_Test_u)`` has the same effect as ``Grad_u.Grad_Test_u``, but prints the tensor ``Grad_Test_u`` at each Gauss point of each element. Note that constant terms are printed only once at the beginning of the assembly. Note also that the expression may be differentiated, so that the derivative of the term may be printed instead of the term itself.

Reshape a tensor
----------------

The command ``Reshape(t, i, j, ...)`` reshapes the tensor ``t`` (which could be an expression). The only constraint is that the numbers of components have to be compatible. For instance ``Reshape(Grad_u, 1, meshdim)`` is equivalent to ``Grad_u'`` for u a scalar variable. Note that the order of the components remains unchanged; they are classically stored in Fortran order for compatibility with BLAS/LAPACK.

Trace, Deviator, Sym and Skew operators
---------------------------------------

Trace, Deviator, Sym and Skew operators are linear operators acting on square matrices:

  - ``Trace(m)`` gives the trace (sum of diagonal components) of a square matrix ``m``.

  - ``Deviator(m)`` gives the deviator of a square matrix ``m``. It is equivalent to ``m - Trace(m)*Id(n)/n``, where ``n`` is the number of rows (and columns) of ``m``.

  - ``Sym(m)`` gives the symmetric part of a square matrix ``m``, i.e. ``(m + m')/2``.

  - ``Skew(m)`` gives the skew-symmetric part of a square matrix ``m``, i.e. ``(m - m')/2``.

The four operators can be applied to test functions, which means that, for instance, both ``Trace(Grad_u)`` and ``Trace(Grad_Test_u)`` are valid when ``Grad_u`` is a square matrix (i.e. ``u`` a vector field of the same dimension as the mesh).



.. _ud-gasm-high-nonlinear-op:

Nonlinear operators
-------------------

GWFL provides some predefined nonlinear operators. Each nonlinear operator is available together with its first and second derivatives. Nonlinear operators can be applied to an expression as long as this expression does not contain test functions.

  - ``Norm(v)`` for ``v`` a vector or a matrix gives the Euclidean norm of a vector or the |Frobenius| norm of a matrix.

  - ``Norm_sqr(v)`` for ``v`` a vector or a matrix gives the square of the Euclidean norm of a vector or of the |Frobenius| norm of a matrix. For a vector this is equivalent to ``v.v`` and for a matrix to ``m:m``.

  - ``Normalized(v)`` for ``v`` a vector or a matrix gives ``v`` divided by its Euclidean (for vectors) or |Frobenius| (for matrices) norm. To avoid problems when ``v`` is close to 0, it is implemented as ``Normalized_reg(v, 1E-25)``. Use with care: the derivative at the origin of ``Normalized(v)*Norm(v)`` is wrong (it vanishes) and very different from the derivative of ``v``.

  - ``Normalized_reg(v, eps)`` for ``v`` a vector or a matrix gives a regularized version of ``Normalized(v)`` : ``v/sqrt(|v|*|v|+eps*eps)``.

  - ``Ball_projection(v, r)`` for ``v`` a vector or a matrix and ``r`` a scalar, gives the projection of ``v`` on the ball of radius ``r`` centered at the origin.

  - ``Det(m)`` gives the determinant of a square matrix ``m``.

  - ``Inv(m)`` gives the inverse of a square matrix ``m``. The second derivative is not available since it is an order 6 tensor. This means that ``Inv(m)`` cannot be used in the description of a potential energy.

  - ``Expm(m)`` gives the exponential of a square matrix ``m``.

  - ``Logm(m)`` gives the logarithm of a square matrix ``m``.

  - ``Matrix_i2(m)`` gives the second invariant of a square matrix ``m``, defined by ``(sqr(Trace(m)) - Trace(m*m))/2``.

  - ``Matrix_j1(m)`` gives the modified first invariant of a square matrix defined by ``Trace(m)*pow(Det(m),-1/3)``.

  - ``Matrix_j2(m)`` gives the modified second invariant of a square matrix defined by ``Matrix_i2(m)*pow(Det(m),-2/3)``.

``Norm_sqr``, ``Normalized``, ``Normalized_reg``, ``Matrix_i2``, ``Matrix_j1`` and ``Matrix_j2`` are in fact predefined macros (see :ref:`ud-gasm-high_macros`), so that they have derivatives of any order and can also be applied to expressions containing test functions.

.. _ud-gasm-high_macros:

Macro definition
----------------

GWFL allows the use of macros, either predefined in the model or ga_workspace object, or directly defined at the beginning of an assembly string. The definition in a ga_workspace or model object is done as follows::

  workspace.add_macro(name, expr)

or::

  model.add_macro(name, expr)

The definition of a macro in an assembly string is inserted before any regular expression, separated by a semicolon, with the following syntax::

  "Def name:=expr; regular_expression"

where ``name`` is the macro name, which can then be used in GWFL and also contains the macro parameters, and ``expr`` is a valid GWFL expression (which may itself contain some macro definitions). For instance, a valid macro with no parameter is::

  model.add_macro("my_transformation", "[cos(alpha)*X(1);sin(alpha)*X(2)]");

where ``alpha`` should be a valid declared variable or data. A valid macro with two parameters is for instance::

  model.add_macro("ps(a,b)", "a.b");

The following assembly string is then valid (if ``u`` is a valid variable)::

  "Def ps(a,b):=a.b; ps(Grad_u, Grad_Test_u)"

Parameters can be postfixed to the ``Grad_``, ``Hess_``, ``Test_`` and ``Test2_`` prefixes, so that the following assembly string is valid::

  "Def psgrad(a,b):=Grad_a.Grad_b; psgrad(u, Test_u)"

or with two nested macros::

  "Def ps(a,b):=a.b; Def psgrad(a,b):=ps(Grad_a,Grad_b); psgrad(u, Test_u)"

A macro can be deleted from a ga_workspace or model object as follows::

  workspace.del_macro(name)
  model.del_macro(name)

Note that a macro defined at the beginning of an assembly string is only defined in this assembly string, and cannot be used later without being added to a model or ga_workspace object.

Some macros are predefined in all model and ga_workspace objects:

  - ``Hess(u)`` and ``Div(u)``, giving ``Hess_u`` and ``Div_u``,
  - ``Norm_sqr(v)``, ``Normalized(v)``, ``Normalized_reg(v, eps)``, ``Matrix_i2(m)``, ``Matrix_j1(m)`` and ``Matrix_j2(m)`` (see :ref:`ud-gasm-high-nonlinear-op`),
  - ``Right_Cauchy_Green(F)``, ``Left_Cauchy_Green(F)``, ``Green_Lagrangian(F)`` and ``Cauchy_stress_from_PK2(sigma, Grad_u)`` (see :ref:`ud-model-nonlinear-elasticity`).
  - the potentials and second Piola-Kirchhoff tensors of the hyperelastic laws, for instance ``Saint_Venant_Kirchhoff_PK2(Grad_u, params)`` (see :ref:`ud-model-nonlinear-elasticity`).

The macros are expanded inline in the lexical analysis phase. Note that, in the compilation phase, the repeated expressions are automatically factorized and computed only once.

Explicit Differentiation
------------------------
The workspace object automatically differentiates the terms of lower derivation order. However, it is also possible to explicitly differentiate an expression with respect to a variable. One interest is that the automatic differentiation computes the derivative with respect to all the declared variables of the model/workspace, which is not necessarily the expected behavior, for instance when using a potential energy. The syntax is::

  Diff(expression, variable)

For instance, the following expression::

  Diff(u.u, u)

will result in::

  2*(u.Test_u)

So that::

  Grad_u:Grad_test_u + Diff(u.u, u)

is a valid expression. A third argument can be added to the ``Diff`` command to specify the direction::

  Diff(expression, variable, direction)

in that case, it replaces ``Test_variable`` with the expression ``direction``, which has to be of the same dimension as ``variable``. It computes the derivative of ``expression`` with respect to ``variable`` in the direction ``direction``.
For instance::

  Diff(u.u, u, v)

will result in::

  2*(u.v)

if ``v`` is any valid expression of the same dimension as ``u``.

Explicit Gradient
-----------------
It is possible to ask for the symbolic computation of the gradient of an expression with::

  Grad(expression)

It is computed as far as possible. The limitations come from the fact that |gf| is limited to second order derivatives of the shape functions, and that nonlinear operators only provide first and second order derivatives.

Of course::

  Grad(u)

is equivalent to::

  Grad_u

for a variable ``u``.

.. _ud-gasm-high-transf:

Interpolate transformations
---------------------------

The ``Interpolate`` operation computes integrals between quantities defined either on different parts of a mesh or even on different meshes. It is a powerful operation which can compute mortar matrices or take periodic conditions into account. However, one has to remember that it is based on interpolation, which may have a non-negligible computational cost.

To use this feature, the user first has to declare to the workspace or model object an interpolate transformation, which describes the map between the current integration point and the point lying on the same mesh or on another mesh.

Several kinds of transformations have been implemented. The first one, described hereafter, is a transformation defined by an expression. A second one corresponds to the raytracing contact detection (see :ref:`ud-model-contact-friction_raytrace_inter_trans`). Some other transformations (neighbor element and element extrapolation) are described in the next sections.

The transformation defined by an expression can be added to the workspace or to the model with the command::

  add_interpolate_transformation_from_expression
    (workspace, transname, source_mesh, target_mesh, expr);

or::

  add_interpolate_transformation_from_expression
    (model, transname, source_mesh, target_mesh, expr);

where ``workspace`` is a workspace object, ``model`` a model object, ``transname`` is the name given to the transformation, ``source_mesh`` the mesh on which the integration occurs, ``target_mesh`` the mesh on which the interpolation is performed and ``expr`` is a regular GWFL expression which may contain references to the variables of the workspace/model.

For instance, an expression::

  add_interpolate_transformation_from_expression
    (model, "my_transformation", my_mesh, my_mesh, "X-[1;0]");

integrates expressions at the current position with a shift of -1 in the first coordinate. This simple kind of transformation can be used to prescribe a periodic condition.

Of course, more complex expressions can be used, such as::

  add_interpolate_transformation_from_expression
    (model, "my_transformation", my_mesh, my_second_mesh, "[X[1]cos(X[2]); X[1]sin(X[2])]");

  add_interpolate_transformation_from_expression
    (model, "my_transformation", my_mesh, my_mesh, "X+u");

where ``u`` is a vector variable of the workspace/model.

Once a transformation is defined in the workspace/model, one can interpolate a variable or its test functions, the position or the unit normal vector to a boundary with one of these expressions::

  Interpolate(Normal, transname)
  Interpolate(X, transname)
  Interpolate(element_K, transname)
  Interpolate(element_B, transname)
  Interpolate(u, transname)
  Interpolate(Grad_u, transname)
  Interpolate(Div_u, transname)
  Interpolate(Hess_u, transname)
  Interpolate(Test_u, transname)
  Interpolate(Grad_Test_u, transname)
  Interpolate(Div_Test_u, transname)
  Interpolate(Hess_Test_u, transname)

where ``u`` is the name of the variable to be interpolated.

For instance, the assembly expression to prescribe the equality of a variable ``u`` with its interpolation (for instance for prescribing a periodic boundary condition) with a multiplier ``lambda`` could be written::

  (Interpolate(u,my_transformation)-u)*lambda

(see :file:`demo\_periodic\_laplacian.m` in the :file:`interface/tests/matlab-octave` directory).

In some situations, the interpolation of a point may fail if the transformed point is outside the target mesh. Both to treat this case and to allow the transformation to distinguish other cases (see :ref:`ud-model-contact-friction_raytrace_inter_trans` for the differentiation between rigid bodies and deformable ones in the Raytracing_interpolate_transformation) the transformation returns an integer identifier to the weak form language. A value 0 of this identifier means that no corresponding location has been found on the target mesh. A value of 1 means that a corresponding point has been found. This identifier can be used with the following special command of GWFL::

  Interpolate_filter(transname, expr, i)

where ``transname`` is the name of the transformation, ``expr`` is the expression to be evaluated and ``i`` the value of the returned integer identifier for which the expression has to be computed. Note that ``i`` can be omitted; in that case, the expression is evaluated for a nonzero identifier (i.e. when a corresponding point has been found). For instance, the previous assembly expression to prescribe the equality of a variable ``u`` with its interpolation could be written::

  Interpolate_filter(transmane, Interpolate(u,my_transformation)-u)*lambda)
  + Interpolate_filter(transmane, lambda*lambda, 0)

In that case, the equality is only prescribed in the part of the domain where the transformation succeeds, and in the other part, the multiplier is forced to vanish.


**CAUTION**: When some variables are used in the transformation, the computation of the tangent system takes this dependence into account. However, the second derivative of a transformation with respect to the variables it uses has not been implemented. Thus, such a transformation is not allowed in the definition of a potential, since it cannot be differentiated twice.

Element extrapolation transformation
------------------------------------

A specific transformation (see the previous section) is defined for the evaluation of some quantities by extrapolation from another element (in general a neighbor element). Strictly speaking, this is not a transformation, since the point location remains unchanged, but the evaluation is made on another element, by extrapolating its shape functions outside it. This transformation is used for stabilization terms in fictitious domain applications (with cut elements), where it is more robust to extrapolate some quantities from a neighbor element having a sufficiently large intersection with the real domain than to evaluate them on the current element when its intersection with the real domain is small. The functions which add such a transformation to a model or a workspace are::

  add_element_extrapolation_transformation
  (model, transname, my_mesh, std::map<size_type, size_type> &elt_corr);

  add_element_extrapolation_transformation
  (workspace, transname, my_mesh, std::map<size_type, size_type> &elt_corr);

The map elt_corr should contain the correspondences between the elements where the transformation is applied and the respective elements where the extrapolation is made. On the elements not listed in the map, no transformation is applied and the evaluation is performed normally on the current element.

The following functions change the element correspondence of a previously added element extrapolation transformation::

  set_element_extrapolation_correspondence
  (model, transname, std::map<size_type, size_type> &elt_corr);
  
  set_element_extrapolation_correspondence
  (workspace, transname, std::map<size_type, size_type> &elt_corr);


.. _ud-gasm-high-inter-elt-disc:

Evaluating discontinuities across inter-element edges/faces
-----------------------------------------------------------

A specific interpolate transformation (see the previous sections), called ``neighbor_element``, is defined by default in all models. This transformation can only be used when a computation is made on an internal edge/face of a mesh, i.e. an element face shared by at least two elements. It computes the jumps of a variable across inter-element faces. It is particularly suitable to implement discontinuous Galerkin and interior penalty methods, ghost penalty terms or a posteriori estimators. The expressions::

  Interpolate(Normal, neighbor_element)
  Interpolate(X, neighbor_element)
  Interpolate(u, neighbor_element)
  Interpolate(Grad_u, neighbor_element)
  Interpolate(Div_u, neighbor_element)
  Interpolate(Hess_u, neighbor_element)
  Interpolate(Test_u, neighbor_element)
  Interpolate(Grad_Test_u, neighbor_element)
  Interpolate(Div_Test_u, neighbor_element)
  Interpolate(Hess_Test_u, neighbor_element)

are available (as with any other interpolate transformation) and compute a field at the current point, but on the neighbor element. Of course, ``Interpolate(X, neighbor_element)`` has no specific interest, since it returns the same result as ``X``. Similarly, in most cases, ``Interpolate(Normal, neighbor_element)`` returns the opposite of ``Normal``, except for instance for 2D shell elements in a 3D mesh, where it is of interest.

The jump on a variable ``u`` can be computed with::

  u-Interpolate(u, neighbor_element)

and a penalization term of the jump can be written::

  (u-Interpolate(u, neighbor_element))*(Test_u-Interpolate(Test_u, neighbor_element))

Note that the region representing the set of all internal faces of a mesh can be obtained with the function::

  mr_internal_face = inner_faces_of_mesh(my_mesh, mr)

where ``mr`` is an optional mesh region. If ``mr`` is specified, only the faces internal to this region are returned. An important aspect is that each face is represented only once, on one of the two neighbor elements, arbitrarily chosen.

See for instance :file:`interface/tests/python/demo_laplacian_DG.py` or :file:`interface/tests/matlab-octave/demo_laplacian_DG.m` for an example.

Compared to other interpolate transformations, this transformation is more optimized and benefits from the precomputations of finite elements and geometric transformations.

.. _ud-gasm-high-secondary-dom:

Double domain integrals or terms (convolution - Kernel - Exchange integrals)
----------------------------------------------------------------------------

In some very special cases, it can be interesting to compute an integral on the direct product of two domains, i.e. a double integral such as for instance

.. math::

   \int_{\Omega_1}\int_{\Omega_2}k(x,y)u(x)v(y)dydx,

where :math:`k(x,y)` is a given kernel, :math:`u` a quantity defined on :math:`\Omega_1` and :math:`v` a quantity defined on :math:`\Omega_2`, possibly with :math:`\Omega_1` and :math:`\Omega_2` the same domain. This can be interesting either to compute such an integral or to define an interaction term between two variables defined on two different domains.

CAUTION: Of course, this kind of term has to be used with great care, since it naturally leads to dense stiffness or tangent matrices.


GWFL provides a mechanism to compute such a term. First, the secondary domain has to be declared in the workspace/model with its integration methods. The addition of a standard secondary domain can be done with one of the two following functions::

  add_standard_secondary_domain(model, domain_name, mim, region);

  add_standard_secondary_domain(workspace, domain_name, mim, region);

where ``model`` or ``workspace`` is the model or workspace where the secondary domain has to be declared, ``domain_name`` is a string for the identification of this domain together with the mesh region and integration method, ``mim`` the integration method and ``region`` a mesh region. Note that with these standard secondary domains, the integration is done on the whole region for each element of the primary domain. It can be useful to implement specific secondary domains, which restrict the integration to the elements needed for each element of the primary domain. A structure is dedicated to this in |gf|.

Once a secondary domain has been declared, a GWFL expression can be assembled on the direct product of the current domain and the secondary domain, by adding the name of the secondary domain to the ``add_expression`` method of the workspace object, or with the ``add_linear_twodomain_term``, ``add_nonlinear_twodomain_term`` or ``add_twodomain_source_term`` functions::

  workspace.add_expression(expr, mim, region, derivative_order, secondary_domain)
  add_twodomain_source_term(model, mim, expr, region, secondary_domain)
  add_linear_twodomain_term(model, mim, expr, region, secondary_domain)
  add_nonlinear_twodomain_term(model, mim, expr, region, secondary_domain)

For the use with the Python/Scilab/Octave/Matlab interfaces, see the documentation of the ``gf_asm`` command and of the ``model`` object.


Inside a GWFL expression, one can refer to the unit normal vector to a boundary, to the current position or to the value of a variable on the secondary domain with the expressions::

  Secondary_domain(Normal)
  Secondary_domain(X)
  Secondary_domain(u)
  Secondary_domain(Grad_u)
  Secondary_domain(Div_u)
  Secondary_domain(Hess_u)
  Secondary_domain(Test_u)
  Secondary_domain(Grad_Test_u)
  Secondary_domain(Div_Test_u)
  Secondary_domain(Hess_Test_u)

For instance, a term like

.. math::

   \int_{\Omega_1}\int_{\Omega_1}e^{-\|x-y\|}u(x)u(y)dydx,

would correspond to the following weak form language expression::

  exp(Norm(X-Secondary_domain(X)))*u*Secondary_domain(u)


.. _ud-gasm-high-elem-trans:

Elementary transformations
--------------------------

An elementary transformation is a linear transformation of the shape
functions, given by a matrix (which may depend on the element) applied
to the local degrees of freedom at the element level. An example of definition
of an elementary transformation can be found in the file
:file:`src/getfem_linearized_plates.cc`. It can be used for instance to define a local
projection of a finite element on a lower level element, to perform a
reduction such as the one used in MITC elements.

Once a transformation is defined, it can be added to the model/workspace with
the method::

  model.add_elementary_transformation(transname, pelementary_transformation)

where ``pelementary_transformation`` is a pointer to an object deriving from ``virtual_elementary_transformation``. Once it is added to the model/workspace, it is possible to use the following expressions in GWFL::

  Elementary_transformation(u, transname[, dest])
  Elementary_transformation(Grad_u, transname[, dest])
  Elementary_transformation(Div_u, transname[, dest])
  Elementary_transformation(Hess_u, transname[, dest])
  Elementary_transformation(Test_u, transname[, dest])
  Elementary_transformation(Grad_Test_u, transname[, dest])
  Elementary_transformation(Div_Test_u, transname[, dest])
  Elementary_transformation(Hess_Test_u, transname[, dest])

where ``u`` is one of the FEM variables of the model/workspace, and ``dest`` is an optional parameter, the name of a variable or data of the model whose fem is the target fem of the transformation. If omitted, the transformation is from the fem of the first variable to itself.

A typical transformation is the projection on the rotated RT0 element for two-dimensional elements, which is an ingredient of the MITC plate element. It can be added with the function (defined in :file:`src/getfem/getfem_linearized_plates.h`)::

  add_2D_rotated_RT0_projection(model, transname)

Some other transformations are available for Hybrid High-Order methods (HHO methods, see :ref:`ud-hho` for more information). These transformations correspond to the reconstruction of the gradient of a variable or of the variable itself, the HHO methods having separate discretizations on the interior of the element and on its faces. The different transformations can be added with the functions (defined in :file:`src/getfem/getfem_HHO.h`)::

  add_HHO_reconstructed_gradient(model, transname);
  add_HHO_reconstructed_symmetrized_gradient(model, transname);

  void add_HHO_reconstructed_value(model, transname);
  void add_HHO_reconstructed_symmetrized_value(model, transname);

  void add_HHO_stabilization(model, transname);
  void add_HHO_symmetrized_stabilization(model, transname);


.. _ud-gasm-high_xfem:

Xfem discontinuity evaluation (with mesh_fem_level_set)
-------------------------------------------------------

When using a fem cut by a level-set (with fem_level_set or mesh_fem_level_set objects), it is often useful to integrate the jump of a variable, the jump of its gradient or its average value. For this purpose, GWFL provides the following expressions for ``u`` a FEM variable::

  Xfem_plus(u)
  Xfem_plus(Grad_u)
  Xfem_plus(Div_u)
  Xfem_plus(Hess_u)
  Xfem_plus(Test_u)
  Xfem_plus(Test_Grad_u)
  Xfem_plus(Test_Div_u)
  Xfem_plus(Test_Hess_u)

  Xfem_minus(u)
  Xfem_minus(Grad_u)
  Xfem_minus(Div_u)
  Xfem_minus(Hess_u)
  Xfem_minus(Test_u)
  Xfem_minus(Test_Grad_u)
  Xfem_minus(Test_Div_u)
  Xfem_minus(Test_Hess_u)

which are only available when the evaluation (integration) is made on the curve/surface separating two zones of continuity, i.e. on the zero level-set of a considered level-set function (using a ``mesh_im_level_set`` object). For instance, the jump of the variable ``u`` is given by::

  Xfem_plus(u)-Xfem_minus(u)

and the average by::

  (Xfem_plus(u)+Xfem_minus(u))/2

The value ``Xfem_plus(u)`` is the value of ``u`` on the side where the corresponding level-set function is positive and ``Xfem_minus(u)`` the value of ``u`` on the side where the level-set function is negative.

Additionally, note that, when integrating on a level-set with a ``mesh_im_level_set`` object, ``Normal`` stands for the unit normal vector to the level-set, in the direction of the gradient of the level-set function.

Storage of sub-expressions in a getfem::im_data object during assembly
----------------------------------------------------------------------

It is possible to store a part of an assembly computation in a vector associated with a getfem::im_data object, for instance to use this computation in another assembly. This is an alternative to the interpolation functions, which avoids computing the same expression twice.

The method to add such an assignment in the assembly is the following for a model or a ga_workspace::

  model.add_assembly_assignments(dataname, expr, region = size_type(-1),
				 order = 1, before = false);

  workspace.add_assignment_expression(dataname, expr,
            region = mesh_region::all_convexes(), order = 1, before = false)

It adds the expression `expr`, evaluated at assembly time and
assigned to the data `dataname`, which has to be of im_data type.
`order` represents the order of assembly where this assignment has to be
done (potential(0), weak form(1) or tangent system(2) or at each
order(-1)). The default value is 1.
If before = 1, the assignment is performed before the computation
of the other assembly terms, such that the data can be used in the
rest of the assembly as an intermediate result (be careful that it is
still considered as a data: no differentiation of the expression is performed for
the tangent system).
If before = 0 (default), the assignment is done after the assembly terms.

Additionally, in a model, the method::

  model.clear_assembly_assignments()

cancels all the assembly assignments previously added.
