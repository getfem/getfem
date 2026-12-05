.. $Id: model.rst 3655 2010-07-17 20:42:08Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: models, model bricks

.. _ud-model-time-integration:



The model tools for the integration of transient problems
---------------------------------------------------------

Although a time integration scheme can be written directly with the model object by describing the problem to be solved at each iteration, the model object provides some basic tools to facilitate the writing of such schemes. These tools are based on the following basic principles:

* The original variables of the model represent the state of the system to be solved at the current time step (say step n). This is the case even for a midpoint scheme, mainly because if one needs to apply different schemes to different variables of the system, all variables should describe the system at a unique time step.

* Some data are added to the model to represent the state of the system at previous time steps. For classical one-step schemes (for the moment, only one-step schemes are provided), only the previous time step is stored. For instance, if `u` is a variable (thus represented at step n), `Previous_u`, `Previous2_u`, `Previous3_u` are the data representing the state of the variable at the previous time steps (steps n-1, n-2 and n-3).

* Some intermediate variables are added to the model to represent the time derivative (and the second order time derivative for second order problems). For instance, if `u` is a variable, `Dot_u` represents the first order time derivative of `u` and `Dot2_u` the second order one. One can refer to these variables in the model to add a brick on them or to use them in GWFL, the generic weak form language. However, they are not considered as independent variables: they are linked to their corresponding original variable (in an affine way) by the time integration scheme. Most schemes also need the time derivative at the previous time step and add the data `Previous_Dot_u` and possibly `Previous_Dot2_u` to the model.

* A different time integration scheme can be applied on each variable of the model. Note that most of the time, multiplier variables, and more generally variables for which no time derivative is used, do not need a time integration scheme.

* The data `t` represents the time parameter and can be used (either in GWFL or as a parameter of some bricks). Before the assembly of the system, the data `t` is automatically updated to the time step `n`.

* The problem to be solved at each iteration corresponds to the formulation of the transient problem in its natural (weak) formulation in which the velocity and the acceleration are expressed by the intermediate variables introduced. For instance, the translation into GWFL of the problem

  .. math::

    \dot{u}(t,x) - \Delta u(t,x) = \sin(t)

  can simply be::

    Dot_u*Test_u + Grad_u.Grad_Test_u - sin(t)*Test_u

  (even though, of course, in this situation, the use of linear bricks is preferable for efficiency reasons)

* For all implemented one-step schemes, the time step can be changed from one iteration to another for both first and second order in time problems (or even quasi-static problems).

* A scheme for second order in time problems (resp. first order in time) can be applied to a second or first order in time or even to a quasi-static problem (resp. to a first order or quasi-static problem) without any difficulty, except that the initial data corresponding to the velocity/displacement have to be initialized according to the order of the scheme. Conversely, of course, a scheme for first order problems cannot be applied to a second order in time problem.


The implicit theta-method for first-order problems
**************************************************

For a problem which reads

.. math::

  M\dot{U} = F(U)

where :math:`F(U)` might be nonlinear (and may depend on some other variables for coupled problems), for :math:`dt` a time step, :math:`V = \dot{U}` and :math:`U^n, V^n` the approximations of :math:`U, V` at time :math:`ndt`, the theta-method reads

.. math::

  \left\{ \begin{array}{l}
  U^n = U^{n-1} + dt(\theta V^n + (1-\theta) V^{n-1}), \\
  MV^n = F(U^n),
  \end{array}\right.

for :math:`\theta \in (0, 1]` the parameter of the theta-method (for :math:`\theta = 0`, the method corresponds to the forward Euler method and is not an implicit scheme) and for :math:`U^{n-1}, V^{n-1}` given.

Before the first time step, :math:`U^0` should be initialized. However, :math:`V^0` is also needed (except for :math:`\theta = 1`). In this example, it should correspond to :math:`M^{-1}F(U^0)`. For a general coupled problem where :math:`M` might be singular, a generic precomputation of :math:`V^0` is difficult to obtain. Thus :math:`V^0` has to be provided too. Alternatively (see below), the model object (and the standard solve) provides a way to evaluate it by applying a backward Euler scheme on a (very) small time step.


The following formula can be deduced for the time derivative:

.. math::

  V^n = \frac{U^n - U^{n-1}}{\theta dt} - \frac{1-\theta}{\theta}V^{n-1}

When applying this scheme to a variable "u" of the model, the following affine dependent variable is added to the model::

  "Dot_u"

which represents the time derivative of the variable and can be used in brick definitions.

The following data are also added::

  "Previous_u", "Previous_Dot_u"

which correspond to the values of "u" and "Dot_u" at the previous time step.

Before the solve, the data "Previous_u" (corresponding to :math:`U^0` in the example) has to be initialized (except for :math:`\theta = 1`). Again, "Previous_Dot_u" has to be either initialized or pre-computed as described in the next section. The affine dependence of "Dot_u" is thus given by::

  Dot_u = (u - Previous_u)/(theta*dt) - Previous_Dot_u*(1-theta)/theta

This means that "Dot_u" is replaced at assembly time by its expression in terms of "u" (multiplied by :math:`1/(\theta*dt)`) and of a constant remaining part depending on the previous time step.
This scheme is added to a variable with::

  add_theta_method_for_first_order(model &md, const std::string &varname, scalar_type theta);

.. _precomp_time_der_section:

Precomputation of velocity/acceleration
***************************************

Most of the time integration schemes (except, for instance, the backward Euler scheme) need the precomputation of the first or second order time derivative before the initial time step (for instance :math:`V^0` for the theta-method for first order problems, :math:`A^0` for second order problems ...).

The user can either initialize these derivatives or ask the model to approximate them automatically.


The method used (for the moment) to approximate the supplementary derivatives can be explained on the example of the solution of

.. math::

  M\dot{U} = F(U)

with a theta-method (see the previous section). In order to approximate :math:`V_0`, the theta-method is applied for :math:`\theta = 1` (i.e. a backward Euler scheme) on a very small time step. This is possible since the backward Euler scheme does not need an initial time derivative. Then the time derivative computed by the backward Euler scheme at the end of the very small time step is simply used as an approximation of the initial time derivative.


For a model `md`, the following instructions::

   model.perform_init_time_derivative(ddt);
   standard_solve(model, iter);

automatically approximate the initial time derivative. The parameter `ddt` corresponds to the small time step used to perform the approximation. Typically, `ddt = dt/20` can be used, where `dt` is the time step used to approximate the transient problem (see the example below).

The implicit theta-method for second-order problems
***************************************************

For a problem which reads

.. math::

  M\ddot{U} = F(U)

where :math:`F(U)` might be nonlinear (and may depend on some other variables for coupled problems), for :math:`dt` a time step, :math:`V = \dot{U}`, :math:`A = \ddot{U}` and :math:`U^n, V^n, A^n` the approximations of :math:`U, V, A` at time :math:`ndt`, the theta-method reads

.. math::

  \left\{ \begin{array}{l}
  U^n = U^{n-1} + dt(\theta V^n + (1-\theta) V^{n-1}), \\
  V^n = V^{n-1} + dt(\theta A^n + (1-\theta) A^{n-1}), \\
  MA^n = F(U^n),
  \end{array}\right.

for :math:`\theta \in (0, 1]` the parameter of the theta-method (for :math:`\theta = 0`, the method corresponds to the forward Euler method and is not an implicit scheme) and for :math:`U^{n-1}, V^{n-1}, A^{n-1}` given.

At the first time step, :math:`U^0, V^0` should be given and :math:`A^0` is to be given or pre-computed (except for :math:`\theta = 1`).

The following formula can be deduced for the time derivative:

.. math::

  V^n = \frac{U^n - U^{n-1}}{\theta dt} - \frac{1-\theta}{\theta}V^{n-1}

  A^n = \frac{U^n - U^{n-1}}{\theta^2 dt^2} - \frac{1}{\theta^2dt}V^{n-1} - \frac{1-\theta}{\theta}A^{n-1}

When applying this scheme to a variable "u" of the model, the following affine dependent variables are added to the model::

  "Dot_u", "Dot2_u"

which represent the first and second order time derivatives of the variable and can be used in brick definitions.

The following data are also added::

  "Previous_u", "Previous_Dot_u", "Previous_Dot2_u"

which correspond to the values of "u", "Dot_u" and "Dot2_u" at the previous time step.

Before the solve, the data "Previous_u" and "Previous_Dot_u" (corresponding to :math:`U^0` and :math:`V^0` in the example) have to be initialized and "Previous_Dot2_u" should be either initialized or precomputed (see the previous section, and except for :math:`\theta = 1`). The affine dependences are thus given by::

  Dot_u = (u - Previous_u)/(theta*dt) - Previous_Dot_u*(1-theta)/theta
  Dot2_u = (u - Previous_u)/(theta*theta*dt*dt) - Previous_Dot_u/(theta*theta*dt) - Previous_Dot2_u*(1-theta)/theta

This scheme is added to a variable with::

  add_theta_method_for_second_order(model &md, const std::string &varname,
                                    scalar_type theta);


The implicit Newmark scheme for second order problems
*****************************************************

For a problem which reads

.. math::

  M\ddot{U} = F(U)

where :math:`F(U)` might be nonlinear (and may depend on some other variables for coupled problems), for :math:`dt` a time step, :math:`V = \dot{U}`, :math:`A = \ddot{U}` and :math:`U^n, V^n, A^n` the approximations of :math:`U, V, A` at time :math:`ndt`, the Newmark scheme reads

.. math::

  \left\{ \begin{array}{l}
  U^n = U^{n-1} + dtV^n + \frac{dt^2}{2}(2\beta V^n + (1-2\beta) V^{n-1}), \\
  V^n = V^{n-1} + dt(\gamma A^n + (1-\gamma) A^{n-1}), \\
  MA^n = F(U^n),
  \end{array}\right.

where :math:`\beta \in (0, 1]` and :math:`\gamma \in [1/2, 1]` are the parameters of the Newmark scheme, and :math:`U^{n-1}, V^{n-1}, A^{n-1}` are given.

At the first time step, :math:`U^0, V^0` should be given and :math:`A^0` is to be given or pre-computed (except for :math:`\beta = 1/2, \gamma = 1`).

The following formula can be deduced for the time derivative:

.. math::

  V^n = \frac{\gamma}{\beta dt}(U^n - U^{n-1}) + \frac{\beta-\gamma}{\beta}V^{n-1} + dt(1-\frac{\gamma}{2\beta})A^{n-1}

  A^n = \frac{U^n - U^{n-1}}{\beta dt^2} - \frac{1}{\beta dt}V^{n-1} - (1/2-\beta)A^{n-1}

When applying this scheme to a variable "u" of the model, the following affine dependent variables are added to the model::

  "Dot_u", "Dot2_u"

which represent the first and second order time derivatives of the variable and can be used in brick definitions.

The following data are also added::

  "Previous_u", "Previous_Dot_u", "Previous_Dot2_u"

which correspond to the values of "u", "Dot_u" and "Dot2_u" at the previous time step.

Before the first solve, the data "Previous_u" and "Previous_Dot_u" (corresponding to :math:`U^0` and :math:`V^0` in the example) have to be initialized. The data "Previous_Dot2_u" is to be given or precomputed (see :ref:`precomp_time_der_section` and except for :math:`\beta = 1/2, \gamma = 1`).


This scheme is added to a variable with::

  add_Newmark_scheme(model &md, const std::string &varname,
                     scalar_type beta, scalar_type gamma);

The implicit Houbolt scheme
***************************

For a problem which reads

.. math::

   (K+\frac{11}{6 dt}C+\frac{2}{dt^2}M) u_{n} = F_{n} + (\frac{5}{dt^2} M + \frac{3}{  dt} C) u_{n-1}
                                                      - (\frac{4}{dt^2} M + \frac{3}{2 dt} C) u_{n-2}
                                                      + (\frac{1}{dt^2} M + \frac{1}{3 dt} C) u_{n-3}

where :math:`dt` is the time step, :math:`M` the matrix in terms of "Dot2_u", :math:`C` the matrix in terms of "Dot_u" and :math:`K` the matrix in terms of "u".
The affine dependences are thus given by::

   Dot_u  = 1/(6*dt)*(11*u-18*Previous_u+9*Previous2_u-2*Previous3_u)
   Dot2_u = 1/(dt**2)*(2*u-5*Previous_u+4*Previous2_u-Previous3_u)

When applying this scheme to a variable "u" of the model, the following affine dependent variables are added to the model::

  "Dot_u", "Dot2_u"

which represent the first and second order time derivatives of the variable and can be used in brick definitions.

The following data are also added::
 
  "Previous_u", "Previous2_u", "Previous3_u"

which correspond to the values of "u" at the time steps n-1, n-2 and n-3.

Before the solve, the data "Previous_u", "Previous2_u" and "Previous3_u" (corresponding to :math:`U^0` in the example) have to be initialized.

This scheme is added to a variable with::
 
  add_Houbolt_scheme(model &md, const std::string &varname);

Transient terms
***************

As explained in the previous sections, some intermediate variables are added to the model in order to represent the time derivative of the variables on which the scheme is applied. Once again, if "u" is such a variable, "Dot_u" represents the time derivative of "u" approximated by the scheme.

This also means that "Dot_u" (and "Dot2_u" for second order in time problems) can be used to express the transient terms. In GWFL, the term:

.. math::

  \int_{\Omega} \dot{u} v dx

can be simply expressed by::

  Dot_u*Test_u

Similarly, every existing model brick of |gf| can be applied to "Dot_u". This is the case for instance with::

   getfem::add_mass_brick(model, mim, "Dot_u");

which adds the same transient term.

VERY IMPORTANT: When adding an existing model brick applied to an affine dependent variable such as "Dot_u", it is always assumed that the corresponding test function is the one of the corresponding original variable (i.e. "Test_u" here). In other words, "Test_Dot_u", the test variable corresponding to the velocity, is not used. This corresponds to the choice made to solve the problem in terms of the original variable, so that the test function corresponds to the original variable.

Another example of a model brick which can be used to account for a Kelvin-Voigt linearized viscosity term is the linearized elasticity brick::

   getfem::add_isotropic_linearized_elasticity_brick(model, mim, "Dot_u", "lambda_viscosity", "mu_viscosity");

when applied to an order two transient elasticity problem.

Computation on the sequence of time steps
*****************************************

Typically, the solve on the successive time steps takes the following form::


  for (scalar_type t = 0.; t < T; t += dt) { // time loop

    // Eventually compute here some time dependent terms

    iter.init();
    getfem::standard_solve(model, iter);

    // + Do something with the solution (plot or store it)

    model.shift_variables_for_time_integration();
  }

Note that the call of the method::

  model.shift_variables_for_time_integration();

is needed between two time steps, since it copies the current value of the variables (`u` and `Dot_u` for instance) to the previous ones (`Previous_u` and `Previous_Dot_u`).

Boundary conditions
*******************

Standard boundary conditions can of course be applied normally to the different variables. By default, applying Dirichlet, Neumann or contact boundary conditions to the unknown simply means that the conditions are prescribed on the variable at the current time step n.


Small example: heat equation
****************************

The complete compilable program corresponds to the test program :file:`tests/heat_equation.cc` of the |gf| distribution. See also :file:`interface/tests/matlab-octave/demo_wave_equation.m` for an example of a second order in time problem with the Matlab interface.

Assuming that `mf_u` and `mim` are valid finite element and integration methods defined on a valid mesh, the following code approximates the evolution of the temperature on the mesh, assuming a unit diffusion coefficient::

  getfem::model model;
  model.add_fem_variable("u", mf_u, 2); // Main unknown of the problem

  getfem::add_Laplacian_brick(model, mim, "u"); // Laplace term

  // Volumic source term.
  getfem::add_source_term_generic_assembly_brick(model, mim, "sin(t)*Test_u");


  // Dirichlet condition.
  getfem::add_Dirichlet_condition_with_multipliers
      (model, mim, "u", mf_u, DIRICHLET_BOUNDARY_NUM);

  // transient part.
  getfem::add_theta_method_for_first_order(model, "u", theta);
  getfem::add_mass_brick(model, mim, "Dot_u");

  gmm::iteration iter(residual, 0, 40000);

  model.set_time(0.);        // Init time is 0 (not mandatory)
  model.set_time_step(dt);   // Init of the time step.

  // Null initial value for the temperature.
  gmm::clear(model.set_real_variable("Previous_u"));

  // Automatic computation of Previous_Dot_u
  model.perform_init_time_derivative(dt/20.);
  iter.init();
  standard_solve(model, iter);


  // Iterations in time
  for (scalar_type t = 0.; t < T; t += dt) {

    iter.init();
    getfem::standard_solve(model, iter);

    // + Do something with the solution (plot or store it)

    // Copy the current variables "u" and "Dot_u" into "Previous_u"
    // and "Previous_Dot_u".
    model.shift_variables_for_time_integration();
  }



Implicit/explicit some terms
****************************

...


Explicit schemes
****************

...


Time step adaptation
********************

...

Quasi-static problems
*********************

...


