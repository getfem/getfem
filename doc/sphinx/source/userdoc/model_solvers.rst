.. $Id: model.rst 3655 2010-07-17 20:42:08Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: models, model bricks

.. _ud-model-solvers:

Predefined solvers
------------------

Although it is more convenient to build a specific
solver for some problems, a generic solver is available to test your models quickly. It
can also be taken as an example to build your own solver. It is defined in
:file:`src/getfem/getfem_model_solvers.h` and :file:`src/getfem_model_solvers.cc` and the call is::

  getfem::standard_solve(md, iter);

where ``md`` is the model object and ``iter`` is an iteration object from |gmm|.
See also the next section for an example of use.

Note that |sLU| is used as a default linear solver on "small" problems. You can also link |mumps| with |gf| (see section :ref:`ud-linalg`) and use the parallel version. For a real nonlinear problem, it is Newton's method with a scaled residual norm (see :ref:`ud-model-solvers-scaled`), the tolerance of ``iter`` its relative tolerance ``rtol`` and its maximum number of iterations a cap on the linear solves. With a line search, ::

  getfem::newton_search_with_step_control ls;
  getfem::standard_solve(md, iter, getfem::rselect_linear_solver(md, "auto"), ls);

it is Newton's method with this line search (the default before GetFEM 6.0, and for complex problems), with the stopping criterion below.

Note also that it is possible to disable some variables
(with the method md.disable_variable(varname) of the model object) in order to
solve the problem only with respect to a subset of variables (the
disabled variables are then considered as data), for instance to
replace the global Newton strategy with a fixed point one.

Let us recall that a standard initialization for the iter object is the following (see the Gmm++ documentation on :ref:`gmm-iter`)::

  gmm::iteration iter(1E-7, 1, 200);

where ``1E-7`` is the relative tolerance for the stopping criterion, `1` is the noisy option and `200` is the maximum number of iterations. The stopping criterion of Newton's method is built as follows. For a relative tolerance :math:`\varepsilon`, the algorithm stops when:

.. math::

  \min\left( \|F(u)\|_1 / \max(L, 10^{-25}) ~, ~~ \|h\|_1 / \max(\|u\|_1, 10^{-25})\right) < \varepsilon

where :math:`F(u)` is the residual vector, :math:`\|\cdot\|_1` is the classical 1-norm in :math:`\rm I\hspace{-0.15em}R^n`, :math:`h` is the search direction given by Newton's algorithm, :math:`L` is the norm of an estimate of the external loads (coming from source term and Dirichlet bricks) and :math:`u` is the current state of the searched variable. The maximum taken with :math:`10^{-25}` avoids pathological cases when :math:`L` and/or :math:`u` vanish.


.. index:: Newton's method, scaled residual, NLEQ-ERR, NLEQ-RES

.. _ud-model-solvers-scaled:

Newton's method with a scaled residual norm
+++++++++++++++++++++++++++++++++++++++++++

The test above compares norms of residuals whose rows may have very
different units: the equations of a temperature and of a magnetic potential,
of a displacement and of a multiplier. A residual dominated by one of them
can make the line search refuse a correct step, and an absolute tolerance
can be out of reach for the others (the rounding errors of a large source
term). A second solver, adapted from GetFEM-rs
(https://github.com/getfem/getfem-rs), measures the residual in a norm
scaled by the diagonal of the tangent matrix::

  getfem::scaled_newton_options opt;  // opt.rtol = 1e-8 ...
  getfem::scaled_newton_report rep
    = getfem::scaled_newton_solve(md, getfem::rselect_linear_solver(md, "auto"), opt);
  if (!rep.converged) cout << rep.message << endl;

For real models. The norm is

.. math::

  \|R\|_D^2 = \sum_i \frac{R_i^2}{|D_{ii}|},

where :math:`D` is the diagonal of the tangent matrix at the initial
values: each row is in units of energy, whatever the unit of its variable.
A row without diagonal (a multiplier) gets the Schur complement estimate
:math:`\sum_j K_{ij}^2/|K_{jj}|` over the columns :math:`j` with one; a row
without either has no weight and is tested per variable, relatively to its
largest residual in the solve. The rows of condensed internal variables
count by their own block, :math:`\sum_i |R_i\,(K_{QQ}^{-1}R_Q)_i|`. The
solve converges when

.. math::

  \|R\|_D \le \texttt{rtol}\,\|R_0\|_D \quad \text{or} \quad \|R\| \le \texttt{atol},

:math:`R_0` the residual at the initial values (``rtol`` = :math:`10^{-8}`
by default, ``atol`` = 0: no absolute test), or when a step no longer
halves :math:`\|R\|_D` while it is at the rounding level of the terms,
:math:`\|R\|_D \le 10^3\,\varepsilon\,\big\|\,|K|\,|u|\,\big\|_D`
(:math:`\varepsilon` the machine precision; the report then says so: the
relative tolerance was below round-off, for instance with a small initial
residual). The methods are tried in turn, each one from the initial
values (``opt.methods``):

- full Newton steps with a watchdog: a step is taken whole (halved only to
  keep the residual finite), even when :math:`\|R\|_D` increases, but not
  twice in a row nor for more than 10 steps above the last state that
  decreased it (the checkpoint); then back to the checkpoint and a Newton
  step from it halved until :math:`\|R\|_D` decreases. A step that
  overshoots and is corrected by the next one (at a change of contact
  status, for instance) is kept, a diverging one is not. When no step from
  the checkpoint decreases :math:`\|R\|_D`, on a kink of a nonsmooth
  residual (a contact condition from a state exactly at the limit), a step
  of :math:`10^{-3}` is taken anyway, at most 3 times; abandoned when none
  decreases it then, or when :math:`\|R\|_D` is not halved in 20 steps;
- NLEQ-ERR, the error oriented global Newton method of Deuflhard
  ([Deuflhard2004]_, chapter 3): the damping factor is predicted and corrected
  from the simplified Newton correction :math:`J_k^{-1}R(u_k + \lambda
  h_k)`, measured in the norm :math:`(\sum_i d_i h_i^2)^{1/2}` with the
  :math:`d_i` of :math:`\|\cdot\|_D`, an energy in the same units for all
  the variables (smooth problems);
- NLEQ-RES, the residual based one, in the norm :math:`\|\cdot\|_D`
  (non-smooth problems: contact).

A damped method is abandoned when its damping factor falls below
:math:`10^{-8}` or :math:`\|R\|_D` is not halved in 20 steps. Any method
is abandoned when it crawls: 3 steps in a row below :math:`10^{-3}`
decreasing :math:`\|R\|_D` by less than 1% (a damping going to 0 with the
residual stuck). ``max_iter``
(1000 by default) caps the linear solves of all the methods; an iterative
linear solver has a relative tolerance of ``rtol``/100 and at most 10000
iterations; when the tangent matrix is singular, the state is perturbed
(as by the standard solver) and the linear solve repeated, 4 times at
most. A linear model is
solved by one linear solve. The report gives the number of linear solves,
the method that converged, the residuals and, when the solve does not
converge, the reasons.

In the Python, Matlab and Scilab interfaces, it is the default solver of
the solve command of a real model (``md.solve()``); the options
``'rtol'``, ``'atol'`` or ``'methods'`` set it, for instance
``md.solve('rtol', 1e-10)`` or ``md.solve('rtol', 1e-8, 'methods',
'newton,nleq_res')``, and the third output is then the message of the
solver. The options ``'lsearch'``, ``'max_res'`` or ``'diverged_res'``
select Newton's method with a line search (``md.solve('lsearch',
'default')`` the previous default solver).

.. index:: admissibility brick, Admissible, domain of a model

.. _ud-model-solvers-admissibility:

States out of the domain of a model
+++++++++++++++++++++++++++++++++++

A Newton step may leave the domain where a model makes sense: an inverted
element in large deformations (:math:`\det F \le 0`), a plastic multiplier
beyond its bound. The residual may then still be finite but absurd, and the
solve lost. The GWFL function ``Admissible(t)``, 0 for :math:`t > 0` and
NaN otherwise, with a zero derivative, checks that a scalar expression
stays positive at the integration points (the interpolated values, whatever
the finite element method)::

  getfem::add_nonlinear_term(md, mim, law
     + " + Admissible(Det(Id(meshdim)+Grad_u))*Test_u(1)");

It adds nothing to the tangent matrix, and makes the residual NaN when the
expression is not positive. All the solvers take a residual that is not
finite for a state out of the domain, and reduce their step. In the same
term as the law, on the same integration method and region, the
computation of the expression is shared with it. ``getfem::admissibility_term``
writes the term for a variable, and ``getfem::add_admissibility_brick``
adds it as a brick of its own. The finite strain elasticity, nonlinear
elasticity and finite strain elastoplasticity bricks include theirs
(:math:`\det F > 0`, and :math:`1 - 2\xi > 0` for the plastic multiplier
:math:`\xi`).

.. index:: Newton's method (history)

History of a solve
++++++++++++++++++

To follow a nonlinear solve, or to compare strategies on a difficult
problem, both solvers record their accepted steps, each a
``getfem::newton_step``: the method, the residual :math:`\|R\|` (2-norm)
after the step, the scaled residual :math:`\|R\|_D` (scaled solver, -1
otherwise), the norm of the Newton direction :math:`h`, the fraction of it
taken (line search, damping factor), the load factor of the Newton method
with step control (1 otherwise), the evaluations of the residual and the
linear solves in the step::

  getfem::newton_history history;
  getfem::standard_solve(md, iter, getfem::rselect_linear_solver(md, "auto"),
                         ls, &history);   // ls: a line search

``rep.history`` holds that of ``scaled_newton_solve``, the steps of all the
methods tried. In the interfaces, the option ``'history'`` adds a fourth
output, an array of one row per step with these eight columns (the
method: 0 for Newton with a line search, 1 with step control, 2 for full
Newton steps, 3 for NLEQ-ERR, 4 for NLEQ-RES):

.. code-block:: python

  nit, converged, info, history = md.solve('rtol', 1e-10, 'history')
