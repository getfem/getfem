/*===========================================================================

 Copyright (C) 2009-2026 Yves Renard

 This file is a part of GetFEM

 GetFEM  is  free software;  you  can  redistribute  it  and/or modify it
 under  the  terms  of the  GNU  Lesser General Public License as published
 by  the  Free Software Foundation;  either version 3 of the License,  or
 (at your option) any later version along with the GCC Runtime Library
 Exception either version 3.1 or (at your option) any later version.
 This program  is  distributed  in  the  hope  that it will be useful,  but
 WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
 or  FITNESS  FOR  A PARTICULAR PURPOSE.  See the GNU Lesser General Public
 License and GCC Runtime Library Exception for more details.
 You  should  have received a copy of the GNU Lesser General Public License
 along  with  this program. If not, see https://www.gnu.org/licenses/.

===========================================================================*/

#include "getfem/getfem_model_solvers.h"
#include "gmm/gmm_inoutput.h"
#include <iomanip>
#include <sstream>

namespace getfem {

  #define TRACE_SOL 0

  /* ***************************************************************** */
  /*  Intermediary structure for Newton algorithms with getfem::model. */
  /* ***************************************************************** */

  template <typename PLSOLVER>
  class pb_base {
  public:
    typedef typename PLSOLVER::element_type::MATRIX MATRIX;
    typedef typename PLSOLVER::element_type::VECTOR VECTOR;
    typedef typename gmm::linalg_traits<VECTOR>::value_type T;
    typedef typename gmm::number_traits<T>::magnitude_type R;

  protected:
    PLSOLVER linear_solver;
    const MATRIX &K;
    VECTOR &rhs;
    VECTOR state;

  public:
    virtual const VECTOR &residual() const { return rhs; }
    // A norm1 seems to be better than a norm2 (at least for contact problems).
    virtual R residual_norm() { return gmm::vect_norm1(residual()); }
    virtual const VECTOR &state_vector() const { return state; }
    virtual VECTOR &state_vector() { return state; }
    virtual R state_norm() const { return gmm::vect_norm1(state_vector()); }

    virtual void perturbation() {
      R res = gmm::vect_norm2(state), ampl = std::max(res*R(1E-20), R(1E-50));
      std::vector<R> V(gmm::vect_size(state));
      gmm::fill_random(V);
      gmm::add(gmm::scaled(V, ampl), state);
    }

    virtual void add_to_residual(VECTOR &extra_rhs, R mult=1.) {
      if (mult == R(1))       gmm::add(extra_rhs, rhs);
      else if (mult != R(0))  gmm::add(gmm::scaled(extra_rhs, mult), rhs);
    }

    virtual void linear_solve(VECTOR &dr, gmm::iteration &iter) {
      (*linear_solver)(K, dr, rhs, iter);
    }

    // The same with the matrix K0 in place of the tangent matrix
    virtual void linear_solve_with(const MATRIX &K0, VECTOR &dr,
                                   gmm::iteration &iter) {
      (*linear_solver)(K0, dr, rhs, iter);
    }

    const MATRIX &tangent_matrix() const { return K; }
    // The rhs of the linear systems (condensed if there are internal dofs)
    const VECTOR &system_rhs() const { return rhs; }

    pb_base(PLSOLVER linsolv, const MATRIX &K_, VECTOR &rhs_)
      : linear_solver(linsolv), K(K_), rhs(rhs_), state(gmm::vect_size(rhs_)) {}
    virtual ~pb_base() {}
  };

  /* ***************************************************************** */
  /*     Linear model problem.                                         */
  /* ***************************************************************** */
  template <typename PLSOLVER>
  class lin_model_pb : pb_base<PLSOLVER> {
    model &md;
  public:
    using typename pb_base<PLSOLVER>::VECTOR;
    using typename pb_base<PLSOLVER>::R;
    using pb_base<PLSOLVER>::state_vector;
    using pb_base<PLSOLVER>::linear_solve;
    void compute_all() { md.assembly(model::BUILD_ALL); }

    // Normwise backward error |K x - b| / (|K| |x| + |b|) (infinity norms) of
    // the computed state: a solver independent check that the linear solver
    // did not fail (e.g. leaving a zero state after a zero pivot). It does
    // not detect numerically singular matrices: a stable direct solver keeps
    // a small backward error on them.
    R backward_error() const {
      const VECTOR &x = state_vector();
      VECTOR r(gmm::vect_size(this->rhs));
      gmm::mult(this->K, x, r);
      gmm::add(gmm::scaled(this->rhs, typename pb_base<PLSOLVER>::T(-1)), r);
      R den = gmm::mat_norminf(this->K) * gmm::vect_norminf(x)
            + gmm::vect_norminf(this->rhs);
      return (den > R(0)) ? gmm::vect_norminf(r) / den : R(0);
    }

    lin_model_pb(model &, PLSOLVER) = delete;
  };

  template <>
  lin_model_pb<rmodel_plsolver_type>::lin_model_pb
    (model &md_, rmodel_plsolver_type linsolv)
    : pb_base<rmodel_plsolver_type>
      (linsolv, md_.real_tangent_matrix(), md_.set_real_rhs()),
      md(md_)
  { md.from_variables(state_vector()); }
  template <>
  lin_model_pb<cmodel_plsolver_type>::lin_model_pb
    (model &md_, cmodel_plsolver_type linsolv)
    : pb_base<cmodel_plsolver_type>
      (linsolv, md_.complex_tangent_matrix(), md_.set_complex_rhs()),
      md(md_)
  { md.from_variables(state_vector()); }


  /* ***************************************************************** */
  /*     Non-linear model problem.                                     */
  /* ***************************************************************** */
  template <typename PLSOLVER>
  class nonlin_model_pb : protected pb_base<PLSOLVER> {
  public:
    using typename pb_base<PLSOLVER>::VECTOR;
    using typename pb_base<PLSOLVER>::R;
  protected:
    model &md;
    abstract_newton_line_search &ls;
  private:
    VECTOR stateinit; // just a temp used in line_search, could also be mutable
    size_type ls_evaluations = 0;
  public:
    using pb_base<PLSOLVER>::residual;
    using pb_base<PLSOLVER>::residual_norm;
    using pb_base<PLSOLVER>::state_vector;
    using pb_base<PLSOLVER>::state_norm;
    using pb_base<PLSOLVER>::add_to_residual;
    using pb_base<PLSOLVER>::perturbation;
    using pb_base<PLSOLVER>::linear_solve;
    using pb_base<PLSOLVER>::linear_solve_with;
    using pb_base<PLSOLVER>::tangent_matrix;
    using pb_base<PLSOLVER>::system_rhs;

    virtual R approx_external_load_norm() { return md.approx_external_load(); }

    // The evaluations of the residual by the last line search
    size_type line_search_evaluations() const { return ls_evaluations; }

    // The internal dofs: K_QQ^-1 R_Q, after a condensed assembly (none here)
    virtual const VECTOR *internal_correction() const { return nullptr; }

    // The residual, then the tangent matrix
    void evaluate() { compute_residual(); compute_tangent_matrix(); }

    virtual void compute_tangent_matrix() {
      md.to_variables(state_vector());
      md.assembly(model::BUILD_MATRIX);
    }

    virtual void compute_residual() {
      md.to_variables(state_vector());
      md.assembly(model::BUILD_RHS);
    }

    virtual R line_search(VECTOR &dr, const gmm::iteration &iter) {
      size_type nit = 0;
      gmm::resize(stateinit, gmm::vect_size(state_vector()));
      gmm::copy(state_vector(), stateinit);
      R alpha(1), res, /* res_init, */ R0;

      /* res_init = */ res = residual_norm();
      // cout << "first residual = " << residual() << endl << endl;
      R0 = gmm::real(gmm::vect_sp(dr, residual()));
      ls.init_search(res, iter.get_iteration(), R0);
      do {
        alpha = ls.next_try();
        gmm::add(stateinit, gmm::scaled(dr, alpha), state_vector());

        compute_residual();
        res = finite_or_max(residual_norm());
        // cout << "residual = " << residual() << endl << endl;
        R0 = finite_or_max(gmm::real(gmm::vect_sp(dr, residual())));
        ++ nit;
      } while (!ls.is_converged(res, R0));

      if (alpha != ls.converged_value()) {
        alpha = ls.converged_value();
        gmm::add(stateinit, gmm::scaled(dr, alpha), state_vector());
        res = ls.converged_residual();
        compute_residual();
        ++nit;
      }
      ls_evaluations = nit;
      return alpha;
    }

    nonlin_model_pb(model &md_, abstract_newton_line_search &ls_,
                    PLSOLVER linear_solver_) = delete;
  };

  template <>
  nonlin_model_pb<rmodel_plsolver_type>::nonlin_model_pb
    (model &md_, abstract_newton_line_search &ls_, rmodel_plsolver_type linsolv)
    : pb_base<rmodel_plsolver_type>
      (linsolv, md_.real_tangent_matrix(), md_.set_real_rhs()),
      md(md_), ls(ls_)
  { md.from_variables(state_vector()); }
  template <>
  nonlin_model_pb<cmodel_plsolver_type>::nonlin_model_pb
    (model &md_, abstract_newton_line_search &ls_, cmodel_plsolver_type linsolv)
    : pb_base<cmodel_plsolver_type>
      (linsolv, md_.complex_tangent_matrix(), md_.set_complex_rhs()),
      md(md_), ls(ls_)
  { md.from_variables(state_vector()); }



  // K_QQ^-1 R_Q of the internal dofs (real models only)
  template <typename VECTOR>
  const VECTOR *internal_correction_of(const model &) { return nullptr; }
  template <> const model_real_plain_vector *
  internal_correction_of<model_real_plain_vector>(const model &md)
  { return &md.internal_solution(); }

  /* ***************************************************************** */
  /*     Non-linear model problem with internal variable condensation. */
  /* ***************************************************************** */
  template <typename PLSOLVER>
  class nonlin_condensed_model_pb : public nonlin_model_pb<PLSOLVER> {
  public:
    using typename pb_base<PLSOLVER>::MATRIX;
    using typename pb_base<PLSOLVER>::VECTOR;
    using typename pb_base<PLSOLVER>::R;

  private:
    using nonlin_model_pb<PLSOLVER>::md;
    bool condensed_vars;
    const MATRIX &internal_K;
    VECTOR &full_rhs;

  public:
    virtual const VECTOR &residual() const { return full_rhs; }
    // A norm1 seems to be better than a norm2 (at least for contact problems).
    virtual R residual_norm() { return gmm::vect_norm1(full_rhs); }

    using pb_base<PLSOLVER>::state_vector;
    using pb_base<PLSOLVER>::state_norm;

    virtual void add_to_residual(VECTOR &extra_rhs, R mult=1.) {
      if (mult == R(1))      gmm::add(extra_rhs, full_rhs);
      else if (mult != R(0)) gmm::add(gmm::scaled(extra_rhs, mult), full_rhs);
    }

    using pb_base<PLSOLVER>::perturbation;

    virtual void linear_solve(VECTOR &dr, gmm::iteration &iter) {
      VECTOR dr0(md.nb_primary_dof(), R(0));
      pb_base<PLSOLVER>::linear_solve(dr0, iter);
      recover_internal(dr0, dr);
    }

    virtual void linear_solve_with(const MATRIX &K0, VECTOR &dr,
                                   gmm::iteration &iter) {
      VECTOR dr0(md.nb_primary_dof(), R(0));
      pb_base<PLSOLVER>::linear_solve_with(K0, dr0, iter);
      recover_internal(dr0, dr);
    }

    // dr: dr0 on the primary dofs, the condensed ones recovered
    void recover_internal(const VECTOR &dr0, VECTOR &dr) const {
      gmm::sub_interval I_prim(0, md.nb_primary_dof()),
                        I_intern(md.nb_primary_dof(), md.nb_internal_dof());
      gmm::copy(dr0, gmm::sub_vector(dr, I_prim));
      // recover solution of condensed variables: intern_K*prim_sol + intern_sol
      gmm::mult(internal_K,
                gmm::scaled(gmm::sub_vector(dr, I_prim), scalar_type(-1)),
                md.internal_solution(),
                gmm::sub_vector(dr, I_intern));
    }

    virtual const VECTOR *internal_correction() const {
      return condensed_vars ? internal_correction_of<VECTOR>(md) : nullptr;
    }

    virtual void compute_tangent_matrix() {
      md.to_variables(state_vector(), condensed_vars);
      md.assembly(condensed_vars ? model::BUILD_MATRIX_CONDENSED
                                 : model::BUILD_MATRIX);
    }

    virtual void compute_residual() {
      md.to_variables(state_vector(), condensed_vars);
      md.assembly(condensed_vars ? model::BUILD_RHS_WITH_INTERNAL // --> full_rhs
                                 : model::BUILD_RHS);             // ---> rhs (= full_rhs)
    }

    nonlin_condensed_model_pb(model &md_, abstract_newton_line_search &ls_,
                              PLSOLVER linear_solver_) = delete;
  };

  template <>
  nonlin_condensed_model_pb<rmodel_plsolver_type>::nonlin_condensed_model_pb
    (model &md_, abstract_newton_line_search &ls_, rmodel_plsolver_type linsolv)
    : nonlin_model_pb<rmodel_plsolver_type>(md_, ls_, linsolv),
      condensed_vars(md_.has_internal_variables()),
      internal_K(md_.real_tangent_matrix(condensed_vars)),
      full_rhs(md_.set_real_rhs(condensed_vars))
  {
    gmm::resize(state_vector(), md.nb_dof(condensed_vars));
    md.from_variables(state_vector(), condensed_vars);
  }

  template <>
  nonlin_condensed_model_pb<cmodel_plsolver_type>::nonlin_condensed_model_pb
    (model &md_, abstract_newton_line_search &ls_, cmodel_plsolver_type linsolv)
    : nonlin_model_pb<cmodel_plsolver_type>(md_, ls_, linsolv),
      condensed_vars(false), internal_K(md_.complex_tangent_matrix()),
      full_rhs(md_.set_complex_rhs())
  {
    GMM_ASSERT1(false, "No support for internal variable condensation in "
                       "complex valued models.");
  }



  /* ***************************************************************** */
  /*   Linear solvers.                                                 */
  /* ***************************************************************** */
  static rmodel_plsolver_type rdefault_linear_solver(const model &md) {
    return default_linear_solver<model_real_sparse_matrix,
                                 model_real_plain_vector>(md);
  }

  static cmodel_plsolver_type cdefault_linear_solver(const model &md) {
    return default_linear_solver<model_complex_sparse_matrix,
                                 model_complex_plain_vector>(md);
  }

  void default_newton_line_search::init_search(double r, size_t git, double) {
    alpha_min_ratio = 0.9;
    alpha_min = 1e-10;
    alpha_max_ratio = 10.0;
    alpha_mult = 0.25;
    itmax = size_type(-1);
    glob_it = git; if (git <= 1) count_pat = 0;
    conv_alpha = alpha = alpha_old = 1.;
    conv_r = first_res = r; it = 0;
    count = 0;
    max_ratio_reached = false;
  }

  double default_newton_line_search::next_try() {
    alpha_old = alpha; ++it;
    // alpha *= 0.5;
    if (alpha >= 0.4) alpha *= 0.5; else alpha *= alpha_mult;
    return alpha_old;
  }

  bool default_newton_line_search::is_converged(double r, double) {
    // cout << "r = " << r << " alpha = " << alpha_old << " count_pat = " << count_pat << endl;
    if (!max_ratio_reached && r < first_res * alpha_max_ratio) {
      alpha_max_ratio_reached = alpha_old; r_max_ratio_reached = r;
      it_max_ratio_reached = it; max_ratio_reached = true;
    }
    if (max_ratio_reached &&
        r < r_max_ratio_reached * 0.5 &&
        r > first_res * 1.1 && it <= it_max_ratio_reached+1) {
      alpha_max_ratio_reached = alpha_old; r_max_ratio_reached = r;
      it_max_ratio_reached = it;
    }
    if (count == 0 || r < conv_r)
      { conv_r = r; conv_alpha = alpha_old; count = 1; }
    if (conv_r < first_res) ++count;

    if (r < first_res *  alpha_min_ratio)
      { count_pat = 0; return true; }
    if (count>=5 || (alpha < alpha_min && max_ratio_reached) || alpha<1e-15) {
      if (conv_r < first_res * 0.99) count_pat = 0;
      if (/*gmm::random() * 50. < -log(conv_alpha)-4.0 ||*/ count_pat >= 3)
        { conv_r=r_max_ratio_reached; conv_alpha=alpha_max_ratio_reached; }
      if (conv_r >= first_res * 0.999) count_pat++;
      return true;
    }
    return false;
  }


  /* ***************************************************************** */
  /*     Computation of initial values of velocity/acceleration for    */
  /*     time integration schemes.                                     */
  /* ***************************************************************** */

  // solve: the solve of the model (a callable)
  template <typename VECTOR, typename SOLVE>
  void compute_init_values(model &md, SOLVE solve) {

    VECTOR state(md.nb_dof());
    md.from_variables(state);
    md.cancel_init_step();
    md.set_time_integration(2);
    scalar_type dt = md.get_time_step();
    scalar_type ddt = md.get_init_time_step();
    scalar_type t = md.get_time();

    // Solve for ddt
    md.set_time_step(ddt);
    solve();
    md.copy_init_time_derivative();

    // Restore the model state
    md.set_time_step(dt);
    md.set_time(t);
    md.to_variables(state);
    md.set_time_integration(1);
  }

  /* ***************************************************************** */
  /*     Standard solve.                                               */
  /* ***************************************************************** */

  // Time integration: the initial values (true: done, nothing else to
  // solve), or the next time
  template <typename VECTOR, typename SOLVE>
  bool time_step_start(model &md, SOLVE solve) {
    int time_integration = md.is_time_integration();
    if (time_integration) {
      if (time_integration == 1 && md.is_init_step()) {
        compute_init_values<VECTOR>(md, solve);
        return true;
      }
      md.set_time(md.get_time() + md.get_time_step());
      md.call_init_affine_dependent_variables(time_integration);
    }
    return false;
  }

  template <typename PLSOLVER>
  void linear_model_solve(model &md, gmm::iteration &iter, PLSOLVER lsolver) {
    lin_model_pb<PLSOLVER> mdpb(md, lsolver);
    mdpb.compute_all();
    mdpb.linear_solve(mdpb.state_vector(), iter);
    // A failed linear solve must not go unnoticed: on a singular system
    // some direct solvers only print a warning and leave a zero state.
    // Report it through iter.converged().
    double berr = double(mdpb.backward_error());
    if (iter.get_noisy())
      cout << "backward error of the linear solve: " << berr << endl;
    if (!(berr <= std::max(iter.get_resmax(), 1E-8))) { // also catches NaN
      GMM_WARNING1("the linear system has not been solved accurately "
                   "(backward error " << berr << "): singular matrix?");
      iter.enforce_converged(false);
    }
    md.to_variables(mdpb.state_vector()); // copy the state vector into the model variables
  }

  template <typename PLSOLVER>
  void standard_solve(model &md, gmm::iteration &iter,
                      PLSOLVER lsolver,
                      abstract_newton_line_search &ls,
                      newton_history *history) {

    auto solve = [&]() { gmm::iteration iter1 = iter;
                         standard_solve(md, iter1, lsolver, ls); };
    if (time_step_start<typename PLSOLVER::element_type::VECTOR>(md, solve))
      return;

    if (md.is_linear())
      linear_model_solve(md, iter, lsolver);
    else {
      std::unique_ptr<nonlin_model_pb<PLSOLVER>> mdpb;
      if (md.has_internal_variables())
        mdpb = std::make_unique<nonlin_condensed_model_pb<PLSOLVER>>(md, ls, lsolver);
      else
        mdpb = std::make_unique<nonlin_model_pb<PLSOLVER>>(md, ls, lsolver);
      if (dynamic_cast<newton_search_with_step_control *>(&ls))
        Newton_with_step_control(*mdpb, iter, history);
      else
        classical_Newton(*mdpb, iter, history);
      md.to_variables(mdpb->state_vector()); // copy the state vector into the model variables
    }
  }

  void standard_solve(model &md, gmm::iteration &iter,
                      rmodel_plsolver_type lsolver,
                      abstract_newton_line_search &ls,
                      newton_history *history) {
    standard_solve<rmodel_plsolver_type>(md, iter, lsolver, ls, history);
  }

  void standard_solve(model &md, gmm::iteration &iter,
                      cmodel_plsolver_type lsolver,
                      abstract_newton_line_search &ls,
                      newton_history *history) {
    standard_solve<cmodel_plsolver_type>(md, iter, lsolver, ls, history);
  }


  // The default solver of a real nonlinear model: the scaled Newton solver,
  // the resmax of iter its relative tolerance; iter gets the number of
  // linear solves and a residual consistent with the convergence.
  static void scaled_standard_solve(model &md, gmm::iteration &iter,
                                    rmodel_plsolver_type lsolver) {
    scaled_newton_options opt;
    opt.rtol = iter.get_resmax();
    opt.max_iter = std::min(iter.get_maxiter(), opt.max_iter);
    opt.noisy = iter.get_noisy();
    scaled_newton_report rep = scaled_newton_solve(md, lsolver, opt);
    if (opt.noisy && !rep.converged) cout << rep.message << endl;
    iter.set_iteration(rep.iterations);
    scalar_type res = rep.residuals.empty() ? 0. : rep.residuals.back();
    if (rep.converged) res = std::min(res, iter.get_resmax());
    else if (!(res > iter.get_resmax()))           // (NaN kept)
      res = std::numeric_limits<scalar_type>::infinity();
    iter.converged(res);
  }

  void standard_solve(model &md, gmm::iteration &iter,
                      rmodel_plsolver_type lsolver) {
    bool scaled = !md.is_linear() && GETFEM_PARA_LEVEL <= 1;
    if (scaled)
      scaled_standard_solve(md, iter, lsolver);
    else {
      default_newton_line_search ls;
      standard_solve(md, iter, lsolver, ls);
    }
  }

  void standard_solve(model &md, gmm::iteration &iter,
                      cmodel_plsolver_type lsolver) {
    newton_search_with_step_control ls;
    // default_newton_line_search ls;
    standard_solve(md, iter, lsolver, ls);
  }

  void standard_solve(model &md, gmm::iteration &iter) {
    if (md.is_complex()) {
      newton_search_with_step_control ls;
      standard_solve(md, iter, cdefault_linear_solver(md), ls);
    } else
      standard_solve(md, iter, rdefault_linear_solver(md));
  }



  /* ***************************************************************** */
  /*     Newton's method with a scaled residual norm (after GetFEM-rs). */
  /* ***************************************************************** */
  /* The norm |R|_D^2 = sum_i R_i^2/|D_ii| of the primary rows, D the     */
  /* diagonal of the tangent matrix at the start; the rows without       */
  /* diagonal (multipliers) get the Schur estimate sum_j K_ij^2/|K_jj|   */
  /* over the columns j with one; the rows without either have no        */
  /* weight: tested per variable, relative to their largest residual in  */
  /* the solve. The internal (condensed) rows count by their own block,  */
  /* sum_i |R_i (K_QQ^-1 R_Q)_i|. Progress is measured on the primary    */
  /* (condensed) residual.                                               */
  /* ***************************************************************** */

  namespace {

    typedef nonlin_model_pb<rmodel_plsolver_type> rnonlin_pb;
    typedef model_real_plain_vector rvector;
    typedef model_real_sparse_matrix rmatrix;

    // full Newton (watchdog): the increases of |R|_D in a row allowed, and
    // the steps allowed above the last checkpoint
    const size_type WATCHDOG = 1, WATCHDOG_SPAN = 10;
    // full Newton: from the checkpoint without decrease, a step of
    // FORCED_STEP taken anyway (off a kink of a nonsmooth residual: the
    // contact), at most MAX_FORCED times
    const scalar_type FORCED_STEP = 1e-3;
    const size_type MAX_FORCED = 3;
    // all the methods: abandoned when |R|_D is not halved in this many steps
    const size_type STALL_WINDOW = 20;
    // all the methods: abandoned after CRAWL_STEPS steps in a row below
    // CRAWL_STEP decreasing |R|_D by less than CRAWL_GAIN (a damping going
    // to 0 with the residual stuck)
    const scalar_type CRAWL_STEP = 1e-3, CRAWL_GAIN = 0.01;
    const size_type CRAWL_STEPS = 3;
    // full Newton: |R|_D at most FLOOR eps || |K| |x| ||_D is rounding
    const scalar_type FLOOR = 1e3;

    // an iterative linear solver: its relative tolerance rtol/100, at most
    // 10000 iterations
    gmm::iteration linear_iteration(const scaled_newton_options &opt,
                                    int noisy = 0) {
      return gmm::iteration(std::max(1e-14, std::min(1e-8, opt.rtol * 1e-2)),
                            noisy, 10000);
    }

    bool finite(const rvector &v) {
      for (const auto &x : v) if (!std::isfinite(x)) return false;
      return true;
    }

    std::string solves(size_type n)
    { return std::to_string(n) + " linear solve" + (n == 1 ? "" : "s"); }

    std::string sci(scalar_type x) {
      std::stringstream ss; ss << std::scientific << std::setprecision(3) << x;
      return ss.str();
    }

    struct scaled_newton {
      typedef scaled_newton_options options;
      enum end_type { CONVERGED, AT_FLOOR, ABANDONED };
      struct failing_test { std::string what; scalar_type value, bound; };

      rnonlin_pb &pb;
      const options &opt;
      scaled_newton_report &rep;
      std::vector<std::pair<std::string, gmm::sub_interval>> vars;
      size_type np;               // number of primary dofs
      rvector w;                  // weights 1/|D_ii| of the primary rows
      std::vector<scalar_type> zmax; // largest |R| of the rows without weight
      std::vector<std::vector<scalar_type>> parts; // |R| of each variable
      scalar_type tolerance = 0;
      size_type iters = 0;
      size_type evaluations = 0, linear_solves = 0; // (for the history)
      std::string why, hint;      // of an abandoned method, of a converged one

      void log(const std::string &msg) const
      { if (opt.noisy) cout << "  " << msg << endl; }

      const rvector &prhs() const { return pb.system_rhs(); }

      // the residual and the tangent matrix at the current state (false:
      // not finite, or the assembly failed)
      bool evaluate() {
        ++evaluations;
        try { pb.evaluate(); }
        catch (const std::exception &) { return false; }
        return finite(pb.state_vector()) && finite(pb.residual());
      }

      void set_state(const rvector &x) { gmm::copy(x, pb.state_vector()); }

      // K dx = rhs (K0 in place of the tangent matrix if given)
      bool solve_once(rvector &dx, const rmatrix *K0) {
        ++linear_solves;
        gmm::resize(dx, gmm::vect_size(pb.state_vector())); gmm::clear(dx);
        gmm::iteration it = linear_iteration(opt);
        try {
          if (K0) pb.linear_solve_with(*K0, dx, it);
          else pb.linear_solve(dx, it);
        } catch (const std::exception &) { return false; }
        return it.converged() && finite(dx);
      }

      // the same; a singular tangent matrix (not K0): the state perturbed
      // (as by the standard solver) and the solve repeated, 4 times at most
      bool step(rvector &dx, const rmatrix *K0 = nullptr) {
        for (int k = 0; ; ++k) {
          if (solve_once(dx, K0)) return true;
          if (K0 || k == 4) return false;
          log("singular tangent matrix: perturbation of the state vector");
          pb.perturbation();
          if (!evaluate()) return false;
        }
      }

      scalar_type dnorm(const rvector &r) const {
        scalar_type a(0);
        for (size_type i = 0; i < np; ++i) a += r[i] * r[i] * w[i];
        return sqrt(a);
      }

      // |R|_D of all the dofs: the internal ones by their own block
      scalar_type dnorm_all() const {
        const rvector &r = pb.residual();
        scalar_type a = gmm::sqr(dnorm(r));
        if (const rvector *q = pb.internal_correction())
          for (size_type i = np; i < gmm::vect_size(r); ++i)
            a += gmm::abs(r[i] * (*q)[i-np]);
        return sqrt(a);
      }

      void weights() {
        const rmatrix &K = pb.tangent_matrix();
        rvector dg(np);
        for (size_type i = 0; i < np; ++i) dg[i] = K(i, i);
        // without diagonal: zero, or below 1e-12 of the variable's median
        std::vector<bool> zero(np, false);
        for (const auto &v : vars) {
          size_type i0 = v.second.first(), i1 = std::min(v.second.last(), np);
          if (i0 >= i1) continue;
          std::vector<scalar_type> a;
          for (size_type i = i0; i < i1; ++i) a.push_back(gmm::abs(dg[i]));
          std::sort(a.begin(), a.end());
          scalar_type med = a[a.size()/2];
          for (size_type i = i0; i < i1; ++i)
            zero[i] = (dg[i] == 0. || gmm::abs(dg[i]) <= 1e-12 * med);
        }
        rvector d(np);
        for (size_type i = 0; i < np; ++i) d[i] = zero[i] ? 0. : dg[i];
        // the rows without diagonal: sum_j K_ij^2 / |K_jj| (no cancellation)
        for (size_type j = 0; j < np; ++j) {
          if (zero[j]) continue;
          auto col = gmm::mat_const_col(K, j);
          auto it = gmm::vect_const_begin(col), ite = gmm::vect_const_end(col);
          for (; it != ite; ++it)
            if (it.index() < np && zero[it.index()])
              d[it.index()] += (*it) * (*it) / gmm::abs(dg[j]);
        }
        w.resize(np);
        for (size_type i = 0; i < np; ++i)
          w[i] = (d[i] != 0.) ? 1. / gmm::abs(d[i]) : 0.;
      }

      // || |K| |x| ||_D, the size of the terms left by rounding in the residual
      scalar_type rounding_scale() const {
        const rmatrix &K = pb.tangent_matrix();
        const rvector &x = pb.state_vector();
        rvector f(np);
        for (size_type j = 0; j < np; ++j) {
          auto col = gmm::mat_const_col(K, j);
          auto it = gmm::vect_const_begin(col), ite = gmm::vect_const_end(col);
          for (; it != ite; ++it)
            if (it.index() < np) f[it.index()] += gmm::abs(*it) * gmm::abs(x[j]);
        }
        return dnorm(f);
      }

      // the convergence tests on the current residual: the failing ones
      std::vector<failing_test> test() {
        const rvector &r = pb.residual();
        scalar_type rn = gmm::vect_norm2(r), dn = dnorm_all();
        std::vector<failing_test> failing;
        std::vector<scalar_type> p;
        for (const auto &v : vars)
          p.push_back(gmm::vect_norm2(gmm::sub_vector(r, v.second)));
        if (std::isnan(rn) || rn > opt.atol) { // (NaN fails)
          if (std::isnan(dn) || dn > tolerance)
            failing.push_back({"|R|_D", dn, tolerance});
          for (size_type k = 0; k < vars.size(); ++k) {
            const gmm::sub_interval &I = vars[k].second;
            scalar_type z(0); bool any = false;
            for (size_type i = I.first(); i < std::min(I.last(), np); ++i)
              if (w[i] == 0.) { z += r[i]*r[i]; any = true; }
            if (!any) continue;
            z = sqrt(z); zmax[k] = std::max(zmax[k], z);
            if (std::isnan(z) || z > opt.rtol * zmax[k])
              failing.push_back({vars[k].first + " (rows without weight)",
                                 z, opt.rtol * zmax[k]});
          }
        }
        if (opt.noisy) {
          cout << "  |R| = " << sci(rn) << ", scaled |R| = " << sci(dn);
          if (opt.noisy > 1)
            for (size_type k = 0; k < vars.size(); ++k)
              cout << (k ? ", " : " (") << vars[k].first << " " << sci(p[k])
                   << (k+1 == vars.size() ? ")" : "");
          cout << endl;
        }
        rep.residuals.push_back(rn);
        rep.scaled_residuals.push_back(dn);
        parts.push_back(p);
        return failing;
      }

      // Whether a method crawls (CRAWL_STEPS): `taken` the fraction of the
      // last step taken, |R|_D from `before` to `after`; `crawl` counts the
      // steps in a row (0 at the start of a method)
      size_type crawl = 0;
      bool crawling(scalar_type taken, scalar_type before, scalar_type after) {
        crawl = (taken < CRAWL_STEP && after > (1. - CRAWL_GAIN) * before)
          ? crawl + 1 : 0;
        if (crawl < CRAWL_STEPS) return false;
        why = std::to_string(CRAWL_STEPS) + " steps below " + sci(CRAWL_STEP)
          + " without decrease of the scaled residual at step " + std::to_string(iters);
        return true;
      }

      // An accepted step in the history: dx, the fraction of it taken, the
      // evaluations and linear solves counted from e0 and s0
      void record(newton_step::method_type m, const rvector &dx,
                  scalar_type taken, size_type e0, size_type s0) {
        rep.history.push_back({m, rep.residuals.back(),
                               rep.scaled_residuals.back(), gmm::vect_norm2(dx),
                               taken, 1., evaluations - e0, linear_solves - s0});
      }

      // Full Newton steps with a watchdog: a step is taken whole, even when
      // |R|_D increases, but not WATCHDOG+1 times in a row nor for more than
      // WATCHDOG_SPAN steps above the last checkpoint (the last state that
      // decreased it), nor out of the domain (residual not finite); then
      // back to the checkpoint and a Newton step from it halved until |R|_D
      // decreases (an overshooting step, corrected by the next one, as at a
      // change of contact status, is kept; a diverging one is not), or a
      // small step anyway (FORCED_STEP, MAX_FORCED); abandoned when it
      // crawls or |R|_D is not halved in STALL_WINDOW steps. A step that does not halve |R|_D is accepted
      // when only |R|_D fails and it is at the rounding floor, not above the
      // start.
      end_type full_newton() {
        crawl = 0;
        rvector x(pb.state_vector()), dx, xt(gmm::vect_size(x)), xc(x);
        scalar_type prev = dnorm(prhs()), fc = prev;
        scalar_type start_bound
          = std::max(prev, FLOOR * std::numeric_limits<scalar_type>::epsilon() * rounding_scale());
        size_type ups = 0, span = 0;    // increases in a row, steps above
        size_type nforced = 0;          // forced steps
        scalar_type best = prev;        // |R|_D halved at step best_k
        size_type best_k = iters;
        bool back = false;
        size_type e0 = evaluations, s0 = linear_solves;
        for (;;) {
          if (iters >= opt.max_iter)
            { why = "the safety cap max_iter"; return ABANDONED; }
          if (back && span > 0) {               // from the checkpoint
            set_state(xc);
            evaluate();
          }
          if (!step(dx))
            { why = "the linear solve failed at step " + std::to_string(iters+1);
              return ABANDONED; }
          ++iters;
          gmm::copy(pb.state_vector(), x); // (perturbed if K was singular)
          scalar_type alpha(back ? 0.5 : 1.);
          bool ok = false, forced = false;
          while (alpha >= 1e-6) {
            gmm::add(x, gmm::scaled(dx, alpha), xt);
            set_state(xt);
            // (a residual finite but |R|_D overflowing: out of the domain too)
            bool finite = evaluate() && std::isfinite(dnorm(prhs()));
            if (finite && (!back || dnorm(prhs()) <= (1. - 1e-4 * alpha) * fc))
              { ok = true; break; }
            if (!back) {                        // out of the domain
              log("step " + std::to_string(iters) + ": out of the domain");
              back = true;
              if (span > 0) break;              // (a step from the checkpoint)
            } else if (finite && alpha < 2. * FORCED_STEP && nforced < MAX_FORCED)
              { ok = forced = true; break; }
            alpha /= 2.;
          }
          if (!ok && back && span > 0 && alpha == 1.)
            continue;                           // (counted in the next step)
          if (!ok) {
            set_state(x);
            why = "no decrease of the scaled residual from the checkpoint "
              "at step " + std::to_string(iters);
            return ABANDONED;
          }
          if (back)
            log("step " + std::to_string(iters) + ": back to the checkpoint, "
                "update scaled by " + sci(alpha)
                + (forced ? " without decrease" : ""));
          gmm::copy(xt, x);
          std::vector<failing_test> failing = test();
          record(newton_step::FULL_NEWTON, dx, alpha, e0, s0);
          e0 = evaluations; s0 = linear_solves;
          if (failing.empty()) return CONVERGED;
          scalar_type nd = dnorm(prhs());
          // no progress, only the relative test failing: rounding?
          if (nd > 0.5 * prev && failing.size() == 1 && failing[0].what == "|R|_D") {
            scalar_type floor = FLOOR * std::numeric_limits<scalar_type>::epsilon() * rounding_scale();
            // not above the start (a singular tangent: huge values, at the
            // floor of their own size)
            if (nd <= floor && nd <= start_bound) {
              hint = "converged at round-off level: scaled residual " + sci(nd)
                + " <= round-off bound " + sci(floor) + "; the relative "
                "tolerance (rtol x initial residual = " + sci(failing[0].bound)
                + ") is below round-off";
              return AT_FLOOR;
            }
          }
          if (back || nd <= (1. - 1e-4) * fc) {  // a new checkpoint
            gmm::copy(x, xc); fc = nd; ups = span = 0;
            if (forced) ++nforced;
          } else {
            ups = (nd > prev) ? ups + 1 : 0;
            ++span;
          }
          back = ups > WATCHDOG || span > WATCHDOG_SPAN;
          if (crawling(alpha, prev, nd)) return ABANDONED;
          if (nd < 0.5 * best || forced)   // (a forced step: a new start)
            { best = nd; best_k = iters; }
          if (iters - best_k >= STALL_WINDOW) {
            why = "the scaled residual not halved in "
              + std::to_string(STALL_WINDOW) + " steps";
            return ABANDONED;
          }
          prev = nd;
        }
      }

      // The norm of a correction for NLEQ-ERR, sqrt(sum_i d_i y_i^2) with
      // the d_i of |R|_D (w_i = 1/d_i): an energy, as |R|_D^2, in the same
      // units for all the variables. (Not 1/max(|x0_v|, |dx_v|) per
      // variable: a variable at 0 with a correction at round-off level, the
      // multiplier of a rigid motion, then weighed its noise above all.)
      scalar_type enorm(const rvector &y) const {
        scalar_type a(0);
        for (size_type i = 0; i < np; ++i)
          if (w[i] > 0.) a += y[i] * y[i] / w[i];
        return sqrt(a);
      }

      // Deuflhard's global Newton methods (Newton Methods for Nonlinear
      // Problems, 2004), the damping lambda predicted and corrected:
      // NLEQ-ERR, error oriented, monitors the simplified correction
      // J_k^-1 R(x_k + lambda dx_k) in the norm enorm; NLEQ-RES, residual based, monitors |R|_D (no smoothness of the
      // Jacobian needed: contact). lambda_0 = 0.01. Abandoned when lambda <
      // 1e-8, a linear solve fails, |R|_D is not halved in STALL_WINDOW
      // steps, it crawls, or at max_iter.
      end_type damped(bool err) {
        crawl = 0;
        rvector x(pb.state_vector()), dx, xt(gmm::vect_size(x));
        rvector bar, prev_bar, e(gmm::vect_size(x));
        scalar_type lambda(0.01), nf = dnorm(prhs()), best = nf;
        scalar_type prev_ndx(0), prev_lambda(0), mu(0);
        bool has_prev = false, has_mu = false;
        size_type k = 0, best_k = 0;
        for (;;) {
          if (iters >= opt.max_iter)
            { why = "the safety cap max_iter"; return ABANDONED; }
          if (k - best_k >= STALL_WINDOW) {
            why = "the scaled residual not halved in "
              + std::to_string(STALL_WINDOW) + " steps";
            return ABANDONED;
          }
          size_type e0 = evaluations, s0 = linear_solves;
          if (!step(dx)) {
            set_state(x);
            why = "the linear solve failed at step " + std::to_string(k);
            return ABANDONED;
          }
          ++iters;
          gmm::copy(pb.state_vector(), x); // (perturbed if K was singular)
          scalar_type ndx = err ? enorm(dx) : 0.;
          if (has_prev) { // the prediction from the last step
            gmm::add(prev_bar, gmm::scaled(dx, -1.), e);
            lambda = std::min(1., prev_ndx * enorm(prev_bar)
                                  / (enorm(e) * ndx) * prev_lambda);
          }
          if (has_mu) lambda = std::min(mu, 1.);
          rvector f0(prhs());
          rmatrix Kk;
          if (err) { gmm::resize(Kk, np, np); gmm::copy(pb.tangent_matrix(), Kk); }
          bool raised = false, accepted = false;
          scalar_type mup(0);
          for (;;) {
            if (lambda < 1e-8)
              { why = "damping below 1e-8 at step " + std::to_string(k); break; }
            gmm::add(x, gmm::scaled(dx, lambda), xt);
            set_state(xt);
            if (!evaluate()) { lambda /= 2.; continue; }
            scalar_type theta;
            if (err) { // the simplified correction, with the factors of J_k
              if (iters >= opt.max_iter)
                { why = "the safety cap max_iter"; break; }
              if (!step(bar, &Kk))
                { why = "the linear solve failed at step " + std::to_string(k);
                  break; }
              ++iters;
              gmm::add(bar, gmm::scaled(dx, lambda - 1.), e);
              theta = enorm(bar) / ndx;
              mup = 0.5 * ndx * lambda * lambda / enorm(e);
            } else {
              gmm::resize(e, np);
              gmm::add(prhs(), gmm::scaled(f0, lambda - 1.), e);
              theta = dnorm(prhs()) / nf;
              mup = 0.5 * nf * lambda * lambda / dnorm(e);
              gmm::resize(e, gmm::vect_size(x));
            }
            if (opt.noisy)
              cout << "    damping " << sci(lambda) << ", contraction "
                   << theta << endl;
            // monotonicity (restricted for NLEQ-RES)
            scalar_type limit = err ? 1. : 1. - lambda / 4.;
            if (!std::isfinite(theta) || theta >= limit)
              { lambda = std::min(mup, lambda / 2.); continue; }
            scalar_type ln = std::min(mup, 1.);
            if (ln >= 4. * lambda && !raised)
              { raised = true; lambda = ln; continue; }
            accepted = true;
            break;
          }
          if (!accepted) { set_state(x); return ABANDONED; }
          ++k;
          scalar_type nt = dnorm(prhs()), nb = nf;
          if (err) {
            gmm::resize(prev_bar, gmm::vect_size(bar)); gmm::copy(bar, prev_bar);
            prev_ndx = ndx; prev_lambda = lambda; has_prev = true;
          } else { mu = mup * nf / nt; has_mu = true; }
          gmm::copy(xt, x); nf = nt;
          bool converged = test().empty();
          record(err ? newton_step::NLEQ_ERR : newton_step::NLEQ_RES, dx, lambda,
                 e0, s0);
          if (converged) return CONVERGED;
          if (crawling(lambda, nb, nf)) return ABANDONED;
          if (nf < 0.5 * best) { best = nf; best_k = k; }
        }
      }

      // The variables whose equations carried a significant residual (at
      // least 1e-6 of the largest |R|) but were reduced less than sqrt(rtol):
      // left far behind the others (not a variable converged a little less
      // far, as the stiff body of a contact)
      void weak_variables() {
        if (opt.rtol == 0. || parts.empty() || !hint.empty()) return;
        scalar_type gmax(0);
        for (scalar_type r : rep.residuals) gmax = std::max(gmax, r);
        std::string weak;
        for (size_type k = 0; k < vars.size(); ++k) {
          scalar_type vmax(0);
          for (const auto &p : parts) vmax = std::max(vmax, p[k]);
          scalar_type fin = parts.back()[k];
          if (vmax >= 1e-6 * gmax && fin > sqrt(opt.rtol) * vmax)
            weak += (weak.empty() ? "" : ", ") + vars[k].first + " ("
              + sci(fin / vmax) + ")";
        }
        if (!weak.empty())
          hint = "the global test passed, but the equations of " + weak
            + " were reduced less than sqrt(rtol) relative to their largest "
            "residual in this solve";
      }

      void solve() {
        rvector x0(pb.state_vector());
        if (!evaluate()) {
          rep.message = "non-finite residual at the initial values";
          return;
        }
        weights();
        zmax.assign(vars.size(), 0.);
        rep.scale = dnorm_all();
        tolerance = opt.rtol * rep.scale;
        if (test().empty()) { rep.converged = true; return; }
        std::string tried;
        bool first = true;
        for (auto m : opt.methods) {
          const char *name = (m == options::NEWTON) ? "full Newton"
            : (m == options::NLEQ_ERR) ? "damped Newton NLEQ-ERR"
            : "damped Newton NLEQ-RES";
          if (!first) { set_state(x0); evaluate(); } // each one from x0
          first = false;
          end_type end = (m == options::NEWTON) ? full_newton()
            : damped(m == options::NLEQ_ERR);
          if (end != ABANDONED) {
            log(std::string("converged by ") + name
                + (end == AT_FLOOR ? " at round-off level" : "") + " in "
                + solves(iters));
            rep.converged = true;
            rep.method = name;
            weak_variables();
            rep.hint = hint;
            return;
          }
          log(std::string(name) + " abandoned: " + why);
          tried += (tried.empty() ? "" : ", then ") + std::string(name)
            + " (" + why + ")";
          if (iters >= opt.max_iter) break;
        }
        rep.message = "no convergence in " + solves(iters) + ": " + tried;
      }

      scaled_newton(rnonlin_pb &pb_, const model &md, const options &o,
                    scaled_newton_report &r)
        : pb(pb_), opt(o), rep(r), np(md.nb_primary_dof()) {
        model::varnamelist vl;
        md.variable_list(vl);
        bool condensed = md.has_internal_variables();
        for (const auto &v : vl)
          if (!md.is_true_data(v) && !md.is_disabled_variable(v)
              && !md.is_affine_dependent_variable(v)
              && (condensed || !md.is_internal_variable(v)))
            vars.push_back({v, md.interval_of_variable(v)});
      }
    };

  } // end of anonymous namespace

  scaled_newton_report
  scaled_newton_solve(model &md, rmodel_plsolver_type lsolver,
                      const scaled_newton_options &opt) {
    GMM_ASSERT1(!md.is_complex(), "scaled_newton_solve: real models only");
#if GETFEM_PARA_LEVEL > 1
    GMM_ASSERT1(false, "scaled_newton_solve: not yet with MPI");
#endif
    scaled_newton_report rep;
    auto solve = [&]() { rep = scaled_newton_solve(md, lsolver, opt); };
    if (time_step_start<model_real_plain_vector>(md, solve)) return rep;

    if (md.is_linear()) {
      gmm::iteration iter = linear_iteration(opt, opt.noisy);
      linear_model_solve(md, iter, lsolver);
      rep.converged = iter.converged();
      rep.iterations = 1;
      rep.method = "linear solve";
      if (!rep.converged)
        rep.message = "the linear system has not been solved accurately";
      return rep;
    }
    std::unique_ptr<rnonlin_pb> mdpb;
    newton_search_with_step_control ls; // (not used)
    if (md.has_internal_variables())
      mdpb = std::make_unique<nonlin_condensed_model_pb<rmodel_plsolver_type>>
        (md, ls, lsolver);
    else
      mdpb = std::make_unique<rnonlin_pb>(md, ls, lsolver);
    scaled_newton sn(*mdpb, md, opt, rep);
    sn.solve();
    rep.iterations = sn.iters;
    md.to_variables(mdpb->state_vector());
    return rep;
  }


}  /* end of namespace getfem.                                             */

