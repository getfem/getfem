/*===========================================================================

 Copyright (C) 2011-2026 Yves Renard, Konstantinos Poulios.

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

#include "getfem/bgeot_rtree.h"
#include "getfem/getfem_contact_and_friction_integral.h"
#include "getfem/getfem_contact_and_friction_common.h"
#include "getfem/getfem_projected_fem.h"
#include "gmm/gmm_condition_number.h"

namespace getfem {



  template <typename T> inline static T Heav(T a)
  { return (a < T(0)) ? T(0) : T(1); }


  //=========================================================================
  //
  //  Basic non linear term used for contact bricks.
  //
  //=========================================================================

  void contact_nonlinear_term::adjust_tensor_size(void) {
    sizes_.resize(1); sizes_[0] = 1;
    switch (option) {
      // one-dimensional tensors [N]
    case RHS_U_V1:       case RHS_U_V2:       case RHS_U_V4:
    case RHS_U_V5:       case RHS_U_FRICT_V6: case RHS_U_FRICT_V7:
    case RHS_U_FRICT_V8: case RHS_U_FRICT_V1:
    case RHS_U_FRICT_V4: case RHS_U_FRICT_V5:
    case RHS_L_FRICT_V1: case RHS_L_FRICT_V2: case RHS_L_FRICT_V4:
    case K_UL_V1:        case K_UL_V2:        case K_UL_V3:
    case UZAWA_PROJ_FRICT: case UZAWA_PROJ_FRICT_SAXCE:
      sizes_[0] = N; break;
      // two-dimensional tensors [N x N]
    case K_UU_V1: case K_UU_V2:
    case K_UL_FRICT_V1: case K_UL_FRICT_V2: case K_UL_FRICT_V3:
    case K_UL_FRICT_V4: case K_UL_FRICT_V5:
    case K_UL_FRICT_V7: case K_UL_FRICT_V8:
    case K_LL_FRICT_V1: case K_LL_FRICT_V2: case K_LL_FRICT_V4:
    case K_UU_FRICT_V1: case K_UU_FRICT_V2:
    case K_UU_FRICT_V3: case K_UU_FRICT_V4: case K_UU_FRICT_V5:
      sizes_.resize(2); sizes_[0] = sizes_[1] = N;  break;
    }

    // adjust temporary variables sizes
    lnt.resize(N); lt.resize(N); zt.resize(N); no.resize(N);
    aux1.resize(1); auxN.resize(N); V.resize(N);
    gmm::resize(GP, N, N);
  }

  void contact_nonlinear_term::friction_law
  (scalar_type p, scalar_type &tau) {
    tau = (p > scalar_type(0)) ? tau_adh + f_coeff * p : scalar_type(0);
    if (tau > tresca_lim) tau = tresca_lim;
  }

  void contact_nonlinear_term::friction_law
  (scalar_type p, scalar_type &tau, scalar_type &tau_grad) {
    if (p <= scalar_type(0)) {
      tau = scalar_type(0);
      tau_grad = scalar_type(0);
    }
    else {
      tau = tau_adh + f_coeff * p;
      if (tau > tresca_lim) {
        tau = tresca_lim;
        tau_grad = scalar_type(0);
      }
      else
        tau_grad = f_coeff;
    }
  }

  void contact_nonlinear_term::compute
  (fem_interpolation_context &/* ctx */, bgeot::base_tensor &t) {

    t.adjust_sizes(sizes_);
    scalar_type e, augm_ln, rho, rho_grad;
    dim_type i, j;
    bool coulomb;

    switch (option) {

    // scalar tensors [1]

    case RHS_L_V1:
      t[0] = (ln+gmm::neg(ln-r*(un - g)))/r; break;
    case RHS_L_V2:
      t[0] = (un-g) + gmm::pos(ln)/r; break;

    case K_LL_V1:
      t[0] = (Heav(r*(un-g)-ln) - scalar_type(1))/r; break;
    case K_LL_V2:
      t[0] = -Heav(ln)/r; break;

    case UZAWA_PROJ:
      t[0] = -gmm::neg(ln - r*(un - g)); break;

    case CONTACT_FLAG:
      // here ln is expected to be a threshold value expressing a penetration
      // (positive value) or separation (negative value) distance
      t[0] = Heav(un-g - ln);  break;
    case CONTACT_PRESSURE:
      t[0] = -ln;  break;

    // one-dimensional tensors [N]

    case RHS_U_V1:
      for (i=0; i<N; ++i) t[i] = ln * no[i];
      break;
    case RHS_U_V2:
      e = -gmm::neg(ln-r*(un - g));
      for (i=0; i<N; ++i) t[i] = e * no[i];
      break;
    case RHS_U_V4:
      e = -gmm::neg(ln);
      for (i=0; i<N; ++i) t[i] = e * no[i];
      break;
    case RHS_U_V5:
      e = - gmm::pos(un-g) * r;
      for (i=0; i<N; ++i) t[i] = e * no[i];
      break;
    case RHS_U_FRICT_V6:
      e = gmm::neg(ln-r*(un - g));
      friction_law(e, rho);
      auxN = lt - zt;  ball_projection(auxN, rho);
      for (i=0; i<N; ++i) t[i] = auxN[i] - e*no[i];
      break;
    case RHS_U_FRICT_V7:
      e = gmm::neg(-r*(un - g));
      friction_law(e, rho);
      auxN = - zt;  ball_projection(auxN, rho);
      for (i=0; i<N; ++i) t[i] = auxN[i] - e*no[i];
      break;
    case RHS_U_FRICT_V8: // ignores friction_law, assumes pure Coulomb friction
      auxN = lnt - (r*(un-g) - f_coeff * gmm::vect_norm2(zt)) * no - zt;
      De_Saxce_projection(auxN, no, f_coeff);
      for (i=0; i<N; ++i) t[i] = auxN[i];
      break;
    case RHS_U_FRICT_V1:
      for (i=0; i<N; ++i) t[i] = lnt[i];
      break;
    case RHS_U_FRICT_V4:
      e = gmm::neg(ln);
      // if (e > 0. && ctx.xreal()[1] > 1.)
      //        cout << "x = " << ctx.xreal() << " e = " << e << endl;
      friction_law(e, rho);
      auxN = lt;  ball_projection(auxN, rho);
      // if (gmm::vect_norm2(auxN) > 0. && ctx.xreal()[1] > 1.)
      //        cout << "x = " << ctx.xreal() << " auxN = " << auxN << endl;
      for (i=0; i<N; ++i) t[i] = auxN[i] - e*no[i];
      break;
    case RHS_U_FRICT_V5: // ignores friction_law, assumes pure Coulomb friction
      auxN = lnt; De_Saxce_projection(auxN, no, f_coeff);
      for (i=0; i<N; ++i) t[i] = auxN[i];
      break;
    case RHS_L_FRICT_V1:
      e = gmm::neg(ln-r*(un-g));
      friction_law(e, rho);
      auxN = zt - lt;  ball_projection(auxN, rho); auxN += lt;
      for (i=0; i<N; ++i) t[i] = ((e+ln)*no[i] + auxN[i])/ r;
      break;
    case RHS_L_FRICT_V2:
      e = r*(un-g) + gmm::pos(ln);
      friction_law(gmm::neg(ln), rho);
      auxN = lt;  ball_projection(auxN, rho);
      for (i=0; i<N; ++i) t[i] = (no[i]*e + zt[i] + lt[i] - auxN[i])/r;
      break;
    case RHS_L_FRICT_V4: // ignores friction_law, assumes pure Coulomb friction
      auxN = lnt;
      De_Saxce_projection(auxN, no, f_coeff);
      auxN -= lnt + (r*(un-g) - f_coeff * gmm::vect_norm2(zt)) * no + zt;
      for (i=0; i<N; ++i) t[i] = -auxN[i]/r;
      break;
    case K_UL_V1:
      for (i=0; i<N; ++i) t[i] = -no[i];
      break;
    case K_UL_V2 :
      e = -Heav(-ln); //Heav(ln)-scalar_type(1);
      for (i=0; i<N; ++i) t[i] = e*no[i];
      break;
    case K_UL_V3:
      e = -Heav(r*(un-g)-ln);
      for (i=0; i<N; ++i) t[i] = e*no[i];
      break;
    case UZAWA_PROJ_FRICT:
      e = gmm::neg(ln - r*(un - g));
      friction_law(e, rho);
      auxN = lt - zt;  ball_projection(auxN, rho);
      for (i=0; i<N; ++i) t[i] = auxN[i] - e*no[i];
      break;
    case UZAWA_PROJ_FRICT_SAXCE: // ignores friction_law, assumes pure Coulomb friction
      auxN = lnt - (r*(un-g) - f_coeff * gmm::vect_norm2(zt)) * no - zt;
      De_Saxce_projection(auxN, no, f_coeff);
      for (i=0; i<N; ++i) t[i] = auxN[i];
      break;

    // two-dimensional tensors [N x N]

    case K_UU_V1:
      e = r * Heav(un - g);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j) t[i*N+j] = e * no[i] * no[j];
      break;
    case K_UU_V2:
      e = r * Heav(r*(un - g)-ln);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j) t[i*N+j] = e * no[i] * no[j];
      break;

    case K_UL_FRICT_V1:
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = ((i == j) ? -scalar_type(1) : scalar_type(0));
      break;
    case K_UL_FRICT_V2:
      friction_law(gmm::neg(ln), rho, rho_grad);
      ball_projection_grad(lt, rho, GP);
      e = gmm::vect_sp(GP, no, no) - Heav(-ln);
      coulomb = (rho_grad > 0) && bool(Heav(-ln));
      if (coulomb) ball_projection_grad_r(lt, rho, V);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = no[i]*no[j]*e - GP(i,j) +
                   (coulomb ? rho_grad*no[i]*V[j] : scalar_type(0));
      break;
    case K_UL_FRICT_V3:
      augm_ln = ln - r*(un-g);
      friction_law(gmm::neg(augm_ln), rho, rho_grad);
      auxN = lt - zt;
      ball_projection_grad(auxN, rho, GP);
      e = gmm::vect_sp(GP, no, no) - Heav(-augm_ln);
      coulomb = (rho_grad > 0) && bool(Heav(-augm_ln));
      if (coulomb) ball_projection_grad_r(auxN, rho, V);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = no[i]*no[j]*e - GP(i,j) +
                   (coulomb ? rho_grad*no[i]*V[j] : scalar_type(0));
      break;
    case K_UL_FRICT_V4:
      augm_ln = ln - r*(un-g);
      friction_law(gmm::neg(augm_ln), rho, rho_grad);
      auxN = lt - zt;
      ball_projection_grad(auxN, rho, GP); gmm::scale(GP, alpha);
      e = gmm::vect_sp(GP, no, no) - Heav(-augm_ln);
      coulomb = (rho_grad > 0) && bool(Heav(-augm_ln));
      if (coulomb) ball_projection_grad_r(auxN, rho, V);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = no[i]*no[j]*e - GP(i,j) +
                   (coulomb ? rho_grad*V[i]*no[j] : scalar_type(0));
      break;
    case K_UL_FRICT_V5:
      e = alpha - scalar_type(1);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = no[i]*no[j]*e - ((i == j) ? alpha : scalar_type(0));
      break;
    case K_UL_FRICT_V7: // ignores friction_law, assumes pure Coulomb friction
      De_Saxce_projection_grad(lnt, no, f_coeff, GP);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j) t[i*N+j] = -GP(j,i);
      break;
    case K_UL_FRICT_V8: // ignores friction_law, assumes pure Coulomb friction
      {
        scalar_type nzt = gmm::vect_norm2(zt);
        gmm::copy(gmm::identity_matrix(), GP); gmm::scale(GP, alpha);
        gmm::rank_one_update(GP, gmm::scaled(no, scalar_type(1)-alpha), no);
        if (nzt != scalar_type(0))
          gmm::rank_one_update(GP, gmm::scaled(no, -f_coeff*alpha/nzt), zt);
        for (i=0; i<N; ++i) for (j=0; j<N; ++j) t[i*N+j] = - GP(i,j);
      }
      break;
    case K_LL_FRICT_V1:
      augm_ln = ln - r*(un-g);
      friction_law(gmm::neg(augm_ln), rho, rho_grad);
      auxN = lt - zt;
      ball_projection_grad(auxN, rho, GP);
      e = Heav(-augm_ln) - gmm::vect_sp(GP, no, no);
      coulomb = (rho_grad > 0) && bool(Heav(-augm_ln));
      if (coulomb) ball_projection_grad_r(auxN, rho, V);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = (no[i]*no[j]*e + GP(i,j)
                    - ((i == j) ? scalar_type(1) : scalar_type(0))
                    - (coulomb ? rho_grad*no[i]*V[j] : scalar_type(0))) / r;
      break;
    case K_LL_FRICT_V2:
      friction_law(gmm::neg(ln), rho, rho_grad);
      ball_projection_grad(lt, rho, GP);
      e = Heav(-ln) - gmm::vect_sp(GP, no, no);
      coulomb = (rho_grad > 0) && bool(Heav(-ln));
      if (coulomb) ball_projection_grad_r(lt, rho, V);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = (no[i]*no[j]*e + GP(i,j)
                    - ((i == j) ? scalar_type(1) : scalar_type(0))
                    - (coulomb ? rho_grad*no[i]*V[j] : scalar_type(0))) / r;
      break;
    case K_LL_FRICT_V4: // ignores friction_law, assumes pure Coulomb friction
      De_Saxce_projection_grad(lnt, no, f_coeff, GP);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = (GP(i,j) - ((i == j) ? scalar_type(1) : scalar_type(0)))/r;
      break;
    case K_UU_FRICT_V1:
      e = r * Heav(r*(un-g)-ln);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j) t[i*N+j] = no[i]*no[j]*e;
      break;
    case K_UU_FRICT_V2:
      friction_law(-ln, rho, rho_grad);
      auxN = lt - zt;
      ball_projection_grad(auxN, rho, GP); gmm::scale(GP, alpha);
      e = Heav(r*(un-g)-ln) - gmm::vect_sp(GP, no, no);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = r*(no[i]*no[j]*e + GP(i,j));
      break;
    case K_UU_FRICT_V3:
    case K_UU_FRICT_V4:
      augm_ln = (option == K_UU_FRICT_V3) ? ln - r*(un-g) : - r*(un-g);
      auxN = (option == K_UU_FRICT_V3) ? lt - zt : -zt;
      friction_law(gmm::neg(augm_ln), rho, rho_grad);
      ball_projection_grad(auxN, rho, GP); gmm::scale(GP, alpha);
      e = Heav(-augm_ln) - gmm::vect_sp(GP, no, no);
      coulomb = (rho_grad > 0) && bool(Heav(-augm_ln));
      if (coulomb) ball_projection_grad_r(auxN, rho, V);
      for (i=0; i<N; ++i) for (j=0; j<N; ++j)
        t[i*N+j] = r*(no[i]*no[j]*e + GP(i,j)
                      - (coulomb ? rho_grad*no[i]*V[j] : scalar_type(0)));
      break;
    case K_UU_FRICT_V5: // ignores friction_law, assumes pure Coulomb friction
      {
        scalar_type nzt = gmm::vect_norm2(zt);
        auxN = lnt - (r*(un-g) - f_coeff * nzt) * no - zt;
        base_matrix A(N, N), B(N, N);
        De_Saxce_projection_grad(auxN, no, f_coeff, A);
        gmm::copy(gmm::identity_matrix(), B); gmm::scale(B, alpha);
        gmm::rank_one_update(B, gmm::scaled(no, scalar_type(1)-alpha), no);
        if (nzt != scalar_type(0))
          gmm::rank_one_update(B, gmm::scaled(no, -f_coeff*alpha/nzt), zt);
        gmm::mult(A, B, GP);
        for (i=0; i<N; ++i) for (j=0; j<N; ++j) t[i*N+j] = r*GP(j,i);
      }
      break;
    default : GMM_ASSERT1(false, "Invalid option");
    }
  }


  //=========================================================================
  //
  //  GWFL expression of the contact terms.
  //
  //=========================================================================

  // Contact_term_<option>(no, lnt, zt, un, g, ln, f, tau_adh, tresca, alpha, r)
  // Each term is an explicit expression, there is no need for its derivatives.
  struct contact_term_operator : public ga_nonlinear_operator {
    size_type option;

    bool result_size(const arg_list &args, bgeot::multi_index &sizes) const {
      if (args.size() != 11) return false;
      size_type N = args[0]->size();
      contact_nonlinear_term nterm(dim_type(N), option, scalar_type(1));
      sizes = nterm.sizes(0);
      if (sizes.size() == 1 && sizes[0] == 1) sizes.resize(0);
      return true;
    }

    void value(const arg_list &args, base_tensor &result) const {
      size_type N = args[0]->size();
      base_small_vector no(N), lnt(N), zt(N);
      gmm::copy(args[0]->as_vector(), no);
      gmm::copy(args[1]->as_vector(), lnt);
      gmm::copy(args[2]->as_vector(), zt);
      contact_nonlinear_term nterm(dim_type(N), option, (*(args[10]))[0],
                                   false, (*(args[9]))[0]);
      nterm.set_state(no, lnt, zt, (*(args[3]))[0], (*(args[4]))[0],
                      (*(args[5]))[0], (*(args[6]))[0], (*(args[7]))[0],
                      (*(args[8]))[0]);
      base_tensor t;
      fem_interpolation_context ctx;
      nterm.compute(ctx, t);
      gmm::copy(t.as_vector(), result.as_vector());
    }

    void derivative(const arg_list &, size_type, base_tensor &) const
    { GMM_ASSERT1(false, "Contact terms have no derivative"); }

    void second_derivative(const arg_list &, size_type, size_type,
                           base_tensor &) const
    { GMM_ASSERT1(false, "Contact terms have no derivative"); }

    contact_term_operator(size_type option_) : option(option_) {}
  };

  static std::string contact_term_name(size_type option)
  { return "Contact_term_" + std::to_string(option); }

  static bool init_contact_term_operators() {
    ga_predef_operator_tab &PREDEF_OPERATORS
      = dal::singleton<ga_predef_operator_tab>::instance();
    for (size_type option = 0; option <= K_UU_FRICT_V5; ++option)
      PREDEF_OPERATORS.add_method
        (contact_term_name(option),
         std::make_shared<contact_term_operator>(option));
    return true;
  }
  static const bool contact_term_operators_initialized
    = init_contact_term_operators();

  std::string ga_contact_rigid_obstacle::term(size_type option) const {
    return contact_term_name(option) + "(cno,clnt,czt,cun,obs,cln,cf,ctau,"
      "ctresca,calpha,cr)";
  }

  void asm_contact_base_integral(base_vector &V, const mesh_im &mim,
                                 const mesh_fem &mf, const mesh_region &rg) {
    ga_workspace workspace;
    gmm::sub_interval I(0, mf.nb_dof());
    base_vector u(mf.nb_dof());
    workspace.add_fem_variable("u", mf, I, u);
    workspace.add_expression("Test_u", mim, rg);
    workspace.set_assembled_vector(V);
    workspace.assembly(1);
  }

  ga_contact_rigid_obstacle::ga_contact_rigid_obstacle
  (const mesh_im &mim_, const mesh_region &rg_, const mesh_fem &mf_u,
   const base_vector &U_, const mesh_fem &mf_obs, const base_vector &obs_,
   const mesh_fem *pmf_lambda, const base_vector *lambda_, bool contact_only,
   const mesh_fem *pmf_coeff, const base_vector *f_coeffs, scalar_type r_,
   scalar_type alpha_, const base_vector *WT_, scalar_type gamma_,
   const base_vector *VT_, const mesh_fem *pmf_ca)
    : U(U_), obs(obs_), r(1, r_), alpha(1, alpha_), gamma(1, gamma_),
      Iu(0, mf_u.nb_dof()), Ilambda(Iu.last(), pmf_lambda ? pmf_lambda->nb_dof() : 0),
      Ica(Ilambda.last(), pmf_ca ? pmf_ca->nb_dof() : 0),
      mim(mim_), rg(rg_) {

    GMM_ASSERT1(mf_u.get_qdim() == mf_u.linked_mesh().dim(),
                "wrong qdim for the mesh_fem");
    workspace.add_fem_variable("u", mf_u, Iu, U);
    workspace.add_fem_constant("obs", mf_obs, obs);
    workspace.add_fixed_size_constant("cr", r);
    workspace.add_fixed_size_constant("calpha", alpha);
    workspace.add_macro("cno", "(-Grad_obs/Norm(Grad_obs))");
    workspace.add_macro("cun", "(u.cno)");

    if (pmf_lambda) {
      lambda = *lambda_;
      workspace.add_fem_variable("lambda", *pmf_lambda, Ilambda, lambda);
      workspace.add_macro("cln", contact_only ? "lambda" : "(lambda.cno)");
    } else
      workspace.add_macro("cln", "0");
    workspace.add_macro("clnt", (pmf_lambda && !contact_only)
                        ? "lambda" : "(0*cno)");

    if (pmf_ca) {
      ca.resize(pmf_ca->nb_dof());
      workspace.add_fem_variable("ca", *pmf_ca, Ica, ca);
    }

    tau_adh.assign(1, scalar_type(0));
    tresca_lim.assign(1, gmm::default_max(scalar_type()));
    f_coeff.assign(1, scalar_type(0));
    if (!contact_only && pmf_coeff) {
      size_type nbd = pmf_coeff->nb_dof();
      size_type ncoeffs = gmm::vect_size(*f_coeffs)/nbd;
      GMM_ASSERT1(ncoeffs >= 1 && ncoeffs <= 3,
                  "Wrong vector dimension for friction coefficients");
      base_vector *cf[3] = {&f_coeff, &tau_adh, &tresca_lim};
      for (size_type i = 0; i < 3; ++i) {
        cf[i]->resize(nbd);
        if (i < ncoeffs)
          gmm::copy(gmm::sub_vector(*f_coeffs, gmm::sub_slice(i, nbd, ncoeffs)),
                    *(cf[i]));
        else
          std::fill(cf[i]->begin(), cf[i]->end(),
                    (i == 1) ? scalar_type(0) : gmm::default_max(scalar_type()));
      }
      workspace.add_fem_constant("cf", *pmf_coeff, f_coeff);
      workspace.add_fem_constant("ctau", *pmf_coeff, tau_adh);
      workspace.add_fem_constant("ctresca", *pmf_coeff, tresca_lim);
    } else {
      if (!contact_only) {
        f_coeff[0] = (*f_coeffs)[0];
        if (gmm::vect_size(*f_coeffs) > 1) tau_adh[0] = (*f_coeffs)[1];
        if (gmm::vect_size(*f_coeffs) > 2) tresca_lim[0] = (*f_coeffs)[2];
      }
      workspace.add_fixed_size_constant("cf", f_coeff);
      workspace.add_fixed_size_constant("ctau", tau_adh);
      workspace.add_fixed_size_constant("ctresca", tresca_lim);
    }

    workspace.add_macro("cPt", "(Id(meshdim)-cno@cno)");
    std::string zt = "(0*cno)";
    if (!contact_only) {
      if (WT_ && gmm::vect_size(*WT_) == gmm::vect_size(U)) {
        WT = *WT_;
        workspace.add_fem_constant("cwt", mf_u, WT);
        if (VT_ && gmm::vect_size(*VT_) == gmm::vect_size(U)) {
          VT = *VT_;
          workspace.add_fem_constant("cvt", mf_u, VT);
          workspace.add_fixed_size_constant("cgamma", gamma);
          zt = "(cr*(calpha*(cPt*(u-cwt))+(1-cgamma)*(cPt*cvt)))";
        } else
          zt = "(cr*calpha*(cPt*(u-cwt)))";
      } else
        zt = "(cr*calpha*(cPt*u))";
    }
    workspace.add_macro("czt", zt);
  }

  void asm_integral_contact_Uzawa_proj_
  (base_vector &R, const mesh_im &mim, const mesh_fem &mf_u,
   const base_vector &U, const mesh_fem &mf_obs, const base_vector &obs,
   const mesh_fem &mf_lambda, const base_vector &lambda,
   const mesh_fem *pmf_coeff, const base_vector *f_coeff,
   const base_vector *WT, scalar_type r, scalar_type alpha,
   const mesh_region &rg, int option) {
    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_lambda,
                                 &lambda, f_coeff == 0, pmf_coeff, f_coeff, r,
                                 alpha, WT);
    if (f_coeff)
      ct.add(ct.term((option == 1) ? UZAWA_PROJ_FRICT
                                   : UZAWA_PROJ_FRICT_SAXCE) + ".Test_lambda");
    else
      ct.add(ct.term(UZAWA_PROJ) + "*Test_lambda");
    base_vector V(ct.interval_lambda().last());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::copy(gmm::sub_vector(V, ct.interval_lambda()), R);
  }

  void asm_level_set_normal_source_term_
  (base_vector &R, const mesh_im &mim, const mesh_fem &mf_u,
   const mesh_fem &mf_obs, const base_vector &obs,
   const mesh_fem &mf_lambda, const base_vector &lambda,
   const mesh_region &rg) {
    bool contact_only = (mf_lambda.get_qdim() == 1);
    base_vector U(mf_u.nb_dof()), dummy_f_coeff(1);
    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_lambda,
                                 &lambda, contact_only, 0,
                                 contact_only ? 0 : &dummy_f_coeff);
    ct.add(ct.term(RHS_U_V1) + ".Test_u");
    base_vector V(ct.interval_lambda().last());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::copy(gmm::sub_vector(V, ct.interval_u()), R);
  }

  scalar_type asm_level_set_contact_area_
  (const mesh_im &mim, const mesh_fem &mf_u, const base_vector &U,
   const mesh_fem &mf_obs, const base_vector &obs, const mesh_region &rg_,
   scalar_type threshold_factor, const mesh_fem *mf_lambda,
   const base_vector *lambda, scalar_type threshold_pressure_factor) {

    mesh_region rg(rg_);
    if (!rg.get_parent_mesh()) rg.from_mesh(mim.linked_mesh());
    mesh_fem mf_ca(mf_u.linked_mesh());
    mf_ca.set_classical_finite_element(rg.index(), 1);

    base_vector mesh_size(mf_ca.nb_dof()), mesh_size2(mf_ca.nb_dof());
    asm_contact_base_integral(mesh_size2, mim, mf_ca, rg);
    for (dal::bv_visitor_c dof(mf_ca.basic_dof_on_region(rg));
         !dof.finished(); ++dof)
      mesh_size[dof] = sqrt(mesh_size2[dof]);

    base_vector threshold(mf_ca.nb_dof());
    if (mf_lambda && lambda) {
      base_vector pressure(mf_ca.nb_dof()), dummy_f_coeff(1);
      bool contact_only = (mf_lambda->get_qdim() == 1);
      {
        ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, mf_lambda,
                                     lambda, contact_only, 0,
                                     contact_only ? 0 : &dummy_f_coeff,
                                     scalar_type(0), scalar_type(1), 0,
                                     scalar_type(1), 0, &mf_ca);
        ct.add(ct.term(CONTACT_PRESSURE) + "*Test_ca");
        base_vector V(ct.interval_ca().last());
        ct.workspace.set_assembled_vector(V);
        ct.workspace.assembly(1);
        gmm::copy(gmm::sub_vector(V, ct.interval_ca()), pressure);
      }
      for (dal::bv_visitor_c dof(mf_ca.basic_dof_on_region(rg));
           !dof.finished(); ++dof)
        pressure[dof] /= mesh_size2[dof];

      // in areas where pressure is clearly non-zero set a low threshold
      // in order to avoid false negative contact detection
      scalar_type threshold_pressure(threshold_pressure_factor *
                                     gmm::vect_norminf(pressure));
      gmm::copy(gmm::scaled(mesh_size, scalar_type(-1)), threshold);
      for (getfem::mr_visitor v(rg); !v.finished(); ++v) {
        size_type nbdof = mf_ca.nb_basic_dof_of_face_of_element(v.cv(), v.f());
        mesh_fem::ind_dof_face_ct::const_iterator
          itdof = mf_ca.ind_basic_dof_of_face_of_element(v.cv(), v.f()).begin();
        bool all_positive = true;
        for (size_type k=0; k < nbdof; ++k, ++itdof)
          if (pressure[*itdof] < threshold_pressure)
            { all_positive = false; break; }
        if (!all_positive) {
          itdof = mf_ca.ind_basic_dof_of_face_of_element(v.cv(), v.f()).begin();
          for (size_type k=0; k < nbdof; ++k, ++itdof)
            threshold[*itdof] = threshold_factor * mesh_size[*itdof];
        }
      }
    }
    else
      gmm::copy(gmm::scaled(mesh_size, threshold_factor), threshold);

    // compute the total contact area
    // remark: the CONTACT_FLAG option misuses lambda as a threshold field
    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_ca,
                                 &threshold, true);
    ct.add(ct.term(CONTACT_FLAG));
    ct.workspace.assembly(0);
    return ct.workspace.assembled_potential();
  }


  //=========================================================================
  //
  //  Contact between non-matching meshes in a GWFL workspace.
  //
  //  The displacement of the second (mortar) body is given through a
  //  mesh_fem `mf_u2_proj` built on the first mesh with a projected_fem.
  //  The normal (pointing outwards from the first body) and the gap given
  //  by the projection are computed at the integration points and stored
  //  as im_data constants `cno` and `obs`. The same GWFL contact operators
  //  as for the rigid obstacle case are then used, with the relative
  //  displacement u1-u2 in place of u.
  //
  //=========================================================================

  class ga_contact_nonmatching_meshes {
    base_vector U1, U2, lambda, ca, r, alpha, WT1, WT2, no, gap;
    base_vector f_coeff, tau_adh, tresca_lim;
    gmm::sub_interval Iu1, Iu2, Ilambda, Ica;
    const mesh_im &mim;
    const mesh_region rg;
    std::unique_ptr<im_data> imd_no, imd_gap;

  public:
    ga_workspace workspace;
    std::string term(size_type option) const {
      return contact_term_name(option) + "(cno,clnt,czt,cun,obs,cln,cf,ctau,"
        "ctresca,calpha,cr)";
    }
    const gmm::sub_interval &interval_u1() const { return Iu1; }
    const gmm::sub_interval &interval_u2() const { return Iu2; }
    const gmm::sub_interval &interval_lambda() const { return Ilambda; }
    const gmm::sub_interval &interval_ca() const { return Ica; }
    size_type size() const
    { return std::max(Ica.last(), std::max(Ilambda.last(), Iu2.last())); }

    void add(const std::string &expr)
    { workspace.add_expression(expr, mim, rg, 0); }

    ga_contact_nonmatching_meshes
    (const mesh_im &mim_, const mesh_region &rg_,
     const mesh_fem &mf_u1, const base_vector &U1_,
     const mesh_fem &mf_u2_proj, const base_vector &U2_,
     const mesh_fem *pmf_lambda, const base_vector *lambda_,
     bool contact_only, const mesh_fem *pmf_coeff = 0,
     const base_vector *f_coeffs = 0, scalar_type r_ = scalar_type(0),
     scalar_type alpha_ = scalar_type(1), const base_vector *WT1_ = 0,
     const base_vector *WT2_ = 0, const mesh_fem *pmf_ca = 0)
      : U1(U1_), U2(U2_), r(1, r_), alpha(1, alpha_),
        Iu1(0, mf_u1.nb_dof()), Iu2(Iu1.last(), mf_u2_proj.nb_dof()),
        Ilambda(Iu2.last(), pmf_lambda ? pmf_lambda->nb_dof() : 0),
        Ica(Ilambda.last(), pmf_ca ? pmf_ca->nb_dof() : 0),
        mim(mim_), rg(rg_) {

      size_type N = mf_u1.linked_mesh().dim();
      GMM_ASSERT1(mf_u1.get_qdim() == N, "wrong qdim for the 1st mesh_fem");
      GMM_ASSERT1(mf_u2_proj.get_qdim() == N,
                  "wrong qdim for the 2nd mesh_fem");
      workspace.add_fem_variable("u1", mf_u1, Iu1, U1);
      workspace.add_fem_variable("u2", mf_u2_proj, Iu2, U2);
      workspace.add_fixed_size_constant("cr", r);
      workspace.add_fixed_size_constant("calpha", alpha);

      // Normal and gap given by the projection, at the integration points
      GMM_ASSERT1(rg.id() != size_type(-1), "Contact between nonmatching "
                  "meshes needs a mesh region stored in the mesh");
      bgeot::multi_index sz_no(1); sz_no[0] = N;
      imd_no = std::make_unique<im_data>(mim, sz_no, rg.id());
      imd_gap = std::make_unique<im_data>(mim, rg.id());
      const projected_fem *ppf = 0;
      for (mr_visitor v(rg, mim.linked_mesh()); !v.finished(); ++v) {
        ppf = dynamic_cast<const projected_fem *>
          (mf_u2_proj.fem_of_element(v.cv()).get());
        if (ppf) break;
      }
      GMM_ASSERT1(ppf, "The second mesh_fem should be defined with a "
                  "projected_fem on the contact region");
      size_type nbpt = imd_no->nb_filtered_index();
      base_vector X;
      {
        ga_workspace wsX;
        wsX.add_interpolation_expression("X", mim, rg);
        ga_interpolation_im_data(wsX, *imd_no, X);
      }
      GMM_ASSERT1(gmm::vect_size(X) == N * nbpt, "Internal error");
      no.resize(N * nbpt); gap.resize(nbpt);
      base_node pt(N), nn(N);
      for (size_type k = 0; k < nbpt; ++k) {
        gmm::copy(gmm::sub_vector(X, gmm::sub_interval(k*N, N)), pt);
        ppf->projection_data(pt, nn, gap[k]);
        for (size_type i = 0; i < N; ++i)  // pointing outwards from body 1
          no[k*N+i] = -nn[i];
      }
      workspace.add_im_data("cno", *imd_no, no);
      workspace.add_im_data("obs", *imd_gap, gap);
      workspace.add_macro("cun", "((u1-u2).cno)");

      if (pmf_lambda) {
        lambda = *lambda_;
        workspace.add_fem_variable("lambda", *pmf_lambda, Ilambda, lambda);
        workspace.add_macro("cln", contact_only ? "lambda" : "(lambda.cno)");
      } else
        workspace.add_macro("cln", "0");
      workspace.add_macro("clnt", (pmf_lambda && !contact_only)
                          ? "lambda" : "(0*cno)");

      if (pmf_ca) {
        ca.resize(pmf_ca->nb_dof());
        workspace.add_fem_variable("ca", *pmf_ca, Ica, ca);
      }

      tau_adh.assign(1, scalar_type(0));
      tresca_lim.assign(1, gmm::default_max(scalar_type()));
      f_coeff.assign(1, scalar_type(0));
      if (!contact_only && pmf_coeff) {
        size_type nbd = pmf_coeff->nb_dof();
        size_type ncoeffs = gmm::vect_size(*f_coeffs)/nbd;
        GMM_ASSERT1(ncoeffs >= 1 && ncoeffs <= 3,
                    "Wrong vector dimension for friction coefficients");
        base_vector *cf[3] = {&f_coeff, &tau_adh, &tresca_lim};
        for (size_type i = 0; i < 3; ++i) {
          cf[i]->resize(nbd);
          if (i < ncoeffs)
            gmm::copy(gmm::sub_vector(*f_coeffs,
                                      gmm::sub_slice(i, nbd, ncoeffs)),
                      *(cf[i]));
          else
            std::fill(cf[i]->begin(), cf[i]->end(),
                      (i == 1) ? scalar_type(0)
                               : gmm::default_max(scalar_type()));
        }
        workspace.add_fem_constant("cf", *pmf_coeff, f_coeff);
        workspace.add_fem_constant("ctau", *pmf_coeff, tau_adh);
        workspace.add_fem_constant("ctresca", *pmf_coeff, tresca_lim);
      } else {
        if (!contact_only) {
          f_coeff[0] = (*f_coeffs)[0];
          if (gmm::vect_size(*f_coeffs) > 1) tau_adh[0] = (*f_coeffs)[1];
          if (gmm::vect_size(*f_coeffs) > 2) tresca_lim[0] = (*f_coeffs)[2];
        }
        workspace.add_fixed_size_constant("cf", f_coeff);
        workspace.add_fixed_size_constant("ctau", tau_adh);
        workspace.add_fixed_size_constant("ctresca", tresca_lim);
      }

      workspace.add_macro("cPt", "(Id(meshdim)-cno@cno)");
      std::string zt = "(0*cno)";
      if (!contact_only) {
        if (WT1_ && WT2_ && gmm::vect_size(*WT1_) == gmm::vect_size(U1)
            && gmm::vect_size(*WT2_) == gmm::vect_size(U2)) {
          WT1 = *WT1_; WT2 = *WT2_;
          workspace.add_fem_constant("cwt1", mf_u1, WT1);
          workspace.add_fem_constant("cwt2", mf_u2_proj, WT2);
          zt = "(cr*calpha*(cPt*((u1-cwt1)-(u2-cwt2))))";
        } else
          zt = "(cr*calpha*(cPt*(u1-u2)))";
      }
      workspace.add_macro("czt", zt);
    }
  };

  // Test function of the relative displacement u1 - u2
  static const std::string jump_test("(Test_u1-Test_u2)");
  static const std::string jump_test2("(Test2_u1-Test2_u2)");

  template<typename MAT>
  static void asm_contact_nonmatching_tangent
  (ga_contact_nonmatching_meshes &ct, MAT &Ku1l, MAT &Klu1, MAT &Ku2l,
   MAT &Klu2, MAT &Kll, MAT &Ku1u1, MAT &Ku2u2, MAT &Ku1u2, MAT *Ku2u1) {
    model_real_sparse_matrix K(ct.size(), ct.size());
    ct.workspace.set_assembled_matrix(K);
    ct.workspace.assembly(2);
    const gmm::sub_interval &I1 = ct.interval_u1(), &I2 = ct.interval_u2();
    const gmm::sub_interval &Il = ct.interval_lambda();
    if (gmm::mat_nrows(Ku1l)) gmm::add(gmm::sub_matrix(K, I1, Il), Ku1l);
    if (gmm::mat_nrows(Klu1)) gmm::add(gmm::sub_matrix(K, Il, I1), Klu1);
    if (gmm::mat_nrows(Ku2l)) gmm::add(gmm::sub_matrix(K, I2, Il), Ku2l);
    if (gmm::mat_nrows(Klu2)) gmm::add(gmm::sub_matrix(K, Il, I2), Klu2);
    if (gmm::mat_nrows(Kll)) gmm::add(gmm::sub_matrix(K, Il, Il), Kll);
    if (gmm::mat_nrows(Ku1u1)) gmm::add(gmm::sub_matrix(K, I1, I1), Ku1u1);
    if (gmm::mat_nrows(Ku2u2)) gmm::add(gmm::sub_matrix(K, I2, I2), Ku2u2);
    if (gmm::mat_nrows(Ku1u2)) gmm::add(gmm::sub_matrix(K, I1, I2), Ku1u2);
    if (Ku2u1 && gmm::mat_nrows(*Ku2u1))
      gmm::add(gmm::sub_matrix(K, I2, I1), *Ku2u1);
  }

  template<typename VECT1>
  static void asm_contact_nonmatching_rhs
  (ga_contact_nonmatching_meshes &ct, VECT1 &Ru1, VECT1 &Ru2, VECT1 *Rl) {
    base_vector V(ct.size());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::add(gmm::sub_vector(V, ct.interval_u1()), Ru1);
    gmm::add(gmm::sub_vector(V, ct.interval_u2()), Ru2);
    if (Rl) gmm::add(gmm::sub_vector(V, ct.interval_lambda()), *Rl);
  }

  void asm_nonmatching_meshes_normal_source_term_
  (base_vector &R, const mesh_im &mim, const mesh_fem &mf_u1,
   const mesh_fem &mf_u2_proj, const mesh_fem &mf_lambda,
   const base_vector &lambda, const mesh_region &rg) {
    bool contact_only = (mf_lambda.get_qdim() == 1);
    base_vector U1(mf_u1.nb_dof()), U2(mf_u2_proj.nb_dof()), dummy_f(1);
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1, mf_u2_proj, U2,
                                     &mf_lambda, &lambda, contact_only, 0,
                                     contact_only ? 0 : &dummy_f);
    ct.add(ct.term(RHS_U_V1) + ".Test_u1");
    base_vector V(ct.size());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::copy(gmm::sub_vector(V, ct.interval_u1()), R);
  }

  scalar_type asm_nonmatching_meshes_contact_area_
  (const mesh_im &mim, const mesh_fem &mf_u1, const base_vector &U1,
   const mesh_fem &mf_u2_proj, const base_vector &U2_proj,
   const mesh_region &rg_, scalar_type threshold_factor,
   const mesh_fem *mf_lambda, const base_vector *lambda,
   scalar_type threshold_pressure_factor) {

    mesh_region rg(rg_);
    if (!rg.get_parent_mesh()) rg.from_mesh(mim.linked_mesh());
    mesh_fem mf_ca(mf_u1.linked_mesh());
    mf_ca.set_classical_finite_element(rg.index(), 1);

    base_vector mesh_size(mf_ca.nb_dof()), mesh_size2(mf_ca.nb_dof());
    asm_contact_base_integral(mesh_size2, mim, mf_ca, rg);
    for (dal::bv_visitor_c dof(mf_ca.basic_dof_on_region(rg));
         !dof.finished(); ++dof)
      mesh_size[dof] = sqrt(mesh_size2[dof]);

    base_vector threshold(mf_ca.nb_dof());
    if (mf_lambda && lambda) {
      base_vector pressure(mf_ca.nb_dof()), dummy_f(1);
      bool contact_only = (mf_lambda->get_qdim() == 1);
      {
        ga_contact_nonmatching_meshes
          ct(mim, rg, mf_u1, U1, mf_u2_proj, U2_proj, mf_lambda, lambda,
             contact_only, 0, contact_only ? 0 : &dummy_f, scalar_type(0),
             scalar_type(1), 0, 0, &mf_ca);
        ct.add(ct.term(CONTACT_PRESSURE) + "*Test_ca");
        base_vector V(ct.size());
        ct.workspace.set_assembled_vector(V);
        ct.workspace.assembly(1);
        gmm::copy(gmm::sub_vector(V, ct.interval_ca()), pressure);
      }
      for (dal::bv_visitor_c dof(mf_ca.basic_dof_on_region(rg));
           !dof.finished(); ++dof)
        pressure[dof] /= mesh_size2[dof];

      // in areas where pressure is clearly non-zero set a low threshold
      // in order to avoid false negative contact detection
      scalar_type threshold_pressure(threshold_pressure_factor *
                                     gmm::vect_norminf(pressure));
      gmm::copy(gmm::scaled(mesh_size, scalar_type(-1)), threshold);
      for (getfem::mr_visitor v(rg); !v.finished(); ++v) {
        size_type nbdof = mf_ca.nb_basic_dof_of_face_of_element(v.cv(), v.f());
        mesh_fem::ind_dof_face_ct::const_iterator
          itdof = mf_ca.ind_basic_dof_of_face_of_element(v.cv(), v.f()).begin();
        bool all_positive = true;
        for (size_type k=0; k < nbdof; ++k, ++itdof)
          if (pressure[*itdof] < threshold_pressure)
            { all_positive = false; break; }
        if (!all_positive) {
          itdof = mf_ca.ind_basic_dof_of_face_of_element(v.cv(), v.f()).begin();
          for (size_type k=0; k < nbdof; ++k, ++itdof)
            threshold[*itdof] = threshold_factor * mesh_size[*itdof];
        }
      }
    }
    else
      gmm::copy(gmm::scaled(mesh_size, threshold_factor), threshold);

    // compute the total contact area
    // remark: the CONTACT_FLAG option misuses lambda as a threshold field
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1, mf_u2_proj, U2_proj,
                                     &mf_ca, &threshold, true);
    ct.add(ct.term(CONTACT_FLAG));
    ct.workspace.assembly(0);
    return ct.workspace.assembled_potential();
  }


  //=========================================================================
  //
  //  Integral augmented Lagrangian brick (given obstacle, u, lambda).
  //
  //=========================================================================

  template<typename MAT>
  static void asm_contact_rigid_tangent(ga_contact_rigid_obstacle &ct,
                                        MAT &Kul, MAT &Klu, MAT &Kll, MAT &Kuu) {
    ct.workspace.assembly(2);
    const auto &K = ct.workspace.assembled_matrix();
    if (!gmm::mat_nrows(K)) return;
    const gmm::sub_interval &Iu = ct.interval_u(), &Il = ct.interval_lambda();
    gmm::add(gmm::sub_matrix(K, Iu, Il), Kul);
    gmm::add(gmm::sub_matrix(K, Il, Iu), Klu);
    gmm::add(gmm::sub_matrix(K, Il, Il), Kll);
    gmm::add(gmm::sub_matrix(K, Iu, Iu), Kuu);
  }

  template<typename VECT1>
  static void asm_contact_rigid_rhs(ga_contact_rigid_obstacle &ct,
                                    VECT1 &Ru, VECT1 &Rl) {
    base_vector V(ct.interval_lambda().last());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::add(gmm::sub_vector(V, ct.interval_u()), Ru);
    gmm::add(gmm::sub_vector(V, ct.interval_lambda()), Rl);
  }

  template<typename MAT, typename VECT1>
  void asm_Alart_Curnier_contact_rigid_obstacle_tangent_matrix // frictionless
  (MAT &Kul, MAT &Klu, MAT &Kll, MAT &Kuu,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem &mf_lambda, const VECT1 &lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    size_type subterm1 = (option == 3) ? K_UL_V2 : K_UL_V1;
    size_type subterm2 = (option == 3) ? K_UL_V1 : K_UL_V3;
    size_type subterm3 = (option == 3) ? K_LL_V2 : K_LL_V1;
    size_type subterm4 = (option == 2) ? K_UU_V2 : K_UU_V1;

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_lambda,
                                 &lambda, true, 0, 0, r);
    switch (option) {
    case 1: case 3:
      ct.add("(" + ct.term(subterm1) + ".Test_u)*Test2_lambda");
      ct.add("(" + ct.term(subterm2) + ".Test2_u)*Test_lambda");
      ct.add(ct.term(subterm3) + "*Test_lambda*Test2_lambda");
      break;
    case 2:
      ct.add("(" + ct.term(subterm2) + ".Test_u)*Test2_lambda");
      ct.add(ct.term(subterm3) + "*Test_lambda*Test2_lambda");
      ct.add("Test_u.(" + ct.term(subterm4) + "*Test2_u)");
      break;
    }
    asm_contact_rigid_tangent(ct, Kul, Klu, Kll, Kuu);
  }

  template<typename MAT, typename VECT1>
  void asm_Alart_Curnier_contact_rigid_obstacle_tangent_matrix // with friction
  (MAT &Kul, MAT &Klu, MAT &Kll, MAT &Kuu,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem &mf_lambda, const VECT1 &lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs, scalar_type r,
   scalar_type alpha, const VECT1 *WT,
   scalar_type gamma, const VECT1 *VT,
   const mesh_region &rg, int option = 1) {

    size_type subterm1, subterm2, subterm3;
    switch (option) {
    case 1 : subterm1 = K_UL_FRICT_V1; subterm2 = K_UL_FRICT_V4;
      subterm3 = K_LL_FRICT_V1; break;
    case 2 : subterm1 = K_UL_FRICT_V3; subterm2 = K_UL_FRICT_V4;
      subterm3 = K_LL_FRICT_V1; break;
    case 3 : subterm1 = K_UL_FRICT_V2; subterm2 = K_UL_FRICT_V5;
      subterm3 = K_LL_FRICT_V2; break;
    case 4 : subterm1 = K_UL_FRICT_V7; subterm2 = K_UL_FRICT_V8;
      subterm3 = K_LL_FRICT_V4; break;
    default : GMM_ASSERT1(false, "Incorrect option");
    }

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_lambda,
                                 &lambda, false, pmf_coeff, f_coeffs, r, alpha,
                                 WT, gamma, VT);
    ct.add("Test_u.(" + ct.term(subterm1) + "*Test2_lambda)");
    ct.add("Test2_u.(" + ct.term(subterm2) + "*Test_lambda)");
    ct.add("Test_lambda.(" + ct.term(subterm3) + "*Test2_lambda)");
    if (option == 2)
      ct.add("Test_u.(" + ct.term(K_UU_FRICT_V3) + "*Test2_u)");
    asm_contact_rigid_tangent(ct, Kul, Klu, Kll, Kuu);
  }

  template<typename VECT1>
  void asm_Alart_Curnier_contact_rigid_obstacle_rhs // frictionless
  (VECT1 &Ru, VECT1 &Rl,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem &mf_lambda, const VECT1 &lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    size_type subterm1;
    switch (option) {
    case 1 : subterm1 = RHS_U_V1; break;
    case 2 : subterm1 = RHS_U_V2; break;
    case 3 : subterm1 = RHS_U_V4; break;
    default : GMM_ASSERT1(false, "Incorrect option");
    }
    size_type subterm2 = (option == 3) ? RHS_L_V2 : RHS_L_V1;

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_lambda,
                                 &lambda, true, 0, 0, r);
    ct.add(ct.term(subterm1) + ".Test_u");
    ct.add(ct.term(subterm2) + "*Test_lambda");
    asm_contact_rigid_rhs(ct, Ru, Rl);
  }

  template<typename VECT1>
  void asm_Alart_Curnier_contact_rigid_obstacle_rhs // with friction
  (VECT1 &Ru, VECT1 &Rl,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem &mf_lambda, const VECT1 &lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs, scalar_type r,
   scalar_type alpha, const VECT1 *WT,
   scalar_type gamma, const VECT1 *VT,
   const mesh_region &rg, int option = 1) {

    size_type subterm1, subterm2;
    switch (option) {
    case 1 : subterm1 = RHS_U_FRICT_V1; subterm2 = RHS_L_FRICT_V1; break;
    case 2 : subterm1 = RHS_U_FRICT_V6; subterm2 = RHS_L_FRICT_V1; break;
    case 3 : subterm1 = RHS_U_FRICT_V4; subterm2 = RHS_L_FRICT_V2; break;
    case 4 : subterm1 = RHS_U_FRICT_V5; subterm2 = RHS_L_FRICT_V4; break;
    default : GMM_ASSERT1(false, "Incorrect option");
    }

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, &mf_lambda,
                                 &lambda, false, pmf_coeff, f_coeffs, r, alpha,
                                 WT, gamma, VT);
    ct.add(ct.term(subterm1) + ".Test_u");
    ct.add(ct.term(subterm2) + ".Test_lambda");
    asm_contact_rigid_rhs(ct, Ru, Rl);
  }

  struct integral_contact_rigid_obstacle_brick : public virtual_brick {

    bool contact_only;
    int option;

    // option = 1 : Alart-Curnier
    // option = 2 : symmetric Alart-Curnier (with friction, almost symmetric),
    // option = 3 : Unsymmetric method based on augmented multipliers
    // option = 4 : Unsymmetric method based on augmented multipliers
    //              with De-Saxce projection.

    virtual void asm_real_tangent_terms(const model &md, size_type /* ib */,
                                        const model::varnamelist &vl,
                                        const model::varnamelist &dl,
                                        const model::mimlist &mims,
                                        model::real_matlist &matl,
                                        model::real_veclist &vecl,
                                        model::real_veclist &,
                                        size_type region,
                                        build_version version) const {
      GMM_ASSERT1(mims.size() == 1,
                  "Integral contact with rigid obstacle bricks need a single mesh_im");
      GMM_ASSERT1(vl.size() == 2,
                  "Integral contact with rigid obstacle bricks need two variables");
      GMM_ASSERT1(dl.size() >= 2 && dl.size() <= 7,
                  "Wrong number of data for integral contact with rigid obstacle "
                  << "brick, " << dl.size() << " should be between 2 and 7.");
      GMM_ASSERT1(matl.size() == size_type(3 + (option == 2 && !contact_only)),
                  "Wrong number of terms for "
                  "integral contact with rigid obstacle brick");

      // variables : u, lambda. The variable lambda should be scalar in the
      //             frictionless case and vector valued in the case with
      //             friction.
      // data      : obstacle, r for the version without friction
      //           : obstacle, r, friction_coeffs, alpha, w_t, gamma, v_t for
      //             the version with friction. alpha, w_t , gamma and v_t
      //             are optional and equal to 1, 0, 1 and 0 by default,
      //             respectively.

      const model_real_plain_vector &u = md.real_variable(vl[0]);
      const mesh_fem &mf_u = md.mesh_fem_of_variable(vl[0]);
      const model_real_plain_vector &lambda = md.real_variable(vl[1]);
      const mesh_fem &mf_lambda = md.mesh_fem_of_variable(vl[1]);
      GMM_ASSERT1(mf_lambda.get_qdim() == (contact_only ? 1 : mf_u.get_qdim()),
                  "The contact stress has not the right dimension");
      const model_real_plain_vector &obstacle = md.real_variable(dl[0]);
      const mesh_fem &mf_obstacle = md.mesh_fem_of_variable(dl[0]);
      size_type sl = gmm::vect_size(obstacle) * mf_obstacle.get_qdim()
        / mf_obstacle.nb_dof();
      GMM_ASSERT1(sl == 1, "the data corresponding to the obstacle has not "
                  "the right format");

      const model_real_plain_vector &vr = md.real_variable(dl[1]);
      GMM_ASSERT1(gmm::vect_size(vr) == 1, "Parameter r should be a scalar");
      const mesh_im &mim = *mims[0];

      const model_real_plain_vector dummy_vec(0);
      const model_real_plain_vector &friction_coeffs = contact_only
                                                     ? dummy_vec : md.real_variable(dl[2]);
      const mesh_fem *pmf_coeff = contact_only ? 0 : md.pmesh_fem_of_variable(dl[2]);
      sl = gmm::vect_size(friction_coeffs);
      if (pmf_coeff) { sl *= pmf_coeff->get_qdim(); sl /= pmf_coeff->nb_dof(); }
      GMM_ASSERT1(sl == 1 || sl == 2 || sl == 3 || contact_only,
                  "the data corresponding to the friction coefficient "
                  "has not the right format");

      scalar_type alpha = 1;
      if (!contact_only && dl.size() >= 4) {
        alpha = md.real_variable(dl[3])[0];
        GMM_ASSERT1(gmm::vect_size(md.real_variable(dl[3])) == 1,
                    "Parameter alpha should be a scalar");
      }

      const model_real_plain_vector *WT = 0;
      if (!contact_only && dl.size() >= 5) {
        if (dl[4].compare(vl[0]) != 0)
          WT = &(md.real_variable(dl[4]));
        else if (md.n_iter_of_variable(vl[0]) > 1)
          WT = &(md.real_variable(vl[0],1));
      }

      scalar_type gamma = 1;
      if (!contact_only && dl.size() >= 6) {
        GMM_ASSERT1(gmm::vect_size(md.real_variable(dl[5])) == 1,
                    "Parameter gamma should be a scalar");
        gamma = md.real_variable(dl[5])[0];
      }

      const model_real_plain_vector *VT
        = (!contact_only && dl.size()>=7) ? &(md.real_variable(dl[6])) : 0;

      mesh_region rg(region);
      mf_u.linked_mesh().intersect_with_mpi_region(rg);

      if (version & model::BUILD_MATRIX) {
        GMM_TRACE2("Integral contact with rigid obstacle friction tangent term");
        gmm::clear(matl[0]); gmm::clear(matl[1]); gmm::clear(matl[2]);
        if (matl.size() >= 4) gmm::clear(matl[3]);
        size_type fourthmat = (matl.size() >= 4) ? 3 : 1;
        if (contact_only)
          asm_Alart_Curnier_contact_rigid_obstacle_tangent_matrix
            (matl[0], matl[1], matl[2], matl[fourthmat], mim,
             mf_u, u, mf_obstacle, obstacle, mf_lambda, lambda, vr[0],
             rg, option);
        else
          asm_Alart_Curnier_contact_rigid_obstacle_tangent_matrix
            (matl[0], matl[1], matl[2], matl[fourthmat], mim,
             mf_u, u, mf_obstacle, obstacle, mf_lambda, lambda,
             pmf_coeff, &friction_coeffs, vr[0], alpha, WT, gamma, VT,
             rg, option);
      }

      if (version & model::BUILD_RHS) {
        gmm::clear(vecl[0]); gmm::clear(vecl[1]); gmm::clear(vecl[2]);
        if (matl.size() >= 4) gmm::clear(vecl[3]);

        if (contact_only)
          asm_Alart_Curnier_contact_rigid_obstacle_rhs
            (vecl[0], vecl[2], mim,
             mf_u, u, mf_obstacle, obstacle, mf_lambda, lambda, vr[0],
             rg, option);
        else
          asm_Alart_Curnier_contact_rigid_obstacle_rhs
            (vecl[0], vecl[2], mim,
             mf_u, u, mf_obstacle, obstacle, mf_lambda, lambda,
             pmf_coeff, &friction_coeffs, vr[0], alpha, WT, gamma, VT,
             rg, option);
      }

    }

    integral_contact_rigid_obstacle_brick(bool contact_only_, int option_) {
      option = option_;
      contact_only = contact_only_;
      set_flags(contact_only
                ? "Integral contact with rigid obstacle brick"
                : "Integral contact and friction with rigid obstacle brick",
                false /* is linear*/,
                (option==2) && contact_only /* is symmetric */,
                false /* is coercive */,
                true /* is real */, false /* is complex */);
    }

  };


  //=========================================================================
  //  Add a frictionless contact condition with a rigid obstacle given
  //  by a level set.
  //=========================================================================

  size_type add_integral_contact_with_rigid_obstacle_brick
  (model &md, const mesh_im &mim, const std::string &varname_u,
   const std::string &multname_n, const std::string &dataname_obs,
   const std::string &dataname_r, size_type region, int option) {

    pbrick pbr
      = std::make_shared<integral_contact_rigid_obstacle_brick>(true, option);

    model::termlist tl;

    switch (option) {
    case 1 : case 3 :
      tl.push_back(model::term_description(varname_u, multname_n, false)); // UL
      tl.push_back(model::term_description(multname_n, varname_u, false)); // LU
      tl.push_back(model::term_description(multname_n, multname_n, true)); // LL
      break;
    case 2 :
      tl.push_back(model::term_description(varname_u, multname_n, true));  // UL
      tl.push_back(model::term_description(varname_u, varname_u, true));   // UU (fourthmat == 1)
      tl.push_back(model::term_description(multname_n, multname_n, true)); // LL
      break;
    default :GMM_ASSERT1(false,
                         "Incorrect option for integral contact brick");

    }
    model::varnamelist dl(1, dataname_obs);
    dl.push_back(dataname_r);

    model::varnamelist vl(1, varname_u);
    vl.push_back(multname_n);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region);
  }


  //=========================================================================
  //  Add a contact condition with Coulomb friction with a rigid obstacle
  //  given by a level set.
  //=========================================================================

  size_type add_integral_contact_with_rigid_obstacle_brick
  (model &md, const mesh_im &mim, const std::string &varname_u,
   const std::string &multname, const std::string &dataname_obs,
   const std::string &dataname_r, const std::string &dataname_friction_coeffs,
   size_type region, int option,
   const std::string &dataname_alpha, const std::string &dataname_wt,
   const std::string &dataname_gamma, const std::string &dataname_vt) {

    pbrick pbr = std::make_shared<integral_contact_rigid_obstacle_brick>
      (false, option);

    model::termlist tl;

    switch (option) {
    case 1: case 3: case 4:
      tl.push_back(model::term_description(varname_u, multname, false)); // UL
      tl.push_back(model::term_description(multname, varname_u, false)); // LU
      tl.push_back(model::term_description(multname, multname, true));   // LL
      break;
    case 2:
      tl.push_back(model::term_description(varname_u, multname, false)); // UL
      tl.push_back(model::term_description(multname, varname_u, false)); // LU
      tl.push_back(model::term_description(multname, multname, true));   // LL
      tl.push_back(model::term_description(varname_u, varname_u, true)); // UU
      break;
    default :GMM_ASSERT1(false,
                         "Incorrect option for integral contact brick");
    }
    model::varnamelist dl(1, dataname_obs);
    dl.push_back(dataname_r);
    dl.push_back(dataname_friction_coeffs);
    if (dataname_alpha.size()) {
      dl.push_back(dataname_alpha);
      if (dataname_wt.size()) {
        dl.push_back(dataname_wt);
        if (dataname_gamma.size()) {
          dl.push_back(dataname_gamma);
          if (dataname_vt.size()) dl.push_back(dataname_vt);
        }
      }
    }

    model::varnamelist vl(1, varname_u);
    vl.push_back(multname);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region);
  }


  //=========================================================================
  //
  //  Integral penalized contact with friction (given obstacle, u, lambda).
  //
  //=========================================================================

  template<typename MAT, typename VECT1>
  void asm_penalized_contact_rigid_obstacle_tangent_matrix // frictionless
  (MAT &Kuu,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, pmf_lambda,
                                 lambda, true, 0, 0, r);
    ct.add("Test_u.(" + ct.term((option == 1) ? K_UU_V1 : K_UU_V2)
           + "*Test2_u)");
    ct.workspace.assembly(2);
    if (gmm::mat_nrows(ct.workspace.assembled_matrix()))
      gmm::add(gmm::sub_matrix(ct.workspace.assembled_matrix(),
                               ct.interval_u(), ct.interval_u()), Kuu);
  }


  template<typename VECT1>
  void asm_penalized_contact_rigid_obstacle_rhs // frictionless
  (VECT1 &Ru,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, pmf_lambda,
                                 lambda, true, 0, 0, r);
    ct.add(ct.term((option == 1) ? RHS_U_V5 : RHS_U_V2) + ".Test_u");
    base_vector V(ct.interval_lambda().last());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::add(gmm::sub_vector(V, ct.interval_u()), Ru);
  }

  template<typename MAT, typename VECT1>
  void asm_penalized_contact_rigid_obstacle_tangent_matrix // with friction
  (MAT &Kuu,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs, scalar_type r,
   scalar_type alpha, const VECT1 *WT,
   const mesh_region &rg, int option = 1) {

    size_type subterm = 0;
    switch (option) {
    case 1 : subterm =  K_UU_FRICT_V4; break;
    case 2 : subterm =  K_UU_FRICT_V3; break;
    case 3 : subterm =  K_UU_FRICT_V5; break;
    }

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, pmf_lambda,
                                 lambda, false, pmf_coeff, f_coeffs, r, alpha,
                                 WT);
    ct.add("Test_u.(" + ct.term(subterm) + "*Test2_u)");
    ct.workspace.assembly(2);
    if (gmm::mat_nrows(ct.workspace.assembled_matrix()))
      gmm::add(gmm::sub_matrix(ct.workspace.assembled_matrix(),
                               ct.interval_u(), ct.interval_u()), Kuu);
  }


  template<typename VECT1>
  void asm_penalized_contact_rigid_obstacle_rhs // with friction
  (VECT1 &Ru,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u, const VECT1 &U,
   const getfem::mesh_fem &mf_obs, const VECT1 &obs,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs, scalar_type r,
   scalar_type alpha, const VECT1 *WT,
   const mesh_region &rg, int option = 1) {

    size_type subterm = 0;
    switch (option) {
    case 1 : subterm =  RHS_U_FRICT_V7; break;
    case 2 : subterm =  RHS_U_FRICT_V6; break;
    case 3 : subterm =  RHS_U_FRICT_V8; break;
    }

    ga_contact_rigid_obstacle ct(mim, rg, mf_u, U, mf_obs, obs, pmf_lambda,
                                 lambda, false, pmf_coeff, f_coeffs, r, alpha,
                                 WT);
    ct.add(ct.term(subterm) + ".Test_u");
    base_vector V(ct.interval_lambda().last());
    ct.workspace.set_assembled_vector(V);
    ct.workspace.assembly(1);
    gmm::add(gmm::sub_vector(V, ct.interval_u()), Ru);
  }

  struct penalized_contact_rigid_obstacle_brick : public virtual_brick {

    bool contact_only;
    int option;

    virtual void asm_real_tangent_terms(const model &md, size_type /* ib */,
                                        const model::varnamelist &vl,
                                        const model::varnamelist &dl,
                                        const model::mimlist &mims,
                                        model::real_matlist &matl,
                                        model::real_veclist &vecl,
                                        model::real_veclist &,
                                        size_type region,
                                        build_version version) const {
      // Integration method
      GMM_ASSERT1(mims.size() == 1,
                  "Penalized contact with rigid obstacle bricks need a single mesh_im");
      const mesh_im &mim = *mims[0];

      // Variables : u
      GMM_ASSERT1(vl.size() == 1,
                  "Penalized contact with rigid obstacle bricks need a single variable");
      const model_real_plain_vector &u = md.real_variable(vl[0]);
      const mesh_fem &mf_u = md.mesh_fem_of_variable(vl[0]);

      size_type N = mf_u.linked_mesh().dim();

      // Data : obs, r, [lambda,] [friction_coeffs,] [alpha,] [WT]
      size_type nb_data_1 = ((option == 1) ? 2 : 3) + (contact_only ? 0 : 1);
      size_type nb_data_2 = nb_data_1 + (contact_only ? 0 : 2);
      GMM_ASSERT1(dl.size() >= nb_data_1 && dl.size() <= nb_data_2,
                  "Wrong number of data for penalized contact with rigid obstacle  "
                  << "brick, " << dl.size() << " should be between "
                  << nb_data_1 << " and " << nb_data_2 << ".");

      size_type nd = 0;
      const model_real_plain_vector &obs = md.real_variable(dl[nd]);
      const mesh_fem &mf_obs = md.mesh_fem_of_variable(dl[nd]);
      size_type sl = gmm::vect_size(obs) * mf_obs.get_qdim() / mf_obs.nb_dof();
      GMM_ASSERT1(sl == 1, "the data corresponding to the obstacle has not "
                  "the right format");

      nd++;
      const model_real_plain_vector &vr = md.real_variable(dl[nd]);
      GMM_ASSERT1(gmm::vect_size(vr) == 1, "Parameter r should be a scalar");

      const model_real_plain_vector *lambda = 0;
      const mesh_fem *pmf_lambda = 0;
      if (option != 1) {
        nd++;
        lambda = &(md.real_variable(dl[nd]));
        pmf_lambda = md.pmesh_fem_of_variable(dl[nd]);
        sl = gmm::vect_size(*lambda) * pmf_lambda->get_qdim() / pmf_lambda->nb_dof();
        GMM_ASSERT1(sl == (contact_only ? 1 : N),
                    "the data corresponding to the contact stress "
                    "has not the right format");
      }

      const model_real_plain_vector *f_coeffs = 0;
      const mesh_fem *pmf_coeff = 0;
      scalar_type alpha = 1;
      const model_real_plain_vector *WT = 0;
      if (!contact_only) {
        nd++;
        f_coeffs = &(md.real_variable(dl[nd]));
        pmf_coeff = md.pmesh_fem_of_variable(dl[nd]);
        sl = gmm::vect_size(*f_coeffs);
        if (pmf_coeff) { sl *= pmf_coeff->get_qdim(); sl /= pmf_coeff->nb_dof(); }
        GMM_ASSERT1(sl == 1 || sl == 2 || sl == 3,
                    "the data corresponding to the friction coefficient "
                    "has not the right format");
        if (dl.size() > nd+1) {
          nd++;
          alpha = md.real_variable(dl[nd])[0];
          GMM_ASSERT1(gmm::vect_size(md.real_variable(dl[nd])) == 1,
                      "Parameter alpha should be a scalar");
        }

        if (dl.size() > nd+1) {
          nd++;
          if (dl[nd].compare(vl[0]) != 0)
            WT = &(md.real_variable(dl[nd]));
          else if (md.n_iter_of_variable(vl[0]) > 1)
            WT = &(md.real_variable(vl[0],1));
        }
      }

      GMM_ASSERT1(matl.size() == 1, "Wrong number of terms for "
                  "penalized contact with rigid obstacle brick");

      mesh_region rg(region);
      mf_u.linked_mesh().intersect_with_mpi_region(rg);

      if (version & model::BUILD_MATRIX) {
        GMM_TRACE2("Penalized contact with rigid obstacle tangent term");
        gmm::clear(matl[0]);
        if (contact_only)
          asm_penalized_contact_rigid_obstacle_tangent_matrix
            (matl[0], mim, mf_u, u, mf_obs, obs, pmf_lambda, lambda,
             vr[0], rg, option);
        else
          asm_penalized_contact_rigid_obstacle_tangent_matrix
            (matl[0], mim, mf_u, u, mf_obs, obs, pmf_lambda, lambda,
             pmf_coeff, f_coeffs, vr[0], alpha, WT, rg, option);
      }

      if (version & model::BUILD_RHS) {
        gmm::clear(vecl[0]);
        if (contact_only)
          asm_penalized_contact_rigid_obstacle_rhs
            (vecl[0], mim, mf_u, u, mf_obs, obs, pmf_lambda, lambda,
             vr[0], rg, option);
        else
          asm_penalized_contact_rigid_obstacle_rhs
            (vecl[0], mim, mf_u, u, mf_obs, obs, pmf_lambda, lambda,
             pmf_coeff, f_coeffs, vr[0], alpha, WT, rg, option);
      }

    }

    penalized_contact_rigid_obstacle_brick(bool contact_only_, int option_) {
      contact_only = contact_only_;
      option = option_;
      set_flags(contact_only
                ? "Integral penalized contact with rigid obstacle brick"
                : "Integral penalized contact and friction with rigid obstacle brick",
                false /* is linear*/, contact_only /* is symmetric */,
                true /* is coercive */, true /* is real */,
                false /* is complex */);
    }

  };


  //=========================================================================
  //  Add a frictionless contact condition with a rigid obstacle given
  //  by a level set.
  //=========================================================================

  size_type add_penalized_contact_with_rigid_obstacle_brick
  (model &md, const mesh_im &mim, const std::string &varname_u,
   const std::string &dataname_obs, const std::string &dataname_r,
   size_type region, int option, const std::string &dataname_n) {

    pbrick pbr = std::make_shared<penalized_contact_rigid_obstacle_brick>
      (true, option);

    model::termlist tl;
    tl.push_back(model::term_description(varname_u, varname_u, true));

    model::varnamelist dl(1, dataname_obs);
    dl.push_back(dataname_r);
    switch (option) {
    case 1: break;
    case 2: dl.push_back(dataname_n); break;
    default: GMM_ASSERT1(false, "Penalized contact brick : invalid option");
    }

    model::varnamelist vl(1, varname_u);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region);
  }

  //=========================================================================
  //  Add a contact condition with friction with a rigid obstacle given
  //  by a level set.
  //=========================================================================

  size_type add_penalized_contact_with_rigid_obstacle_brick
  (model &md, const mesh_im &mim, const std::string &varname_u,
   const std::string &dataname_obs, const std::string &dataname_r,
   const std::string &dataname_friction_coeffs,
   size_type region, int option, const std::string &dataname_lambda,
   const std::string &dataname_alpha, const std::string &dataname_wt) {

    pbrick pbr = std::make_shared<penalized_contact_rigid_obstacle_brick>
      (false, option);

    model::termlist tl;
    tl.push_back(model::term_description(varname_u, varname_u, false));

    model::varnamelist dl(1, dataname_obs);
    dl.push_back(dataname_r);
    switch (option) {
    case 1: break;
    case 2: case 3: dl.push_back(dataname_lambda); break;
    default: GMM_ASSERT1(false, "Penalized contact brick : invalid option");
    }
    dl.push_back(dataname_friction_coeffs);
    if (dataname_alpha.size() > 0) {
      dl.push_back(dataname_alpha);
      if (dataname_wt.size() > 0) dl.push_back(dataname_wt);
    }

    model::varnamelist vl(1, varname_u);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region);
  }


  //=========================================================================
  //
  //  Integral contact (with friction) between non-matching meshes.
  //
  //=========================================================================

  template<typename MAT, typename VEC>
  void asm_Alart_Curnier_contact_nonmatching_meshes_tangent_matrix // frictionless
  (MAT &Ku1l, MAT &Klu1, MAT &Ku2l, MAT &Klu2, MAT &Kll,
   MAT &Ku1u1, MAT &Ku2u2, MAT &Ku1u2,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VEC &U1,
   const getfem::mesh_fem &mf_u2, const VEC &U2,
   const getfem::mesh_fem &mf_lambda, const VEC &lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    size_type subterm1 = (option == 3) ? K_UL_V2 : K_UL_V1;
    size_type subterm2 = (option == 3) ? K_UL_V1 : K_UL_V3;
    size_type subterm3 = (option == 3) ? K_LL_V2 : K_LL_V1;
    size_type subterm4 = (option == 2) ? K_UU_V2 : K_UU_V1;

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2));
    base_vector l_(gmm::vect_size(lambda));
    gmm::copy(U1, U1_); gmm::copy(U2, U2_); gmm::copy(lambda, l_);
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     &mf_lambda, &l_, true, 0, 0, r);
    switch (option) {
    case 1: case 3:
      ct.add("(" + ct.term(subterm1) + "." + jump_test + ")*Test2_lambda");
      ct.add("(" + ct.term(subterm2) + "." + jump_test2 + ")*Test_lambda");
      ct.add(ct.term(subterm3) + "*Test_lambda*Test2_lambda");
      break;
    case 2:
      ct.add("(" + ct.term(subterm2) + "." + jump_test + ")*Test2_lambda");
      ct.add(ct.term(subterm3) + "*Test_lambda*Test2_lambda");
      ct.add(jump_test + ".(" + ct.term(subterm4) + "*" + jump_test2 + ")");
      break;
    }
    asm_contact_nonmatching_tangent(ct, Ku1l, Klu1, Ku2l, Klu2, Kll,
                                    Ku1u1, Ku2u2, Ku1u2, (MAT *)(0));
  }

  template<typename MAT, typename VEC>
  void asm_Alart_Curnier_contact_nonmatching_meshes_tangent_matrix // with friction
  (MAT &Ku1l, MAT &Klu1, MAT &Ku2l, MAT &Klu2, MAT &Kll,
   MAT &Ku1u1, MAT &Ku2u2, MAT &Ku1u2, MAT &Ku2u1,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VEC &U1,
   const getfem::mesh_fem &mf_u2, const VEC &U2,
   const getfem::mesh_fem &mf_lambda, const VEC &lambda,
   const getfem::mesh_fem *pmf_coeff, const VEC *f_coeffs,
   scalar_type r, scalar_type alpha,
   const VEC *WT1, const VEC *WT2,
   const mesh_region &rg, int option = 1) {

    size_type subterm1, subterm2, subterm3;
    switch (option) {
    case 1 :
      subterm1 = K_UL_FRICT_V1; subterm2 = K_UL_FRICT_V4; subterm3 = K_LL_FRICT_V1;
      break;
    case 2 :
      subterm1 = K_UL_FRICT_V3; subterm2 = K_UL_FRICT_V4; subterm3 = K_LL_FRICT_V1;
      break;
    case 3 :
      subterm1 = K_UL_FRICT_V2; subterm2 = K_UL_FRICT_V5; subterm3 = K_LL_FRICT_V2;
      break;
    case 4 :
      subterm1 = K_UL_FRICT_V7; subterm2 = K_UL_FRICT_V8; subterm3 = K_LL_FRICT_V4;
      break;
    default : GMM_ASSERT1(false, "Incorrect option");
    }

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2));
    base_vector l_(gmm::vect_size(lambda)), f_(gmm::vect_size(*f_coeffs));
    base_vector WT1_, WT2_;
    gmm::copy(U1, U1_); gmm::copy(U2, U2_); gmm::copy(lambda, l_);
    gmm::copy(*f_coeffs, f_);
    if (WT1 && WT2) {
      gmm::resize(WT1_, gmm::vect_size(*WT1)); gmm::copy(*WT1, WT1_);
      gmm::resize(WT2_, gmm::vect_size(*WT2)); gmm::copy(*WT2, WT2_);
    }
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     &mf_lambda, &l_, false, pmf_coeff, &f_,
                                     r, alpha, &WT1_, &WT2_);
    ct.add(jump_test + ".(" + ct.term(subterm1) + "*Test2_lambda)");
    ct.add(jump_test2 + ".(" + ct.term(subterm2) + "*Test_lambda)");
    ct.add("Test_lambda.(" + ct.term(subterm3) + "*Test2_lambda)");
    if (option == 2)
      ct.add(jump_test + ".(" + ct.term(K_UU_FRICT_V3) + "*" + jump_test2
             + ")");
    asm_contact_nonmatching_tangent(ct, Ku1l, Klu1, Ku2l, Klu2, Kll,
                                    Ku1u1, Ku2u2, Ku1u2, &Ku2u1);
  }

  template<typename VECT1>
  void asm_Alart_Curnier_contact_nonmatching_meshes_rhs // frictionless
  (VECT1 &Ru1, VECT1 &Ru2, VECT1 &Rl,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VECT1 &U1,
   const getfem::mesh_fem &mf_u2, const VECT1 &U2,
   const getfem::mesh_fem &mf_lambda, const VECT1 &lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    size_type subterm1;
    switch (option) {
    case 1 : subterm1 = RHS_U_V1; break;
    case 2 : subterm1 = RHS_U_V2; break;
    case 3 : subterm1 = RHS_U_V4; break;
    default : GMM_ASSERT1(false, "Incorrect option");
    }
    size_type subterm2 = (option == 3) ? RHS_L_V2 : RHS_L_V1;

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2));
    base_vector l_(gmm::vect_size(lambda));
    gmm::copy(U1, U1_); gmm::copy(U2, U2_); gmm::copy(lambda, l_);
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     &mf_lambda, &l_, true, 0, 0, r);
    ct.add(ct.term(subterm1) + "." + jump_test);
    ct.add(ct.term(subterm2) + "*Test_lambda");
    asm_contact_nonmatching_rhs(ct, Ru1, Ru2, &Rl);
  }

  template<typename VECT1>
  void asm_Alart_Curnier_contact_nonmatching_meshes_rhs // with friction
  (VECT1 &Ru1, VECT1 &Ru2, VECT1 &Rl,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VECT1 &U1,
   const getfem::mesh_fem &mf_u2, const VECT1 &U2,
   const getfem::mesh_fem &mf_lambda, const VECT1 &lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs,
   scalar_type r, scalar_type alpha,
   const VECT1 *WT1, const VECT1 *WT2,
   const mesh_region &rg, int option = 1) {

    size_type subterm1, subterm2;
    switch (option) {
    case 1 : subterm1 = RHS_U_FRICT_V1; subterm2 = RHS_L_FRICT_V1; break;
    case 2 : subterm1 = RHS_U_FRICT_V6; subterm2 = RHS_L_FRICT_V1; break;
    case 3 : subterm1 = RHS_U_FRICT_V4; subterm2 = RHS_L_FRICT_V2; break;
    case 4 : subterm1 = RHS_U_FRICT_V5; subterm2 = RHS_L_FRICT_V4; break;
    default : GMM_ASSERT1(false, "Incorrect option");
    }

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2));
    base_vector l_(gmm::vect_size(lambda)), f_(gmm::vect_size(*f_coeffs));
    base_vector WT1_, WT2_;
    gmm::copy(U1, U1_); gmm::copy(U2, U2_); gmm::copy(lambda, l_);
    gmm::copy(*f_coeffs, f_);
    if (WT1 && WT2) {
      gmm::resize(WT1_, gmm::vect_size(*WT1)); gmm::copy(*WT1, WT1_);
      gmm::resize(WT2_, gmm::vect_size(*WT2)); gmm::copy(*WT2, WT2_);
    }
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     &mf_lambda, &l_, false, pmf_coeff, &f_,
                                     r, alpha, &WT1_, &WT2_);
    ct.add(ct.term(subterm1) + "." + jump_test);
    ct.add(ct.term(subterm2) + ".Test_lambda");
    asm_contact_nonmatching_rhs(ct, Ru1, Ru2, &Rl);
  }

  struct integral_contact_nonmatching_meshes_brick : public virtual_brick {

    size_type rg1, rg2; // ids of mesh regions on mf_u1 and mf_u2 that are
                        // expected to come in contact.
    mutable getfem::pfem pfem_proj; // cached fem for the projection between nonmatching meshes
    bool contact_only;
    int option;

    // option = 1 : Alart-Curnier
    // option = 2 : symmetric Alart-Curnier (almost symmetric with friction)
    // option = 3 : New method
    // option = 4 : New method based on De-Saxce.

    virtual void asm_real_tangent_terms(const model &md, size_type /* ib */,
                                        const model::varnamelist &vl,
                                        const model::varnamelist &dl,
                                        const model::mimlist &mims,
                                        model::real_matlist &matl,
                                        model::real_veclist &vecl,
                                        model::real_veclist &,
                                        size_type region,
                                        build_version version) const {
      // Integration method
      GMM_ASSERT1(mims.size() == 1,
                  "Integral contact between nonmatching meshes bricks need a single mesh_im");
      const mesh_im &mim = *mims[0];

      // Variables : u1, u2, lambda
      //       the variable lambda should be scalar in the frictionless
      //       case and vector valued in the case with friction.
      GMM_ASSERT1(vl.size() == 3,
                  "Integral contact between nonmatching meshes bricks need three variables");
      const model_real_plain_vector &u1 = md.real_variable(vl[0]);
      const model_real_plain_vector &u2 = md.real_variable(vl[1]);
      const mesh_fem &mf_u1 = md.mesh_fem_of_variable(vl[0]);
      const mesh_fem &mf_u2 = md.mesh_fem_of_variable(vl[1]);
      const model_real_plain_vector &lambda = md.real_variable(vl[2]);
      const mesh_fem &mf_lambda = md.mesh_fem_of_variable(vl[2]);
      GMM_ASSERT1(mf_lambda.get_qdim() == (contact_only ? 1 : mf_u1.get_qdim()),
                  "The contact stress variable has not the right dimension");

      // Data : r, [friction_coeffs,] [alpha,] [WT1, WT2]
      //     alpha, WT1, WT2 are optional and equal to 1, 0 and 0 by default respectively.
      if (contact_only) {
        GMM_ASSERT1(dl.size() == 1,
                    "Wrong number of data for integral contact between nonmatching meshes "
                    << "brick, the number of data should be equal to 1 .");
      }
      else {
        GMM_ASSERT1(dl.size() >= 2 && dl.size() <= 5,
                    "Wrong number of data for integral contact between nonmatching meshes "
                    << "brick, it should be between 2 and 5 instead of "  << dl.size() << " .");
      }
      const model_real_plain_vector &vr = md.real_variable(dl[0]);
      GMM_ASSERT1(gmm::vect_size(vr) == 1, "Parameter r should be a scalar");

      const model_real_plain_vector *f_coeffs = 0, *WT1 = 0, *WT2 = 0;
      const mesh_fem *pmf_coeff = 0;
      scalar_type alpha = 1;
      if (!contact_only) {
        f_coeffs = &(md.real_variable(dl[1]));
        pmf_coeff = md.pmesh_fem_of_variable(dl[1]);

        size_type sl = gmm::vect_size(*f_coeffs);
        if (pmf_coeff) { sl *= pmf_coeff->get_qdim(); sl /= pmf_coeff->nb_dof(); }
        GMM_ASSERT1(sl == 1 || sl == 2 || sl ==3,
                    "the data corresponding to the friction coefficient "
                    "has not the right format");

        if (dl.size() >= 3) {
          alpha = md.real_variable(dl[2])[0];
          GMM_ASSERT1(gmm::vect_size(md.real_variable(dl[2])) == 1,
                      "Parameter alpha should be a scalar");
        }

        if (dl.size() >= 4) {
          if (dl[3].compare(vl[0]) != 0)
            WT1 = &(md.real_variable(dl[3]));
          else if (md.n_iter_of_variable(vl[0]) > 1)
            WT1 = &(md.real_variable(vl[0],1));
        }

        if (dl.size() >= 5) {
          if (dl[4].compare(vl[1]) != 0)
            WT2 = &(md.real_variable(dl[4]));
          else if (md.n_iter_of_variable(vl[1]) > 1)
            WT2 = &(md.real_variable(vl[1],1));
        }
      }

      // Matrix terms (T_u1l, T_lu1, T_u2l, T_lu2, T_ll, T_u1u1, T_u2u2, T_u1u2)
      GMM_ASSERT1(matl.size() == size_type(3 +                                // U1L, U2L, LL
                                           2 * !is_symmetric() +              // LU1, LU2
                                           3 * (option == 2) + // U1U1, U2U2, U1U2
                                           1 * (option == 2 && !is_symmetric())), // U2U1
                  "Wrong number of terms for "
                  "integral contact between nonmatching meshes brick");

      mesh_region rg(region);
      mf_u1.linked_mesh().intersect_with_mpi_region(rg);

      size_type N = mf_u1.linked_mesh().dim();

      // projection of the second mesh_fem onto the mesh of the first mesh_fem
      if (!pfem_proj)
        pfem_proj = new_projected_fem(mf_u2, mim, rg2, rg1);

      getfem::mesh_fem mf_u2_proj(mim.linked_mesh(), dim_type(N));
      mf_u2_proj.set_finite_element(mim.linked_mesh().convex_index(), pfem_proj);

      size_type nbdof1 = mf_u1.nb_dof();
      size_type nbdof_lambda = mf_lambda.nb_dof();
      size_type nbdof2 = mf_u2.nb_dof();
      size_type nbsub = mf_u2_proj.nb_basic_dof();

      std::vector<size_type> ind;
      mf_u2_proj.get_global_dof_index(ind);
      gmm::unsorted_sub_index SUBI(ind);

      gmm::csc_matrix<scalar_type> Esub(nbsub, nbdof2);
      if (mf_u2.is_reduced())
          gmm::copy(gmm::sub_matrix(mf_u2.extension_matrix(),
                                    SUBI, gmm::sub_interval(0, nbdof2)),
                    Esub);

      model_real_plain_vector u2_proj(nbsub);
      if (mf_u2.is_reduced())
        gmm::mult(Esub, u2, u2_proj);
      else
        gmm::copy(gmm::sub_vector(u2, SUBI), u2_proj);

      model_real_plain_vector WT2_proj(0);
      if (WT2) {
        gmm::resize(WT2_proj, nbsub);
        if (mf_u2.is_reduced())
          gmm::mult(Esub, *WT2, WT2_proj);
        else
          gmm::copy(gmm::sub_vector(*WT2, SUBI), WT2_proj);
      }

      size_type U1L = 0;
      size_type LU1 = is_symmetric() ? size_type(-1) : 1;
      size_type U2L = is_symmetric() ? 1 : 2;
      size_type LU2 = is_symmetric() ? size_type(-1) : 3;
      size_type LL = is_symmetric() ? 2 : 4;
      size_type U1U1 = (option != 2) ? size_type(-1) : (is_symmetric() ? 3 : 5);
      size_type U2U2 = (option != 2) ? size_type(-1) : (is_symmetric() ? 4 : 6);
      size_type U1U2 = (option != 2) ? size_type(-1) : (is_symmetric() ? 5 : 7);
      size_type U2U1 = (option != 2 || is_symmetric()) ? size_type(-1) : 8;

      if (version & model::BUILD_MATRIX) {
        GMM_TRACE2("Integral contact between nonmatching meshes "
                   "tangent term");
        for (size_type i = 0; i < matl.size(); i++) gmm::clear(matl[i]);

        model_real_sparse_matrix dummy_mat(0, 0);
        model_real_sparse_matrix &Klu1 = (LU1 == size_type(-1)) ? dummy_mat : matl[LU1];
        model_real_sparse_matrix &Ku1u1 = (U1U1 == size_type(-1)) ? dummy_mat : matl[U1U1];

        model_real_sparse_matrix Ku2l(nbsub, nbdof_lambda);
        model_real_sparse_matrix Klu2(nbdof_lambda, nbsub);
        model_real_sparse_matrix Ku2u2(nbsub, nbsub);
        model_real_sparse_matrix Ku1u2(nbdof1, nbsub);
        model_real_sparse_matrix Ku2u1(nbsub, nbdof1);

        if (contact_only)
          asm_Alart_Curnier_contact_nonmatching_meshes_tangent_matrix
            (matl[U1L], Klu1, Ku2l, Klu2, matl[LL], Ku1u1, Ku2u2, Ku1u2,
             mim, mf_u1, u1, mf_u2_proj, u2_proj, mf_lambda, lambda,
             vr[0], rg, option);
        else
          asm_Alart_Curnier_contact_nonmatching_meshes_tangent_matrix
            (matl[U1L], Klu1, Ku2l, Klu2, matl[LL], Ku1u1, Ku2u2, Ku1u2, Ku2u1,
             mim, mf_u1, u1, mf_u2_proj, u2_proj, mf_lambda, lambda,
             pmf_coeff, f_coeffs, vr[0], alpha, WT1, &WT2_proj, rg, option);

        if (mf_u2.is_reduced()) {
          gmm::mult(gmm::transposed(Esub), Ku2l, matl[U2L]);
          if (LU2 != size_type(-1)) gmm::mult(Klu2, Esub, matl[LU2]);
          if (U2U2 != size_type(-1)) {
            model_real_sparse_matrix tmp(nbsub, nbdof2);
            gmm::mult(Ku2u2, Esub, tmp);
            gmm::mult(gmm::transposed(Esub), tmp, matl[U2U2]);
          }
          if (U1U2 != size_type(-1)) gmm::mult(Ku1u2, Esub, matl[U1U2]);
          if (U2U1 != size_type(-1)) gmm::mult(gmm::transposed(Esub), Ku2u1, matl[U2U1]);
        }
        else {
          gmm::copy(Ku2l, gmm::sub_matrix(matl[U2L], SUBI, gmm::sub_interval(0, nbdof_lambda)));
          if (LU2 != size_type(-1))
            gmm::copy(Klu2, gmm::sub_matrix(matl[LU2], gmm::sub_interval(0, nbdof_lambda), SUBI));
          if (U2U2 != size_type(-1))
            gmm::copy(Ku2u2, gmm::sub_matrix(matl[U2U2], SUBI));
          if (U1U2 != size_type(-1))
            gmm::copy(Ku1u2, gmm::sub_matrix(matl[U1U2], gmm::sub_interval(0, nbdof1), SUBI));
          if (U2U1 != size_type(-1))
            gmm::copy(Ku2u1, gmm::sub_matrix(matl[U2U1], SUBI, gmm::sub_interval(0, nbdof1)));
        }
      }

      if (version & model::BUILD_RHS) {
        for (size_type i = 0; i < matl.size(); i++) gmm::clear(vecl[i]);

        model_real_plain_vector Ru2(nbsub);

        if (contact_only)
          asm_Alart_Curnier_contact_nonmatching_meshes_rhs
            (vecl[U1L], Ru2, vecl[LL], // u1, u2, lambda
             mim, mf_u1, u1, mf_u2_proj, u2_proj, mf_lambda, lambda,
             vr[0], rg, option);
        else
          asm_Alart_Curnier_contact_nonmatching_meshes_rhs
            (vecl[U1L], Ru2, vecl[LL], // u1, u2, lambda
             mim, mf_u1, u1, mf_u2_proj, u2_proj, mf_lambda, lambda,
             pmf_coeff, f_coeffs, vr[0], alpha, WT1, &WT2_proj, rg, option);

        if (mf_u2.is_reduced())
          gmm::mult(gmm::transposed(Esub), Ru2, vecl[U2L]);
        else
          gmm::copy(Ru2, gmm::sub_vector(vecl[U2L], SUBI));
      }
    }

    integral_contact_nonmatching_meshes_brick(size_type rg1_, size_type rg2_,
                                                bool contact_only_, int option_)
    : rg1(rg1_), rg2(rg2_), pfem_proj(0),
      contact_only(contact_only_), option(option_)
    {
      set_flags(contact_only
                ? "Integral contact between nonmatching meshes brick"
                : "Integral contact and friction between nonmatching "
                  "meshes brick",
                false /* is linear*/,
                (option==2) && contact_only /* is symmetric */,
                false /* is coercive */, true /* is real */,
                false /* is complex */);
    }

    ~integral_contact_nonmatching_meshes_brick()
    { if (pfem_proj) del_projected_fem(pfem_proj); }

  };


  //=========================================================================
  //  Add a frictionless contact condition between two bodies discretized
  //  with nonmatching meshes.
  //=========================================================================

  size_type add_integral_contact_between_nonmatching_meshes_brick
  (model &md, const mesh_im &mim, const std::string &varname_u1,
   const std::string &varname_u2, const std::string &multname_n,
   const std::string &dataname_r,
   size_type region1, size_type region2, int option) {

    pbrick pbr = std::make_shared<integral_contact_nonmatching_meshes_brick>
      (region1, region2, true /* contact_only */, option);

    model::termlist tl;

    switch (option) {
    case 1 : case 3 :
      tl.push_back(model::term_description(varname_u1, multname_n, false)); // U1L
      tl.push_back(model::term_description(multname_n, varname_u1, false)); // LU1
      tl.push_back(model::term_description(varname_u2, multname_n, false)); // U2L
      tl.push_back(model::term_description(multname_n, varname_u2, false)); // LU2
      tl.push_back(model::term_description(multname_n, multname_n, true));  // LL
      break;
    case 2 :
      tl.push_back(model::term_description(varname_u1, multname_n, true)); // U1L
      tl.push_back(model::term_description(varname_u2, multname_n, true)); // U2L
      tl.push_back(model::term_description(multname_n, multname_n, true)); // LL
      tl.push_back(model::term_description(varname_u1, varname_u1, true)); // U1U1
      tl.push_back(model::term_description(varname_u2, varname_u2, true)); // U2U2
      tl.push_back(model::term_description(varname_u1, varname_u2, true)); // U1U2
      break;
    default : GMM_ASSERT1(false,
                          "Incorrect option for integral contact brick");
    }

    model::varnamelist dl(1, dataname_r);

    model::varnamelist vl(1, varname_u1);
    vl.push_back(varname_u2);
    vl.push_back(multname_n);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region1);
  }


  //=========================================================================
  //  Add a contact condition with Coulomb friction between two bodies
  //  discretized with nonmatching meshes.
  //=========================================================================

  size_type add_integral_contact_between_nonmatching_meshes_brick
  (model &md, const mesh_im &mim, const std::string &varname_u1,
   const std::string &varname_u2, const std::string &multname,
   const std::string &dataname_r, const std::string &dataname_friction_coeffs,
   size_type region1, size_type region2, int option,
   const std::string &dataname_alpha,
   const std::string &dataname_wt1, const std::string &dataname_wt2) {

    pbrick pbr = std::make_shared<integral_contact_nonmatching_meshes_brick>
      (region1, region2, false /* contact_only */, option);

    model::termlist tl;

    switch (option) {
    case 1 : case 3 : case 4 :
      tl.push_back(model::term_description(varname_u1, multname, false));  // 0: U1L
      tl.push_back(model::term_description(multname, varname_u1, false));  // 1: LU1
      tl.push_back(model::term_description(varname_u2, multname, false));  // 2: U2L
      tl.push_back(model::term_description(multname, varname_u2, false));  // 3: LU2
      tl.push_back(model::term_description(multname, multname, true));     // 4: LL
      break;
    case 2 :
      tl.push_back(model::term_description(varname_u1, multname, false));  // 0: U1L
      tl.push_back(model::term_description(multname, varname_u1, false));  // 1: LU1
      tl.push_back(model::term_description(varname_u2, multname, false));  // 2: U2L
      tl.push_back(model::term_description(multname, varname_u2, false));  // 3: LU2
      tl.push_back(model::term_description(multname, multname, true));     // 4: LL
      tl.push_back(model::term_description(varname_u1, varname_u1, true)); // 5: U1U1
      tl.push_back(model::term_description(varname_u2, varname_u2, true)); // 6: U2U2
      // U1U2 and U2U1 are both given, so they are not symmetric terms
      // (otherwise they would be counted twice)
      tl.push_back(model::term_description(varname_u1, varname_u2, false)); // 7: U1U2
      tl.push_back(model::term_description(varname_u2, varname_u1, false)); // 8: U2U1
      break;
    default : GMM_ASSERT1(false,
                          "Incorrect option for integral contact brick");
    }

    model::varnamelist dl(1, dataname_r);   // 0 -> r
    dl.push_back(dataname_friction_coeffs); // 1 -> f_coeff,[tau_adh,tresca_lim]
    if (dataname_alpha.size()) {
      dl.push_back(dataname_alpha);         // 2 -> alpha
      if (dataname_wt1.size()) {
        dl.push_back(dataname_wt1);         // 3 -> WT1
        if (dataname_wt2.size()) {
          dl.push_back(dataname_wt2);       // 4 -> WT2
          // TODO: VT1, VT2, gamma
        }
      }
    }

    model::varnamelist vl(1, varname_u1);
    vl.push_back(varname_u2);
    vl.push_back(multname);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region1);
  }


  //=========================================================================
  //
  //  Integral penalized contact (with friction) between non-matching meshes.
  //
  //=========================================================================

  template<typename MAT, typename VECT1>
  void asm_penalized_contact_nonmatching_meshes_tangent_matrix // frictionless
  (MAT &Ku1u1, MAT &Ku2u2, MAT &Ku1u2,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VECT1 &U1,
   const getfem::mesh_fem &mf_u2, const VECT1 &U2,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   const scalar_type r, const mesh_region &rg, int option = 1) {

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2)), l_;
    gmm::copy(U1, U1_); gmm::copy(U2, U2_);
    if (lambda) { gmm::resize(l_, gmm::vect_size(*lambda)); gmm::copy(*lambda, l_); }
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     pmf_lambda, lambda ? &l_ : 0, true, 0, 0,
                                     r);
    ct.add(jump_test + ".(" + ct.term((option == 1) ? K_UU_V1 : K_UU_V2)
           + "*" + jump_test2 + ")");
    MAT dummy(0, 0);
    asm_contact_nonmatching_tangent(ct, dummy, dummy, dummy, dummy, dummy,
                                    Ku1u1, Ku2u2, Ku1u2, (MAT *)(0));
  }

  template<typename VECT1>
  void asm_penalized_contact_nonmatching_meshes_rhs // frictionless
  (VECT1 &Ru1, VECT1 &Ru2,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VECT1 &U1,
   const getfem::mesh_fem &mf_u2, const VECT1 &U2,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   scalar_type r, const mesh_region &rg, int option = 1) {

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2)), l_;
    gmm::copy(U1, U1_); gmm::copy(U2, U2_);
    if (lambda) { gmm::resize(l_, gmm::vect_size(*lambda)); gmm::copy(*lambda, l_); }
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     pmf_lambda, lambda ? &l_ : 0, true, 0, 0,
                                     r);
    ct.add(ct.term((option == 1) ? RHS_U_V5 : RHS_U_V2) + "." + jump_test);
    asm_contact_nonmatching_rhs(ct, Ru1, Ru2, (VECT1 *)(0));
  }


  template<typename MAT, typename VECT1>
  void asm_penalized_contact_nonmatching_meshes_tangent_matrix // with friction
  (MAT &Ku1u1, MAT &Ku2u2, MAT &Ku1u2, MAT &Ku2u1,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VECT1 &U1,
   const getfem::mesh_fem &mf_u2, const VECT1 &U2,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs, scalar_type r,
   scalar_type alpha, const VECT1 *WT1, const VECT1 *WT2,
   const mesh_region &rg, int option = 1) {

    size_type subterm = 0;
    switch (option) {
    case 1 : subterm =  K_UU_FRICT_V4; break;
    case 2 : subterm =  K_UU_FRICT_V3; break;
    case 3 : subterm =  K_UU_FRICT_V5; break;
    }

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2)), l_;
    base_vector f_(gmm::vect_size(*f_coeffs)), WT1_, WT2_;
    gmm::copy(U1, U1_); gmm::copy(U2, U2_); gmm::copy(*f_coeffs, f_);
    if (lambda) { gmm::resize(l_, gmm::vect_size(*lambda)); gmm::copy(*lambda, l_); }
    if (WT1 && WT2) {
      gmm::resize(WT1_, gmm::vect_size(*WT1)); gmm::copy(*WT1, WT1_);
      gmm::resize(WT2_, gmm::vect_size(*WT2)); gmm::copy(*WT2, WT2_);
    }
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     pmf_lambda, lambda ? &l_ : 0, false,
                                     pmf_coeff, &f_, r, alpha, &WT1_, &WT2_);
    ct.add(jump_test + ".(" + ct.term(subterm) + "*" + jump_test2 + ")");
    MAT dummy(0, 0);
    asm_contact_nonmatching_tangent(ct, dummy, dummy, dummy, dummy, dummy,
                                    Ku1u1, Ku2u2, Ku1u2, &Ku2u1);
  }


  template<typename VECT1>
  void asm_penalized_contact_nonmatching_meshes_rhs // with friction
  (VECT1 &Ru1, VECT1 &Ru2,
   const mesh_im &mim,
   const getfem::mesh_fem &mf_u1, const VECT1 &U1,
   const getfem::mesh_fem &mf_u2, const VECT1 &U2,
   const getfem::mesh_fem *pmf_lambda, const VECT1 *lambda,
   const getfem::mesh_fem *pmf_coeff, const VECT1 *f_coeffs, scalar_type r,
   scalar_type alpha, const VECT1 *WT1, const VECT1 *WT2,
   const mesh_region &rg, int option = 1) {

    size_type subterm = 0;
    switch (option) {
    case 1 : subterm =  RHS_U_FRICT_V7; break;
    case 2 : subterm =  RHS_U_FRICT_V6; break;
    case 3 : subterm =  RHS_U_FRICT_V8; break;
    }

    base_vector U1_(gmm::vect_size(U1)), U2_(gmm::vect_size(U2)), l_;
    base_vector f_(gmm::vect_size(*f_coeffs)), WT1_, WT2_;
    gmm::copy(U1, U1_); gmm::copy(U2, U2_); gmm::copy(*f_coeffs, f_);
    if (lambda) { gmm::resize(l_, gmm::vect_size(*lambda)); gmm::copy(*lambda, l_); }
    if (WT1 && WT2) {
      gmm::resize(WT1_, gmm::vect_size(*WT1)); gmm::copy(*WT1, WT1_);
      gmm::resize(WT2_, gmm::vect_size(*WT2)); gmm::copy(*WT2, WT2_);
    }
    ga_contact_nonmatching_meshes ct(mim, rg, mf_u1, U1_, mf_u2, U2_,
                                     pmf_lambda, lambda ? &l_ : 0, false,
                                     pmf_coeff, &f_, r, alpha, &WT1_, &WT2_);
    ct.add(ct.term(subterm) + "." + jump_test);
    asm_contact_nonmatching_rhs(ct, Ru1, Ru2, (VECT1 *)(0));
  }


  struct penalized_contact_nonmatching_meshes_brick : public virtual_brick {

    size_type rg1, rg2; // ids of mesh regions on mf_u1 and mf_u2 that are
                        // expected to come in contact.
    mutable getfem::pfem pfem_proj; // cached fem for the projection between nonmatching meshes
    bool contact_only;
    int option;

    virtual void asm_real_tangent_terms(const model &md, size_type /* ib */,
                                        const model::varnamelist &vl,
                                        const model::varnamelist &dl,
                                        const model::mimlist &mims,
                                        model::real_matlist &matl,
                                        model::real_veclist &vecl,
                                        model::real_veclist &,
                                        size_type region,
                                        build_version version) const {
      // Integration method
      GMM_ASSERT1(mims.size() == 1,
                  "Penalized contact between nonmatching meshes bricks need a single mesh_im");
      const mesh_im &mim = *mims[0];

      // Variables : u1, u2
      GMM_ASSERT1(vl.size() == 2,
                  "Penalized contact between nonmatching meshes bricks need two variables");
      const model_real_plain_vector &u1 = md.real_variable(vl[0]);
      const model_real_plain_vector &u2 = md.real_variable(vl[1]);
      const mesh_fem &mf_u1 = md.mesh_fem_of_variable(vl[0]);
      const mesh_fem &mf_u2 = md.mesh_fem_of_variable(vl[1]);

      size_type N = mf_u1.linked_mesh().dim();

      // Data : r, [lambda,] [friction_coeffs,] [alpha,] [WT1, WT2]
      size_type nb_data_1 = ((option == 1) ? 1 : 2) + (contact_only ? 0 : 1);
      size_type nb_data_2 = nb_data_1 + (contact_only ? 0 : 3);
      GMM_ASSERT1(dl.size() >= nb_data_1 && dl.size() <= nb_data_2,
                  "Wrong number of data for penalized contact between nonmatching meshes "
                  << "brick, " << dl.size() << " should be between "
                  << nb_data_1 << " and " << nb_data_2 << ".");

      size_type nd = 0;
      const model_real_plain_vector &vr = md.real_variable(dl[nd]);
      GMM_ASSERT1(gmm::vect_size(vr) == 1, "Parameter r should be a scalar");

      size_type sl;
      const model_real_plain_vector *lambda = 0;
      const mesh_fem *pmf_lambda = 0;
      if (option != 1) {
        nd++;
        lambda = &(md.real_variable(dl[nd]));
        pmf_lambda = md.pmesh_fem_of_variable(dl[nd]);
        sl = gmm::vect_size(*lambda) * pmf_lambda->get_qdim() / pmf_lambda->nb_dof();
        GMM_ASSERT1(sl == (contact_only ? 1 : N),
                    "the data corresponding to the contact stress "
                    "has not the right format");
      }

      const model_real_plain_vector *f_coeffs = 0;
      const mesh_fem *pmf_coeff = 0;
      scalar_type alpha = 1;
      const model_real_plain_vector *WT1 = 0;
      const model_real_plain_vector *WT2 = 0;
      if (!contact_only) {
        nd++;
        f_coeffs = &(md.real_variable(dl[nd]));
        pmf_coeff = md.pmesh_fem_of_variable(dl[nd]);
        sl = gmm::vect_size(*f_coeffs);
        if (pmf_coeff) { sl *= pmf_coeff->get_qdim(); sl /= pmf_coeff->nb_dof(); }
        GMM_ASSERT1(sl == 1 || sl == 2 || sl == 3,
                  "the data corresponding to the friction coefficient "
                  "has not the right format");

        if (dl.size() > nd+1) {
          nd++;
          alpha = md.real_variable(dl[nd])[0];
          GMM_ASSERT1(gmm::vect_size(md.real_variable(dl[nd])) == 1,
                      "Parameter alpha should be a scalar");
        }

        if (dl.size() > nd+1) {
          nd++;
          if (dl[nd].compare(vl[0]) != 0)
            WT1 = &(md.real_variable(dl[nd]));
          else if (md.n_iter_of_variable(vl[0]) > 1)
            WT1 = &(md.real_variable(vl[0],1));
        }

        if (dl.size() > nd+1) {
          nd++;
          if (dl[nd].compare(vl[1]) != 0)
            WT2 = &(md.real_variable(dl[nd]));
          else if (md.n_iter_of_variable(vl[1]) > 1)
            WT2 = &(md.real_variable(vl[1],1));
        }
      }

      GMM_ASSERT1(matl.size() == (contact_only ? 3 : 4),
                  "Wrong number of terms for penalized contact "
                  "between nonmatching meshes brick");

      mesh_region rg(region);
      mf_u1.linked_mesh().intersect_with_mpi_region(rg); // FIXME: mfu_2?

      // projection of the second mesh_fem onto the mesh of the first mesh_fem
      if (!pfem_proj)
        pfem_proj = new_projected_fem(mf_u2, mim, rg2, rg1);

      getfem::mesh_fem mf_u2_proj(mim.linked_mesh(), dim_type(N));
      mf_u2_proj.set_finite_element(mim.linked_mesh().convex_index(), pfem_proj);

      size_type nbdof1 = mf_u1.nb_dof();
      size_type nbdof2 = mf_u2.nb_dof();
      size_type nbsub = mf_u2_proj.nb_dof();

      std::vector<size_type> ind;
      mf_u2_proj.get_global_dof_index(ind);
      gmm::unsorted_sub_index SUBI(ind);

      gmm::csc_matrix<scalar_type> Esub(nbsub, nbdof2);
      if (mf_u2.is_reduced())
          gmm::copy(gmm::sub_matrix(mf_u2.extension_matrix(),
                                    SUBI, gmm::sub_interval(0, nbdof2)),
                    Esub);

      model_real_plain_vector u2_proj(nbsub);
      if (mf_u2.is_reduced())
        gmm::mult(Esub, u2, u2_proj);
      else
        gmm::copy(gmm::sub_vector(u2, SUBI), u2_proj);

      model_real_plain_vector WT2_proj(0);
      if (WT2) {
        gmm::resize(WT2_proj, nbsub);
        if (mf_u2.is_reduced())
          gmm::mult(Esub, *WT2, WT2_proj);
        else
          gmm::copy(gmm::sub_vector(*WT2, SUBI), WT2_proj);
      }

      if (version & model::BUILD_MATRIX) {
        GMM_TRACE2("Penalized contact between nonmatching meshes tangent term");
        gmm::clear(matl[0]);
        gmm::clear(matl[1]);
        gmm::clear(matl[2]);

        model_real_sparse_matrix Ku2u2(nbsub,nbsub);
        model_real_sparse_matrix Ku1u2(nbdof1,nbsub);

        if (contact_only) {
          asm_penalized_contact_nonmatching_meshes_tangent_matrix
            (matl[0], Ku2u2, Ku1u2, mim, mf_u1, u1, mf_u2_proj, u2_proj,
             pmf_lambda, lambda, vr[0], rg, option);
        }
        else {
          gmm::clear(matl[3]);
          model_real_sparse_matrix Ku2u1(nbsub,nbdof1);
          asm_penalized_contact_nonmatching_meshes_tangent_matrix
            (matl[0], Ku2u2, Ku1u2, Ku2u1, mim, mf_u1, u1, mf_u2_proj, u2_proj,
             pmf_lambda, lambda, pmf_coeff, f_coeffs, vr[0], alpha, WT1, &WT2_proj, rg, option);
          if (mf_u2.is_reduced())
            gmm::mult(gmm::transposed(Esub), Ku2u1, matl[3]);
          else
            gmm::copy(Ku2u1, gmm::sub_matrix(matl[3], SUBI, gmm::sub_interval(0, nbdof1)));
        }

        if (mf_u2.is_reduced()) {
          model_real_sparse_matrix tmp(nbsub, nbdof2);
          gmm::mult(Ku2u2, Esub, tmp);
          gmm::mult(gmm::transposed(Esub), tmp, matl[1]);
          gmm::mult(Ku1u2, Esub, matl[2]);
        }
        else {
          gmm::copy(Ku2u2, gmm::sub_matrix(matl[1], SUBI));
          gmm::copy(Ku1u2, gmm::sub_matrix(matl[2], gmm::sub_interval(0, nbdof1), SUBI));
        }
      }

      if (version & model::BUILD_RHS) {
        gmm::clear(vecl[0]);
        gmm::clear(vecl[1]);

        model_real_plain_vector Ru2(nbsub);

        if (contact_only)
          asm_penalized_contact_nonmatching_meshes_rhs
            (vecl[0], Ru2, mim, mf_u1, u1, mf_u2_proj, u2_proj, pmf_lambda, lambda,
             vr[0], rg, option);
        else
          asm_penalized_contact_nonmatching_meshes_rhs
            (vecl[0], Ru2, mim, mf_u1, u1, mf_u2_proj, u2_proj, pmf_lambda, lambda,
             pmf_coeff, f_coeffs, vr[0], alpha, WT1, &WT2_proj, rg, option);

        if (mf_u2.is_reduced())
          gmm::mult(gmm::transposed(Esub), Ru2, vecl[1]);
        else
          gmm::copy(Ru2, gmm::sub_vector(vecl[1], SUBI));
      }
    }

    penalized_contact_nonmatching_meshes_brick(size_type rg1_, size_type rg2_,
                                               bool contact_only_, int option_)
    : rg1(rg1_), rg2(rg2_), pfem_proj(0),
      contact_only(contact_only_), option(option_)
    {
      set_flags(contact_only
                ? "Integral penalized contact between nonmatching meshes brick"
                : "Integral penalized contact and friction between nonmatching "
                  "meshes brick",
                false /* is linear*/, contact_only /* is symmetric */,
                true /* is coercive */, true /* is real */,
                false /* is complex */);
    }

    ~penalized_contact_nonmatching_meshes_brick()
    { if (pfem_proj) del_projected_fem(pfem_proj); }

  };


  //=========================================================================
  //  Add a frictionless contact condition between two bodies discretized
  //  with nonmatching meshes.
  //=========================================================================

  size_type add_penalized_contact_between_nonmatching_meshes_brick
  (model &md, const mesh_im &mim, const std::string &varname_u1,
   const std::string &varname_u2, const std::string &dataname_r,
   size_type region1, size_type region2,
   int option, const std::string &dataname_n) {

    pbrick pbr = std::make_shared<penalized_contact_nonmatching_meshes_brick>
      (region1, region2, true /* contact_only */, option);
    model::termlist tl;
    tl.push_back(model::term_description(varname_u1, varname_u1, true));
    tl.push_back(model::term_description(varname_u2, varname_u2, true));
    tl.push_back(model::term_description(varname_u1, varname_u2, true));

    model::varnamelist dl(1, dataname_r);
    switch (option) {
    case 1: break;
    case 2: dl.push_back(dataname_n); break;
    default: GMM_ASSERT1(false, "Penalized contact brick : invalid option");
    }

    model::varnamelist vl(1, varname_u1);
    vl.push_back(varname_u2);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region1);
  }


  //=========================================================================
  //  Add a contact condition with friction between two bodies discretized
  //  with nonmatching meshes.
  //=========================================================================

  size_type add_penalized_contact_between_nonmatching_meshes_brick
  (model &md, const mesh_im &mim, const std::string &varname_u1,
   const std::string &varname_u2, const std::string &dataname_r,
   const std::string &dataname_friction_coeffs,
   size_type region1, size_type region2, int option,
   const std::string &dataname_lambda, const std::string &dataname_alpha,
   const std::string &dataname_wt1, const std::string &dataname_wt2) {

    pbrick pbr = std::make_shared<penalized_contact_nonmatching_meshes_brick>
      (region1, region2, false /* contact_only */, option);
    model::termlist tl;
    tl.push_back(model::term_description(varname_u1, varname_u1, true)); // 0: U1U1
    tl.push_back(model::term_description(varname_u2, varname_u2, true)); // 1: U2U2
    // U1U2 and U2U1 are both given, so they are not symmetric terms
    // (otherwise they would be counted twice)
    tl.push_back(model::term_description(varname_u1, varname_u2, false)); // 2: U1U2
    tl.push_back(model::term_description(varname_u2, varname_u1, false)); // 3: U2U1

    model::varnamelist dl(1, dataname_r);
    switch (option) {
    case 1: break;
    case 2: case 3: dl.push_back(dataname_lambda); break;
    default: GMM_ASSERT1(false, "Penalized contact brick : invalid option");
    }
    dl.push_back(dataname_friction_coeffs);
    if (dataname_alpha.size() > 0) {
      dl.push_back(dataname_alpha);
      if (dataname_wt1.size() > 0) {
        dl.push_back(dataname_wt1);
        if (dataname_wt2.size() > 0)
          dl.push_back(dataname_wt2);
      }
    }

    model::varnamelist vl(1, varname_u1);
    vl.push_back(varname_u2);

    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region1);
  }


  // Computation of contact area and contact forces
  void compute_integral_contact_area_and_force
  (model &md, size_type indbrick, scalar_type &area,
   model_real_plain_vector &F) {

    pbrick pbr = md.brick_pointer(indbrick);
    const model::mimlist &ml = md.mimlist_of_brick(indbrick);
    const model::varnamelist &vl = md.varnamelist_of_brick(indbrick);
    const model::varnamelist &dl = md.datanamelist_of_brick(indbrick);
    size_type reg = md.region_of_brick(indbrick);

    GMM_ASSERT1(ml.size() == 1, "Wrong size");

    if (pbr->brick_name() == "Integral contact with rigid obstacle brick" ||
        pbr->brick_name() == "Integral contact and friction with rigid obstacle brick") {
      integral_contact_rigid_obstacle_brick *p
        = dynamic_cast<integral_contact_rigid_obstacle_brick *>
         (const_cast<virtual_brick *>(pbr.get()));
      GMM_ASSERT1(p, "Wrong type of brick");

      GMM_ASSERT1(vl.size() >= 2, "Wrong size");
      const model_real_plain_vector &u = md.real_variable(vl[0]);
      const mesh_fem &mf_u = md.mesh_fem_of_variable(vl[0]);
      const model_real_plain_vector &lambda = md.real_variable(vl[1]);
      const mesh_fem &mf_lambda = md.mesh_fem_of_variable(vl[1]);
      GMM_ASSERT1(dl.size() >= 1, "Wrong size");
      const model_real_plain_vector &obs = md.real_variable(dl[0]);
      const mesh_fem &mf_obs = md.mesh_fem_of_variable(dl[0]);

      //FIXME: use an adapted integration method
      area = asm_level_set_contact_area(*ml[0], mf_u, u, mf_obs, obs, reg, -1e-3,
                                        &mf_lambda, &lambda, 1e-1);

      gmm::resize(F, mf_u.nb_dof());
      asm_level_set_normal_source_term
        (F, *ml[0], mf_u, mf_obs, obs, mf_lambda, lambda, reg);
    }
    else if (pbr->brick_name() == "Integral penalized contact with rigid obstacle brick" ||
             pbr->brick_name() == "Integral penalized contact and friction with rigid "
                                  "obstacle brick") {
      penalized_contact_rigid_obstacle_brick *p
        = dynamic_cast<penalized_contact_rigid_obstacle_brick *>
         (const_cast<virtual_brick *>(pbr.get()));
      GMM_ASSERT1(p, "Wrong type of brick");
      GMM_ASSERT1(false, "Not implemented yet");
    }
    else if (pbr->brick_name() == "Integral contact between nonmatching meshes brick" ||
             pbr->brick_name() == "Integral contact and friction between nonmatching "
                                  "meshes brick") {
      integral_contact_nonmatching_meshes_brick *p
        = dynamic_cast<integral_contact_nonmatching_meshes_brick *>
         (const_cast<virtual_brick *>(pbr.get()));
      GMM_ASSERT1(p, "Wrong type of brick");

      GMM_ASSERT1(vl.size() == 3, "Wrong size");
      const model_real_plain_vector &u1 = md.real_variable(vl[0]);
      const model_real_plain_vector &u2 = md.real_variable(vl[1]);
      const mesh_fem &mf_u1 = md.mesh_fem_of_variable(vl[0]);
      const mesh_fem &mf_u2 = md.mesh_fem_of_variable(vl[1]);
      const model_real_plain_vector &lambda = md.real_variable(vl[2]);
      const mesh_fem &mf_lambda = md.mesh_fem_of_variable(vl[2]);

      getfem::pfem pfem_proj = new_projected_fem(mf_u2, *ml[0], p->rg2, p->rg1);
      getfem::mesh_fem mf_u2_proj(mf_u1.linked_mesh(), mf_u1.linked_mesh().dim());
      mf_u2_proj.set_finite_element(mf_u1.linked_mesh().convex_index(), pfem_proj);

      std::vector<size_type> ind;
      mf_u2_proj.get_global_dof_index(ind);
      gmm::unsorted_sub_index SUBI(ind);

      size_type nbdof2 = mf_u2.nb_dof();
      size_type nbsub = mf_u2_proj.nb_basic_dof();
      model_real_plain_vector u2_proj(nbsub);

      if (mf_u2.is_reduced()) {
        gmm::csc_matrix<scalar_type> Esub(nbsub, nbdof2);
        gmm::copy(gmm::sub_matrix(mf_u2.extension_matrix(),
                                  SUBI, gmm::sub_interval(0, nbdof2)),
                  Esub);
        gmm::mult(Esub, u2, u2_proj);
      }
      else
        gmm::copy(gmm::sub_vector(u2, SUBI), u2_proj);

      //FIXME: use an adapted integration method
      area = asm_nonmatching_meshes_contact_area
             (*ml[0], mf_u1, u1, mf_u2_proj, u2_proj, reg, -1e-3,
              &mf_lambda, &lambda, 1e-1);

      gmm::resize(F, mf_u1.nb_dof());
      asm_nonmatching_meshes_normal_source_term
        (F, *ml[0], mf_u1, mf_u2_proj, mf_lambda, lambda, reg);

      del_projected_fem(pfem_proj);
    }
    else if (pbr->brick_name() == "Integral penalized contact between nonmatching meshes brick" ||
             pbr->brick_name() == "Integral penalized contact and friction between nonmatching "
                                  "meshes brick") {
      penalized_contact_nonmatching_meshes_brick *p
        = dynamic_cast<penalized_contact_nonmatching_meshes_brick *>
         (const_cast<virtual_brick *>(pbr.get()));
      GMM_ASSERT1(p, "Wrong type of brick");
      GMM_ASSERT1(false, "Not implemented yet");
    }

  }

  //=========================================================================
  //
  //  Contact condition with a rigid obstacle : generic Nitsche's method
  //
  //=========================================================================

  size_type add_Nitsche_contact_with_rigid_obstacle_brick
  (model &md, const mesh_im &mim, const std::string &varname_u,
   const std::string &Neumannterm,
   const std::string &obs, const std::string &dataname_gamma0,
   scalar_type theta_,
   std::string dataname_friction_coeff,
   const std::string &dataname_alpha,
   const std::string &dataname_wt,
   size_type region) {
    
    std::string theta = std::to_string(theta_);
    ga_workspace workspace(md, ga_workspace::inherit::ALL); // reenables vars
    size_type order = workspace.add_expression(Neumannterm, mim, region, 1);
    GMM_ASSERT1(order == 0, "Wrong expression of the Neumann term");
    // model::varnamelist vl, vl_test1, vl_test2, dl;
    // bool is_lin = workspace.used_variables(vl, vl_test1, vl_test2, dl, 1);

    std::string gamma = "(("+dataname_gamma0+")/element_size)";
    std::string thetagamma = "("+theta+"/"+gamma+")";
    std::string contact_normal = "(-Normalized(Grad_"+obs+"))";
    std::string gap = "("+obs+"-"+varname_u+"."+contact_normal+")";
    std::string Vs = "("+varname_u +
      (dataname_wt.size() ? "-("+dataname_wt+"))" : ")");
    if (dataname_alpha.size()) Vs = "(("+dataname_alpha+")*"+Vs;
    if (dataname_friction_coeff.size() == 0)
      dataname_friction_coeff = std::string("0"); 

    std::string expr = "Coulomb_friction_coupled_projection("+Neumannterm
      +", "+contact_normal+", "+Vs+", "+gap+", "+dataname_friction_coeff
      +","+gamma+").(";

    if (theta_ != scalar_type(0)) {
      std::string derivative_Neumann=workspace.extract_order1_term(varname_u);
      expr = "-"+thetagamma+"*("+Neumannterm+").("+derivative_Neumann
        +") + "+expr+thetagamma+"*("+derivative_Neumann+")";
    }
    expr += "-Test_"+varname_u+")";

    return add_nonlinear_term
      (md, mim, expr, region, false, false,
       "Nitsche contact with rigid obstacle");
  }

#ifdef EXPERIMENTAL_PURPOSE_ONLY

  //=========================================================================
  //
  //  Contact condition with a rigid obstacle : generic Nitsche's method
  //  Experimental for midpoint scheme
  //
  //=========================================================================


  size_type add_Nitsche_contact_with_rigid_obstacle_brick_modified_midpoint
  (model &md, const mesh_im &mim, const std::string &varname_u,
   const std::string &Neumannterm,
   const std::string &Neumannterm_wt,
   const std::string &obs, const std::string &dataname_gamma0,
   scalar_type theta_,
   std::string dataname_friction_coeff,
   const std::string &/* dataname_alpha*/,
   const std::string &dataname_wt,
   size_type region) {
    
    std::string theta = std::to_string(theta_);
    ga_workspace workspace(md, ga_workspace::inherit::ALL);
    size_type order = workspace.add_expression(Neumannterm, mim, region, 1);
    GMM_ASSERT1(order == 0, "Wrong expression of the Neumann term");

    std::string gamma = "((1/("+dataname_gamma0+"))*element_size)";
    std::string thetagamma = "("+theta+"*"+gamma+")";
    std::string contact_normal = "(-Normalized(Grad_"+obs+"))";
    std::string gap = "("+obs+"-"+varname_u+"."+contact_normal+")";
    std::string gap_wt = "("+obs+"-"+dataname_wt+"."+contact_normal+")";
    std::string Vs = "("+varname_u +
      (dataname_wt.size() ? "-("+dataname_wt+"))" : ")");
    std::string Vs_wt = Vs; // To be adapted ...
    if (dataname_friction_coeff.size() == 0)
      dataname_friction_coeff = std::string("0");

    std::string Pg_wt = "(-"+gamma+"*("+Neumannterm_wt+")."+contact_normal+
      " - "+gap_wt+")";

    std::string expr
      ="((Heaviside("+Pg_wt+")*Coulomb_friction_coupled_projection("
      +Neumannterm+", "+contact_normal+", "+Vs+", "+gap+", "
      +dataname_friction_coeff+",1/"+gamma+"))+"
      +"((1-Heaviside("+Pg_wt+"))*(Coulomb_friction_coupled_projection("
      +Neumannterm_wt+", "+contact_normal+", "+Vs_wt+", "+gap_wt+", "
      +dataname_friction_coeff+",1/"+gamma+")*0.5+"
      "Coulomb_friction_coupled_projection(2*("
      +Neumannterm+")-("+Neumannterm_wt+"), "+contact_normal
      +", 2*"+Vs+"-"+Vs_wt+", 2*"+gap+"-"+gap_wt+", "
      +dataname_friction_coeff+",1/"+gamma+")*0.5))).(";

    if (theta_ != scalar_type(0)) {
      std::string derivative_Neumann=workspace.extract_order1_term(varname_u);
      expr = "-"+thetagamma+"*("+Neumannterm+").("+derivative_Neumann
        +") + "+expr+thetagamma+"*("+derivative_Neumann+")";
    }
    expr += "-Test_"+varname_u+")";

    return add_nonlinear_term
      (md, mim, expr, region, false, false,
       "Nitsche contact with rigid obstacle");
  }


#endif


}  /* end of namespace getfem.                                             */
