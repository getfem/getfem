/*===========================================================================

 Copyright (C) 2013-2026 Yves Renard, Konstantinos Poulios.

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
#include "getfem/getfem_contact_and_friction_large_sliding.h"
#include "getfem/getfem_assembling.h"
#include "gmm/gmm_condition_number.h"

namespace getfem {


  //=========================================================================
  // Augmented friction law
  //=========================================================================


#define FRICTION_LAW 1


#if FRICTION_LAW == 1 // Complete law with friction

  template <typename VEC, typename VEC2, typename VECR>
  void aug_friction(const VEC &lambda, scalar_type g, const VEC &Vs,
                    const VEC &n, scalar_type r, const VEC2 &f, VECR &F) {
    scalar_type nn = gmm::vect_norm2(n);
    scalar_type lambdan = gmm::vect_sp(lambda, n)/nn;
    scalar_type lambdan_aug = gmm::neg(lambdan + r * g);
    size_type i = gmm::vect_size(f);
    scalar_type tau = ((i >= 3) ? f[2] : scalar_type(0)) + f[0]*lambdan_aug;
    if (i >= 2) tau = std::min(tau, f[1]);

    if (tau > scalar_type(0)) {
      gmm::add(lambda, gmm::scaled(Vs, -r), F);
      scalar_type mu = gmm::vect_sp(F, n)/nn;
      gmm::add(gmm::scaled(n, -mu/nn), F);
      scalar_type norm = gmm::vect_norm2(F);
      if (norm > tau) gmm::scale(F, tau / norm);
    } else { gmm::clear(F); }

    gmm::add(gmm::scaled(n, -lambdan_aug/nn), F);
  }

  template <typename VEC, typename VEC2, typename VECR, typename MAT>
  void aug_friction_grad(const VEC &lambda, scalar_type g, const VEC &Vs,
                         const VEC &n, scalar_type r, const VEC2 &f, VECR &F,
                         MAT &dlambda, VECR &dg, MAT &dn, MAT &dVs) {
    size_type N = gmm::vect_size(lambda);
    scalar_type nn = gmm::vect_norm2(n);
    scalar_type lambdan = gmm::vect_sp(lambda, n)/nn;
    scalar_type lambdan_aug = gmm::neg(lambdan + r * g);
    size_type i = gmm::vect_size(f);
    scalar_type tau = ((i >= 3) ? f[2] : scalar_type(0)) + f[0]*lambdan_aug;
    if (i >= 2) tau = std::min(tau, f[1]);
    scalar_type norm(0);

    if (tau > scalar_type(0)) {
      gmm::add(lambda, gmm::scaled(Vs, -r), F);
      scalar_type mu = gmm::vect_sp(F, n)/nn;
      gmm::add(gmm::scaled(n, -mu/nn), F);
      norm = gmm::vect_norm2(F);
      gmm::copy(gmm::identity_matrix(), dn);
      gmm::scale(dn, -mu/nn);
      gmm::rank_one_update(dn, gmm::scaled(n, mu/(nn*nn*nn)), n);
      gmm::rank_one_update(dn, gmm::scaled(n, scalar_type(-1)/(nn*nn)), F);
      gmm::copy(gmm::identity_matrix(), dVs);
      gmm::rank_one_update(dVs, n, gmm::scaled(n, scalar_type(-1)/(nn*nn)));

      if (norm > tau) {
        gmm::rank_one_update(dVs, F,
                             gmm::scaled(F, scalar_type(-1)/(norm*norm)));
        gmm::scale(dVs, tau / norm);
        gmm::copy(gmm::scaled(F, scalar_type(1)/norm), dg);
        gmm::rank_one_update(dn, gmm::scaled(F, mu/(norm*norm*nn)), F);
        gmm::scale(dn, tau / norm);
        gmm::scale(F, tau / norm);
      } else gmm::clear(dg);

    } else { gmm::clear(dg); gmm::clear(dVs); gmm::clear(F); gmm::clear(dn); }
    // At this stage, F = P_{B_T}, dVs = d_v P_{B_T}, dn = d_n P_{B_T}
    // and dg = d_tau P_{B_T}.

    gmm::copy(dVs, dlambda);
    if (norm > tau && ((i <= 1) || tau < f[1]) && ((i <= 2) || tau > f[2])) {
      gmm::rank_one_update(dn, dg, gmm::scaled(lambda, -f[0]/nn));
      gmm::rank_one_update(dn, dg, gmm::scaled(n, f[0]*lambdan/(nn*nn)));
      gmm::rank_one_update(dlambda, dg, gmm::scaled(n, -f[0]/nn));
      gmm::scale(dg, -f[0]*r);
    } else gmm::clear(dg);
    if (lambdan_aug > scalar_type(0)) {
      gmm::add(gmm::scaled(n, r/nn), dg);
      gmm::rank_one_update(dlambda, n, gmm::scaled(n, scalar_type(1)/(nn*nn)));
      gmm::rank_one_update(dn, gmm::scaled(n, scalar_type(1)/(nn*nn)), lambda);
      gmm::rank_one_update(dn,
                           gmm::scaled(n,(lambdan_aug-lambdan)/(nn*nn*nn)), n);
      for (size_type j = 0; j < N; ++j) dn(j,j) -= lambdan_aug/nn;
    }
    gmm::add(gmm::scaled(n, -lambdan_aug/nn), F);

    gmm::scale(dVs, -r);
  }

#elif FRICTION_LAW == 2 // Contact only

  template <typename VEC, typename VEC2, typename VECR>
  void aug_friction(const VEC &lambda, scalar_type g, const VEC &,
                    const VEC &n, scalar_type r, const VEC2 &, VECR &F) {
    scalar_type nn = gmm::vect_norm2(n);
    scalar_type lambdan = gmm::vect_sp(lambda, n)/nn;
    scalar_type lambdan_aug = gmm::neg(lambdan + r * g);
    gmm::copy(gmm::scaled(n, -lambdan_aug/nn), F);
  }

  template <typename VEC, typename VEC2, typename VECR, typename MAT>
  void aug_friction_grad(const VEC &lambda, scalar_type g, const VEC &,
                         const VEC &n, scalar_type r, const VEC2 &, VECR &F,
                         MAT &dlambda, VECR &dg, MAT &dn, MAT &dVs) {
    size_type N = gmm::vect_size(lambda);
    scalar_type nn = gmm::vect_norm2(n);
    scalar_type lambdan = gmm::vect_sp(lambda, n)/nn;
    scalar_type lambdan_aug = gmm::neg(lambdan + r * g);

    gmm::clear(dg); gmm::clear(dVs); gmm::clear(F);
    gmm::clear(dn); gmm::clear(dlambda);
    // At this stage, F = P_{B_T}, dVs = d_v P_{B_T}, dn = d_n P_{B_T}
    // and dg = d_tau P_{B_T}.

    if (lambdan_aug > scalar_type(0)) {
      gmm::add(gmm::scaled(n, r/nn), dg);
      gmm::rank_one_update(dlambda, n, gmm::scaled(n, scalar_type(1)/(nn*nn)));
      gmm::rank_one_update(dn, gmm::scaled(n, scalar_type(1)/(nn*nn)), lambda);
      gmm::rank_one_update(dn,
                           gmm::scaled(n,(lambdan_aug-lambdan)/(nn*nn*nn)), n);
      for (size_type j = 0; j < N; ++j) dn(j,j) -= lambdan_aug/nn;
    }
    gmm::add(gmm::scaled(n, -lambdan_aug/nn), F);

    gmm::scale(dVs, -r);
  }



#elif FRICTION_LAW == 3 // Dummy law for test

  template <typename VEC, typename VEC2, typename VECR>
  void aug_friction(const VEC &lambda, scalar_type g, const VEC &Vs,
                    const VEC &n, scalar_type r, const VEC2 &f, VECR &F) {
    gmm::copy(gmm::scaled(lambda, g*r*f[0]), F); // dummy
    gmm::copy(gmm::scaled(Vs, g*r*f[0]), F);     // dummy

    gmm::copy(n, F);
  }

  template <typename VEC, typename VEC2, typename VECR, typename MAT>
  void aug_friction_grad(const VEC &lambda, scalar_type g, const VEC &Vs,
                         const VEC &n, scalar_type r, const VEC2 &f, VECR &F,
                         MAT &dlambda, VECR &dg, MAT &dn, MAT &dVs) {
    gmm::copy(gmm::scaled(lambda, g*r*f[0]), F); // dummy
    gmm::copy(gmm::scaled(Vs, g*r*f[0]), F);     // dummy

    gmm::copy(n, F);
    gmm::clear(dlambda);
    gmm::clear(dg);
    gmm::clear(dVs);
    gmm::copy(gmm::identity_matrix(), dn);
  }

#elif FRICTION_LAW == 4 // Dummy law for test

  template <typename VEC, typename VEC2, typename VECR>
  void aug_friction(const VEC &lambda, scalar_type g, const VEC &Vs,
                    const VEC &n, scalar_type r, const VEC2 &f, VECR &F) {
    gmm::copy(gmm::scaled(lambda, g*r*f[0]*n[0]*Vs[0]), F); // dummy
    gmm::copy(lambda, F);
  }

  template <typename VEC, typename VEC2, typename VECR, typename MAT>
  void aug_friction_grad(const VEC &lambda, scalar_type g, const VEC &Vs,
                         const VEC &n, scalar_type r, const VEC2 &f, VECR &F,
                         MAT &dlambda, VECR &dg, MAT &dn, MAT &dVs) {
    gmm::copy(gmm::scaled(lambda, g*r*f[0]*n[0]*Vs[0]), F); // dummy
    gmm::clear(dn);
    gmm::clear(dg);
    gmm::clear(dVs);
    gmm::copy(lambda, F);
    gmm::copy(gmm::identity_matrix(), dlambda);
  }

#elif FRICTION_LAW == 5 // Dummy law for test

  template <typename VEC, typename VEC2, typename VECR>
  void aug_friction(const VEC &lambda, scalar_type g, const VEC &Vs,
                    const VEC &n, scalar_type r, const VEC2 &f, VECR &F) {
    gmm::copy(gmm::scaled(lambda, g*r*f[0]*n[0]*Vs[0]), F); // dummy
    gmm::clear(F); F[0] = g;
  }

  template <typename VEC, typename VEC2, typename VECR, typename MAT>
  void aug_friction_grad(const VEC &lambda, scalar_type g, const VEC &Vs,
                         const VEC &n, scalar_type r, const VEC2 &f, VECR &F,
                         MAT &dlambda, VECR &dg, MAT &dn, MAT &dVs) {
    gmm::copy(gmm::scaled(lambda, g*r*f[0]*n[0]*Vs[0]), F); // dummy
    gmm::clear(dlambda);
    gmm::clear(dn);
    gmm::clear(dg);
    gmm::clear(dVs);
    gmm::clear(F); F[0] = g;
    dg[0] = 1.;
  }

#endif


  //=========================================================================
  //
  //  Large sliding brick. Work in progress
  //
  //=========================================================================

  // For the moment, with raytrace detection and integral unsymmetric
  // Alart-Curnier augmented Lagrangian


  struct integral_large_sliding_contact_brick : public virtual_brick {

    multi_contact_frame &mcf;
    bool with_friction;


    virtual void asm_real_tangent_terms(const model &md, size_type /* ib */,
                                        const model::varnamelist &vl,
                                        const model::varnamelist &dl,
                                        const model::mimlist &mims,
                                        model::real_matlist &matl,
                                        model::real_veclist &vecl,
                                        model::real_veclist &,
                                        size_type region,
                                        build_version version) const;

    integral_large_sliding_contact_brick(multi_contact_frame &mcff,
                                         bool with_fric)
      : mcf(mcff), with_friction(with_fric) {
      set_flags("Integral large sliding contact brick",
                false /* is linear*/, false /* is symmetric */,
                false /* is coercive */, true /* is real */,
                false /* is complex */);
    }

  };


  struct gauss_point_precomp {
    size_type N;
    fem_precomp_pool fppool;
    const multi_contact_frame &mcf;
    const model &md;
    const multi_contact_frame::contact_pair *cp;

    const base_node &x(void) const { return cp->slave_point; }
    const base_node &nx(void) const { return cp->slave_n; }
    const base_node &y(void) const { return cp->master_point; }
    const base_node &y_ref(void) const { return cp->master_point_ref; }
    const base_node &ny(void) const { return cp->master_n; }
    scalar_type g(void) const { return cp->signed_dist; }

    base_matrix I_nxnx_;
    bool I_nxnx_computed;
    const base_matrix &I_nxnx(void) {
      if (!I_nxnx_computed) {
        gmm::copy(gmm::identity_matrix(), I_nxnx_);
        gmm::rank_one_update(I_nxnx_, nx(), gmm::scaled(nx(),scalar_type(-1)));
        I_nxnx_computed = true;
      }
      return I_nxnx_;
    }

    base_matrix I_nyny_;
    bool I_nyny_computed;
    const base_matrix &I_nyny(void) {
      if (!I_nyny_computed) {
        gmm::copy(gmm::identity_matrix(), I_nyny_);
        gmm::rank_one_update(I_nyny_, ny(), gmm::scaled(ny(),scalar_type(-1)));
        I_nyny_computed = true;
      }
      return I_nyny_;
    }

    base_matrix I_nxny_;
    bool I_nxny_computed;
    const base_matrix &I_nxny(void) {
      if (!I_nxny_computed) {
        gmm::copy(gmm::identity_matrix(), I_nxny_);
        gmm::rank_one_update(I_nxny_, nx(),
                             gmm::scaled(ny(),scalar_type(-1)/nxny));
        I_nxny_computed = true;
      }
      return I_nxny_;
    }

    scalar_type nxny;
    scalar_type nxdotny(void) const { return nxny; }

    bool isrigid_;
    bool isrigid(void) { return isrigid_; }

    base_tensor base_ux, base_uy, base_lx, base_ly;
    base_matrix vbase_ux_, vbase_uy_, vbase_lx_, vbase_ly_;
    bool vbase_ux_init, vbase_uy_init, vbase_lx_init, vbase_ly_init;
    base_tensor grad_base_ux, grad_base_uy, vgrad_base_ux_, vgrad_base_uy_;
    bool vgrad_base_ux_init, vgrad_base_uy_init;
    bool have_lx, have_ly;

    fem_interpolation_context ctx_ux_, ctx_uy_, ctx_lx_, ctx_ly_;
    bool ctx_ux_init, ctx_uy_init, ctx_lx_init, ctx_ly_init;
    base_matrix Gx, Gy;
    const mesh_fem *mf_ux_, *mf_uy_, *mf_lx_, *mf_ly_;
    gmm::sub_interval I_ux_, I_uy_, I_lx_, I_ly_;
    pfem pf_ux, pf_uy, pf_lx, pf_ly;
    size_type ndof_ux_, qdim_ux, ndof_uy_, qdim_uy, ndof_lx_, qdim_lx;
    size_type ndof_ly_, qdim_ly, cvx_, cvy_, ibx, iby;
    short_type fx, fy;
    bgeot::pgeometric_trans pgtx, pgty;
    const mesh_im *mim;
    pintegration_method pim;
    scalar_type weight_;

    scalar_type weight(void) { return weight_; }

    const mesh &meshx(void) const { return mf_ux_->linked_mesh(); }
    const mesh &meshy(void) const { return mf_uy_->linked_mesh(); }
    const mesh_fem *mf_ux(void) const { return mf_ux_; }
    const mesh_fem *mf_uy(void) const { return mf_uy_; }
    const mesh_fem *mf_lx(void) const { return mf_lx_; }
    const mesh_fem *mf_ly(void) const { return mf_ly_; }
    size_type ndof_ux(void) const { return ndof_ux_; }
    size_type ndof_uy(void) const { return ndof_uy_; }
    size_type ndof_lx(void) const { return ndof_lx_; }
    size_type ndof_ly(void) const { return ndof_ly_; }
    size_type cvx(void) const { return cvx_; }
    size_type cvy(void) const { return cvy_; }
    const gmm::sub_interval I_ux(void) const { return I_ux_; }
    const gmm::sub_interval I_uy(void) const { return I_uy_; }
    const gmm::sub_interval I_lx(void) const { return I_lx_; }
    const gmm::sub_interval I_ly(void) const { return I_ly_; }


    fem_interpolation_context &ctx_ux(void) {
      if (!ctx_ux_init) {
        bgeot::vectors_to_base_matrix(Gx, meshx().points_of_convex(cvx_));
        pfem_precomp pfp_ux
          = fppool(pf_ux, pim->approx_method()->pintegration_points());
        ctx_ux_ = fem_interpolation_context(pgtx, pfp_ux, cp->slave_ind_pt,
                                            Gx, cvx_, fx);
        ctx_ux_init = true;
      }
      return ctx_ux_;
    }

    fem_interpolation_context &ctx_lx(void) {
      GMM_ASSERT1(have_lx, "No multiplier defined on the slave surface");
      if (!ctx_lx_init) {
        pfem_precomp pfp_lx
          = fppool(pf_lx, pim->approx_method()->pintegration_points());
        ctx_lx_ = fem_interpolation_context(pgtx, pfp_lx, cp->slave_ind_pt,
                                            ctx_ux().G(), cvx_, fx);
        ctx_lx_init = true;
      }
      return ctx_lx_;
    }

    fem_interpolation_context &ctx_uy(void) {
      GMM_ASSERT1(!isrigid(), "Rigid obstacle master node: no fem defined");
      if (!ctx_uy_init) {
        bgeot::vectors_to_base_matrix(Gy, meshy().points_of_convex(cvy_));
        ctx_uy_ = fem_interpolation_context(pgty, pf_uy, y_ref(), Gy, cvy_, fy);
        ctx_uy_init = true;
      }
      return ctx_uy_;
    }

    fem_interpolation_context &ctx_ly(void) {
      GMM_ASSERT1(have_ly, "No multiplier defined on the master surface");
      if (!ctx_ly_init) {
        ctx_ly_ = fem_interpolation_context(pgty, pf_ly, y_ref(),
                                            ctx_uy().G(), cvy_, fy);
        ctx_ly_init = true;
      }
      return ctx_ly_;
    }

    const base_matrix &vbase_ux(void) {
      if (!vbase_ux_init) {
        ctx_ux().base_value(base_ux);
        vectorize_base_tensor(base_ux, vbase_ux_, ndof_ux_, qdim_ux, N);
        vbase_ux_init = true;
      }
      return vbase_ux_;
    }

    const base_matrix &vbase_uy(void) {
      if (!vbase_uy_init) {
        ctx_uy().base_value(base_uy);
        vectorize_base_tensor(base_uy, vbase_uy_, ndof_uy_, qdim_uy, N);
        vbase_uy_init = true;
      }
      return vbase_uy_;
    }

    const base_matrix &vbase_lx(void) {
      if (!vbase_lx_init) {
        ctx_lx().base_value(base_lx);
        vectorize_base_tensor(base_lx, vbase_lx_, ndof_lx_, qdim_lx, N);
        vbase_lx_init = true;
      }
      return vbase_lx_;
    }

    const base_matrix &vbase_ly(void) {
      if (!vbase_ly_init) {
        ctx_ly().base_value(base_ly);
        vectorize_base_tensor(base_ly, vbase_ly_, ndof_ly_, qdim_ly, N);
        vbase_ly_init = true;
      }
      return vbase_ly_;
    }

    const base_tensor &vgrad_base_ux(void) {
      if (!vgrad_base_ux_init) {
        ctx_ux().grad_base_value(grad_base_ux);
        vectorize_grad_base_tensor(grad_base_ux, vgrad_base_ux_, ndof_ux_,
                                   qdim_ux, N);
        vgrad_base_ux_init = true;
      }
      return vgrad_base_ux_;
    }

    const base_tensor &vgrad_base_uy(void) {
      if (!vgrad_base_uy_init) {
        ctx_uy().grad_base_value(grad_base_uy);
        vectorize_grad_base_tensor(grad_base_uy, vgrad_base_uy_, ndof_uy_,
                                   qdim_uy, N);
        vgrad_base_uy_init = true;
      }
      return vgrad_base_uy_;
    }

    base_small_vector lambda_x_, lambda_y_;
    bool lambda_x_init, lambda_y_init;
    base_vector coeff;

    const base_small_vector &lx(void) {
      if (!lambda_x_init) {
        pfem pf = ctx_lx().pf();
        slice_vector_on_basic_dof_of_element(*mf_lx_,mcf.mult_of_boundary(ibx),
                                             cvx_, coeff);
        pf->interpolation(ctx_lx(), coeff, lambda_x_, dim_type(N));
        lambda_x_init = true;
      }
      return lambda_x_;
    }

    const base_small_vector &ly(void) {
      if (!lambda_y_init) {
        pfem pf = ctx_ly().pf();
        slice_vector_on_basic_dof_of_element(*mf_ly_,mcf.mult_of_boundary(iby),
                                             cvy_, coeff);
        pf->interpolation(ctx_ly(), coeff, lambda_y_, dim_type(N));
        lambda_y_init = true;
      }
      return lambda_y_;
    }

    base_matrix grad_phix_, grad_phix_inv_, grad_phiy_, grad_phiy_inv_;
    bool grad_phix_init, grad_phix_inv_init;
    bool grad_phiy_init, grad_phiy_inv_init;

    const base_matrix &grad_phix(void) {
      if (!grad_phix_init) {
        pfem pf = ctx_ux().pf();
        slice_vector_on_basic_dof_of_element(*mf_ux_, mcf.disp_of_boundary(ibx),
                                             cvx_, coeff);
        pf->interpolation_grad(ctx_ux(), coeff, grad_phix_, dim_type(N));
        gmm::add(gmm::identity_matrix(), grad_phix_);
        grad_phix_init = true;
      }
      return grad_phix_;
    }

    const base_matrix &grad_phix_inv(void) {
      if (!grad_phix_inv_init) {
        gmm::copy(grad_phix(), grad_phix_inv_);
        /* scalar_type J = */ gmm::lu_inverse(grad_phix_inv_); 
        // if (J <= scalar_type(0)) GMM_WARNING1("Inverted element !" << J);
        grad_phix_inv_init = true;
      }
      return grad_phix_inv_;
    }

    const base_matrix &grad_phiy(void) {
      if (!grad_phiy_init) {
        pfem pf = ctx_uy().pf();
        slice_vector_on_basic_dof_of_element(*mf_uy_, mcf.disp_of_boundary(iby),
                                             cvy_, coeff);
        pf->interpolation_grad(ctx_uy(), coeff, grad_phiy_, dim_type(N));
        gmm::add(gmm::identity_matrix(), grad_phiy_);
        grad_phiy_init = true;
      }
      return grad_phiy_;
    }

    const base_matrix &grad_phiy_inv(void) {
      if (!grad_phiy_inv_init) {
        gmm::copy(grad_phiy(), grad_phiy_inv_);
        /* scalar_type J = */ gmm::lu_inverse(grad_phiy_inv_);
        // if (J <= scalar_type(0)) GMM_WARNING1("Inverted element !" << J);
        grad_phiy_inv_init = true;
      }
      return grad_phiy_inv_;
    }

    scalar_type alpha;
    base_small_vector x0_, y0_, nx0_, Vs_;
    bool x0_init, y0_init, nx0_init, Vs_init;
    base_matrix grad_phiy0_;
    bool grad_phiy0_init;

    const base_small_vector &x0(void) {
      if (!x0_init) {
        const model_real_plain_vector &all_x0 = mcf.disp0_of_boundary(ibx);
        if (all_x0.size()) {
          pfem pf = ctx_ux().pf();
          slice_vector_on_basic_dof_of_element(*mf_ux_, all_x0, cvx_, coeff);
          pf->interpolation(ctx_ux(), coeff, x0_, dim_type(N));
        } else gmm::clear(x0_);
        gmm::add(ctx_ux().xreal(), x0_);
        x0_init = true;
      }
      return x0_;
    }

    const base_small_vector &y0(void) {
      if (!y0_init) {
        if (!isrigid()) {
          const model_real_plain_vector &all_y0 = mcf.disp0_of_boundary(iby);
          if (all_y0.size()) {
            pfem pf = ctx_uy().pf();
            slice_vector_on_basic_dof_of_element(*mf_uy_, all_y0, cvy_, coeff);
            pf->interpolation(ctx_uy(), coeff, y0_, dim_type(N));
          } else gmm::clear(y0_);
          gmm::add(ctx_uy().xreal(), y0_);
        } else gmm::copy(y(), y0_);
        y0_init = true;
      }
      return y0_;
    }

    const base_small_vector &nx0(void) {
      if (!nx0_init) {
        const model_real_plain_vector &all_x0 = mcf.disp0_of_boundary(ibx);
        if (all_x0.size()) {
          pfem pf = ctx_ux().pf();
          slice_vector_on_basic_dof_of_element(*mf_ux_, all_x0, cvx_, coeff);
          base_small_vector nx00_(N);
          base_matrix grad_phix0_(N,N);
          compute_normal(ctx_ux(), fx, false, coeff, nx00_, nx0_, grad_phix0_);
          nx0_ /= gmm::vect_norm2(nx0_);
        } else gmm::clear(nx0_);
        nx0_init = true;
      }
      return nx0_;
    }

    const base_small_vector &Vs(void) { // relative velocity
      if (!Vs_init) {
        if (alpha != scalar_type(0)) {
#ifdef CONSIDER_FRAME_INDIFFERENCE
          if (!isrigid()) {
            gmm::add(y0(), gmm::scaled(x0(), scalar_type(-1)), Vs_);
            gmm::add(gmm::scaled(nx0(), -g()), Vs_);
          } else
#endif
          {
            gmm::add(x(), gmm::scaled(y(), scalar_type(-1)), Vs_);
            gmm::add(gmm::scaled(x0(), scalar_type(-1)), Vs_);
            gmm::add(y0(), Vs_);
          }
          gmm::scale(Vs_, alpha);
        } else gmm::clear(Vs_);
        Vs_init = true;
      }
      return Vs_;
    }

    const base_matrix &grad_phiy0(void) { // grad_phiy of previous time step
      // To be verified ...
      if (!grad_phiy0_init) {
        const model_real_plain_vector &all_y0 = mcf.disp0_of_boundary(iby);
        if (!isrigid() && all_y0.size()) {
          pfem pf = ctx_uy().pf();
          slice_vector_on_basic_dof_of_element(*mf_uy_, all_y0, cvy_, coeff);
          pf->interpolation_grad(ctx_uy(), coeff, grad_phiy0_, dim_type(N));
          gmm::add(gmm::identity_matrix(), grad_phiy0_);
        } else gmm::copy(gmm::identity_matrix(), grad_phiy0_);
        grad_phiy0_init = true;
      }
      return grad_phiy0_;
    }

    base_small_vector un;

    void set_pair(const multi_contact_frame::contact_pair &cp_) {
      cp = &cp_;
      I_nxnx_computed = I_nyny_computed = I_nxny_computed = false;
      ctx_ux_init = ctx_uy_init = ctx_lx_init = ctx_ly_init = false;
      vbase_ux_init = vbase_uy_init = vbase_lx_init = vbase_ly_init = false;
      vgrad_base_ux_init = vgrad_base_uy_init = false;
      lambda_x_init = lambda_y_init = false;
      have_lx = have_ly = false;
      grad_phix_init = grad_phiy_init = false;
      grad_phix_inv_init = grad_phiy_inv_init = false;
      x0_init = y0_init = Vs_init = grad_phiy0_init = false;
      nxny = gmm::vect_sp(nx(), ny());
      isrigid_ = (cp->irigid_obstacle != size_type(-1));

      cvx_ = cp->slave_ind_element;
      ibx = cp->slave_ind_boundary;
      mf_ux_ = &(mcf.mfdisp_of_boundary(ibx));
      pf_ux = mf_ux_->fem_of_element(cvx_);
      qdim_ux = pf_ux->target_dim();
      ndof_ux_ = pf_ux->nb_dof(cvx_) * N / qdim_ux;
      fx = cp->slave_ind_face;
      pgtx = meshx().trans_of_convex(cvx_);
      mim = &(mcf.mim_of_boundary(ibx));
      pim = mim->int_method_of_element(cvx_);
      weight_ = pim->approx_method()->coeff(cp->slave_ind_pt) * ctx_ux().J();
      gmm::mult(ctx_ux().B(), pgtx->normals()[fx], un);
      weight_ *= gmm::vect_norm2(un);
      const std::string &name_ux = mcf.varname_of_boundary(ibx);
      I_ux_ = md.interval_of_variable(name_ux);

      const std::string &name_lx = mcf.multname_of_boundary(ibx);
      have_lx = (name_lx.size() > 0);
      if (have_lx) {
        mf_lx_ = &(mcf.mfmult_of_boundary(ibx));
        I_lx_ = md.interval_of_variable(name_lx);
        pf_lx = mf_lx_->fem_of_element(cvx_);
        qdim_lx = pf_lx->target_dim();
        ndof_lx_ = pf_lx->nb_dof(cvx_) * N / qdim_lx;
      }

      if (!isrigid_) {
        cvy_ = cp->master_ind_element;
        iby = cp->master_ind_boundary;
        fy = cp->master_ind_face;
        mf_uy_ = &(mcf.mfdisp_of_boundary(iby));
        pf_uy = mf_uy_->fem_of_element(cvy_);
        qdim_uy = pf_uy->target_dim();
        ndof_uy_ = pf_uy->nb_dof(cvy_) * N / qdim_uy;
        pgty = meshy().trans_of_convex(cvy_);

        const std::string &name_uy = mcf.varname_of_boundary(iby);
        I_uy_ = md.interval_of_variable(name_uy);
        const std::string &name_ly = mcf.multname_of_boundary(iby);
        have_ly = (name_ly.size() > 0);
        if (have_ly) {
          mf_ly_ = &(mcf.mfmult_of_boundary(iby));
          I_ly_ = md.interval_of_variable(name_ly);
          pf_ly = mf_ly_->fem_of_element(cvy_);
          qdim_ly = pf_ly->target_dim();
          ndof_ly_ = pf_ly->nb_dof(cvy_) * N / qdim_ly;
        }
      }
    }

    gauss_point_precomp(size_type N_, const model &md_,
                        const multi_contact_frame &mcf_, scalar_type alpha_) :
      N(N_), mcf(mcf_), md(md_),
      I_nxnx_(N,N), I_nyny_(N,N), I_nxny_(N,N),
      lambda_x_(N), lambda_y_(N),
      grad_phix_(N, N), grad_phix_inv_(N, N),
      grad_phiy_(N, N), grad_phiy_inv_(N, N), alpha(alpha_),
      x0_(N), y0_(N), nx0_(N), Vs_(N), grad_phiy0_(N, N), un(N) {}

  };

/*   static void do_test_F(size_type N) { */

/*     base_matrix dlambdaF(N, N), dnF(N, N), dVsF(N, N); */
/*     base_small_vector F(N), dgF(N); */

/*     scalar_type EPS = 5E-9; */
/*     for (size_type k = 0; k < 100; ++k) { */
/*       base_small_vector lambda_r(N), Vs_r(N), nx_r(N), f_coeff_r(3); */
/*       base_small_vector F2(N), F3(N); */
/*       scalar_type g_r = gmm::random(1.), r_r = gmm::random(); */
/*       gmm::fill_random(lambda_r); */
/*       gmm::fill_random(Vs_r); */
/*       gmm::fill_random(nx_r); */
/*       gmm::scale(nx_r, 1./gmm::vect_norm2(nx_r)); */
/*       f_coeff_r[0] = gmm::random(); */
/*       f_coeff_r[1] = gmm::random(); */
/*       f_coeff_r[2] = gmm::random(); */

/*       aug_friction(lambda_r, g_r, Vs_r, nx_r, r_r, f_coeff_r, F); */
/*       aug_friction_grad(lambda_r, g_r, Vs_r, nx_r, r_r, f_coeff_r, F2, */
/*                         dlambdaF, dgF, dnF, dVsF); */
/*       GMM_ASSERT1(gmm::vect_dist2(F2, F) < 1E-7, "bad F"); */

/*       base_small_vector dlambda(N); */
/*       gmm::fill_random(dlambda); */


/*       gmm::add(gmm::scaled(dlambda, EPS), nx_r); */
/*       aug_friction(lambda_r, g_r, Vs_r, nx_r, r_r, f_coeff_r, F2); */

/*       gmm::mult(dnF, gmm::scaled(dlambda, EPS), F, F3); */
/*       if (gmm::vect_dist2(F2, F3)/EPS > 1E-4) { */
/*         cout << "lambda_r = " << lambda_r << " Vs_r = " << Vs_r */
/*              << " nx_r = " << nx_r << endl << "g_r = " << g_r */
/*              << " r_r = " << r_r << " f = " << f_coeff_r << endl; */
/*         cout << "diff = " << gmm::vect_dist2(F2, F3)/EPS << endl; */
/*         GMM_ASSERT1(false, "bad n derivative"); */
/*       } */

/*       gmm::add(gmm::scaled(dlambda, -EPS), nx_r); */


/*       gmm::add(gmm::scaled(dlambda, EPS), lambda_r); */
/*       aug_friction(lambda_r, g_r, Vs_r, nx_r, r_r, f_coeff_r, F2); */
/*       gmm::mult(dlambdaF, gmm::scaled(dlambda, EPS), F, F3); */
/*       if (gmm::vect_dist2(F2, F3)/EPS > 1E-6) { */
/*         cout << "diff = " << gmm::vect_dist2(F2, F3)/EPS << endl; */
/*         GMM_ASSERT1(false, "bad lambda derivative"); */
/*       } */
/*       gmm::add(gmm::scaled(dlambda, -EPS), lambda_r); */


/*       gmm::add(gmm::scaled(dlambda, EPS), Vs_r); */
/*       aug_friction(lambda_r, g_r, Vs_r, nx_r, r_r, f_coeff_r, F2); */
/*       gmm::mult(dVsF, gmm::scaled(dlambda, EPS), F, F3); */
/*       if (gmm::vect_dist2(F2, F3)/EPS > 1E-6) { */
/*         cout << "diff = " << gmm::vect_dist2(F2, F3)/EPS << endl; */
/*         GMM_ASSERT1(false, "bad Vs derivative"); */
/*       } */
/*       gmm::add(gmm::scaled(dlambda, -EPS), Vs_r); */


/*       g_r += EPS; */
/*       aug_friction(lambda_r, g_r, Vs_r, nx_r, r_r, f_coeff_r, F2); */
/*       gmm::add(gmm::scaled(dgF, EPS), F, F3); */
/*       if (gmm::vect_dist2(F2, F3)/EPS > 1E-6) { */
/*         cout << "diff = " << gmm::vect_dist2(F2, F3)/EPS << endl; */
/*         GMM_ASSERT1(false, "bad g derivative"); */
/*       } */
/*       g_r -= EPS; */
/*     } */
/*   } */


  void integral_large_sliding_contact_brick::asm_real_tangent_terms
  (const model &md, size_type /* ib */, const model::varnamelist &vl,
   const model::varnamelist &dl, const model::mimlist &/* mims */,
   model::real_matlist &matl, model::real_veclist &vecl,
   model::real_veclist &, size_type /* region */,
   build_version version) const {

    // Data : r, friction_coeff.
    GMM_ASSERT1((with_friction && dl.size() >= 2 && dl.size() <= 3)
                || (!with_friction && dl.size() >= 1 && dl.size() <= 2),
            "Wrong number of data for integral large sliding contact brick");

    GMM_ASSERT1(vl.size() == mcf.nb_variables() + mcf.nb_multipliers(),
                "For the moment, it is not allowed to add boundaries to "
                "the multi contact frame object after a model brick has "
                "been added.");

    const model_real_plain_vector &vr = md.real_variable(dl[0]);
    GMM_ASSERT1(gmm::vect_size(vr) == 1, "Large sliding contact "
                    "brick: parameter r should be a scalar");
    scalar_type r = vr[0];

    model_real_plain_vector f_coeff;
    if (with_friction) {
      f_coeff = md.real_variable(dl[1]);
      GMM_ASSERT1(gmm::vect_size(f_coeff) <= 3,
                  "Large sliding contact "
                  "brick: the friction law has less than 3 parameters");
    }
    if (gmm::vect_size(f_coeff) == 0) // default: no friction
      { f_coeff.resize(1); f_coeff[0] = scalar_type(0); }

    scalar_type alpha(0);
    size_type ind = with_friction ? 2:1;
    if (dl.size() >= ind+1) {
      GMM_ASSERT1(md.real_variable(dl[ind]).size() == 1,
                  "Large sliding contact "
                  "brick: parameter alpha should be a scalar");
      alpha = md.real_variable(dl[ind])[0];
    }

    GMM_ASSERT1(matl.size() == 1,
                "Large sliding contact brick should have only one term");
    model_real_sparse_matrix &M = matl[0]; gmm::clear(M);
    model_real_plain_vector &V = vecl[0]; gmm::clear(V);

    mcf.set_raytrace(true);
    mcf.set_nodes_mode(0);
    mcf.compute_contact_pairs();

    size_type N = mcf.dim();
    base_matrix Melem;
    base_matrix dlambdaF(N, N), dnF(N, N), dVsF(N, N);
    base_small_vector F(N), dgF(N);

    scalar_type FMULT = 1.;

    // Stabilization for non-contact zones
    for (size_type i = 0; i < mcf.nb_boundaries(); ++i)
      if (mcf.is_self_contact() || mcf.is_slave_boundary(i)) {
        size_type region = mcf.region_of_boundary(i);
        const std::string &name_lx = mcf.multname_of_boundary(i);
        GMM_ASSERT1(name_lx.size() > 0, "This brick need "
                    "multipliers defined on the multi_contact_frame object");
        const mesh_fem &mflambda = mcf.mfmult_of_boundary(i);
        const mesh_im &mim = mcf.mim_of_boundary(i);
        const gmm::sub_interval &I = md.interval_of_variable(name_lx);

        if (version & model::BUILD_MATRIX) { // LXLX term
          model_real_sparse_matrix M1(mflambda.nb_dof(), mflambda.nb_dof());
          asm_mass_matrix(M1, mim, mflambda, region);
          gmm::add(gmm::scaled(M1, FMULT/r), gmm::sub_matrix(M, I, I));
        }

        if (version & model::BUILD_RHS) { // LX term
          model_real_plain_vector V1(mflambda.nb_dof());
          asm_source_term
            (V1, mim, mflambda, mflambda,
             md.real_variable(mcf.multname_of_boundary(i)), region);
          gmm::add(gmm::scaled(V1, -FMULT/r), gmm::sub_vector(V, I));
        }
      }

    gauss_point_precomp gpp(N, md, mcf, alpha);

    // do_test_F(2); do_test_F(3);

    base_matrix auxNN1(N, N), auxNN2(N, N);
    base_small_vector auxN1(N), auxN2(N);

    // Iterations on the contact pairs
    for (size_type icp = 0; icp < mcf.nb_contact_pairs(); ++icp) {
      const multi_contact_frame::contact_pair &cp = mcf.get_contact_pair(icp);
      gpp.set_pair(cp);
      const base_small_vector &nx = gpp.nx(), &ny = gpp.ny();
      const mesh_fem *mf_ux = gpp.mf_ux(), *mf_lx = gpp.mf_lx(), *mf_uy(0);
      size_type ndof_ux = gpp.ndof_ux(), ndof_uy(0), ndof_lx = gpp.ndof_lx();
      size_type cvx = gpp.cvx(), cvy(0);
      const gmm::sub_interval &I_ux = gpp.I_ux(), &I_lx = gpp.I_lx();
      gmm::sub_interval I_uy;
      bool isrigid = gpp.isrigid();
      if (!isrigid) {
        ndof_uy = gpp.ndof_uy(); I_uy = gpp.I_uy();
        mf_uy = gpp.mf_uy(); cvy =  gpp.cvy();
      }
      scalar_type weight = gpp.weight(), g = gpp.g();
      const base_small_vector &lambda = gpp.lx();

      base_vector auxUX(ndof_ux), auxUY(ndof_uy);

      if (version & model::BUILD_MATRIX) {

        base_matrix auxUYN(ndof_uy, N);
        base_matrix auxLXN1(ndof_lx, N), auxLXN2(ndof_lx, N);

        aug_friction_grad(lambda, g, gpp.Vs(), nx, r, f_coeff, F, dlambdaF,
                          dgF, dnF, dVsF);


        const base_tensor &vgrad_base_ux = gpp.vgrad_base_ux();
        base_matrix graddeltaunx(ndof_ux, N);
        for (size_type i = 0; i < ndof_ux; ++i)
          for (size_type j = 0; j < N; ++j)
            for (size_type k = 0; k < N; ++k)
              graddeltaunx(i, j) += nx[k] * vgrad_base_ux(i, k, j);

#define CONSIDER_TERM1
#define CONSIDER_TERM2
#define CONSIDER_TERM3


#ifdef CONSIDER_TERM1
        // Term  -\delta\lambda(X) . \delta v(X)
        gmm::resize(Melem, ndof_ux, ndof_lx); gmm::clear(Melem);
        gmm::mult(gpp.vbase_ux(), gmm::transposed(gpp.vbase_lx()), Melem);
        gmm::scale(Melem, -weight);
        mat_elem_assembly(M, I_ux, I_lx, Melem, *mf_ux, cvx, *mf_lx, cvx);
#endif

#ifdef CONSIDER_TERM2

        if (!isrigid) {
          // Term  \delta\lambda(X) . \delta v(Y)
          gmm::resize(Melem, ndof_uy, ndof_lx); gmm::clear(Melem);
          gmm::mult(gpp.vbase_uy(), gmm::transposed(gpp.vbase_lx()), Melem);
          gmm::scale(Melem, weight);
          mat_elem_assembly(M, I_uy, I_lx, Melem, *mf_uy, cvy, *mf_lx, cvx);

          // Term \lambda(X) . (\nabla \delta v(Y) (\nabla phi)^(-1)\delta y
          gmm::clear(auxUYN);
          const base_tensor &vgrad_base_uy = gpp.vgrad_base_uy();
          for (size_type i = 0; i < ndof_uy; ++i)
            for (size_type j = 0; j < N; ++j)
              for (size_type k = 0; k < N; ++k)
                auxUYN(i, j) += lambda[k] * vgrad_base_uy(i, k, j);
          base_matrix lgraddeltavgradphiyinv(ndof_uy, N);
          gmm::mult(auxUYN, gpp.grad_phiy_inv(), lgraddeltavgradphiyinv);

          // first sub term
          gmm::resize(Melem, ndof_uy, ndof_uy); gmm::clear(Melem);
          gmm::mult(lgraddeltavgradphiyinv, gpp.I_nxny(), auxUYN);
          gmm::mult(auxUYN, gmm::transposed(gpp.vbase_uy()), Melem);
          // Caution: re-use of auxUYN in second sub term
          gmm::scale(Melem, -weight);
          mat_elem_assembly(M, I_uy, I_uy, Melem, *mf_uy, cvy, *mf_uy, cvy);

          // Second sub term
          gmm::resize(Melem, ndof_uy, ndof_ux); gmm::clear(Melem);
          // Caution: re-use of auxUYN
          // gmm::mult(lgraddeltavgradphiyinv, gpp.I_nxny(), auxUYN);
          gmm::mult(auxUYN, gmm::transposed(gpp.vbase_ux()), Melem);

          // Third sub term
          base_matrix auxUYUX(ndof_uy, ndof_ux);
          gmm::mult(gpp.I_nxny(), gmm::transposed(gpp.grad_phix_inv()), auxNN1);
          gmm::mult(lgraddeltavgradphiyinv, auxNN1, auxUYN);
          gmm::mult(auxUYN, gmm::transposed(graddeltaunx), auxUYUX);
          gmm::scale(auxUYUX, -g);
          gmm::add(auxUYUX, Melem);
          gmm::scale(Melem, weight);
          mat_elem_assembly(M, I_uy, I_ux, Melem, *mf_uy, cvy, *mf_ux, cvx);
        }

#endif


#ifdef CONSIDER_TERM3

        // LXLX term
        // Term (1/r)(I-dlambdaF)\delta\lambda\delta\mu
        //   the I of (I-dlambdaF) is skipped because globally added before
        gmm::resize(Melem, ndof_lx, ndof_lx); gmm::clear(Melem);
        gmm::copy(gmm::scaled(dlambdaF, scalar_type(-1)/r), auxNN1);
        gmm::mult(gpp.vbase_lx(), auxNN1, auxLXN1);
        gmm::mult(auxLXN1, gmm::transposed(gpp.vbase_lx()), Melem);
        gmm::scale(Melem, weight*FMULT);
        mat_elem_assembly(M, I_lx, I_lx, Melem, *mf_lx, cvx, *mf_lx, cvx);

        // LXUX term
        // Term -(1/r)dnF\delta nx\delta\mu
        gmm::resize(Melem, ndof_lx, ndof_ux); gmm::clear(Melem);
        gmm::mult(gpp.vbase_lx(), dnF, auxLXN1);
        gmm::mult(auxLXN1, gpp.I_nxnx(), auxLXN2);
        gmm::mult(auxLXN2,  gmm::transposed(gpp.grad_phix_inv()), auxLXN1);
        gmm::mult(auxLXN1, gmm::transposed(graddeltaunx), Melem);
        gmm::scale(Melem, scalar_type(1)/r);
        // assembly factorized with the next term

        // Term -(1/r)dgF\delta g\delta\mu
        base_vector deltamudgF(ndof_lx);
        gmm::mult(gpp.vbase_lx(),
                  gmm::scaled(dgF, scalar_type(1)/(r*gpp.nxdotny())),
                  deltamudgF);

        // first sub term
        gmm::mult(gpp.vbase_ux(), ny, auxUX);

        // second sub term
        gmm::mult(gpp.I_nxnx(), gmm::scaled(ny, -g), auxN1);
        gmm::mult(gpp.grad_phix_inv(), auxN1, auxN2);
        gmm::mult_add(graddeltaunx, auxN2, auxUX);    // auxUX -> \delta u(X) - g Dn_x
        gmm::rank_one_update(Melem, deltamudgF,  auxUX);
        gmm::scale(Melem, weight*FMULT);
        mat_elem_assembly(M, I_lx, I_ux, Melem, *mf_lx, cvx, *mf_ux, cvx);

        if (!isrigid) {
          // LXUY term
          // third sub term
          gmm::resize(Melem, ndof_lx, ndof_uy); gmm::clear(Melem);
          gmm::mult(gpp.vbase_uy(), ny, auxUY);       // auxUY -> \delta u(Y)
          gmm::rank_one_update(Melem, deltamudgF, auxUY);
          gmm::scale(Melem, -weight*FMULT);
          mat_elem_assembly(M, I_lx, I_uy, Melem, *mf_lx, cvx, *mf_uy, cvy);
        }

        if (alpha != scalar_type(0)) {
          // Term -(1/r) d_Vs F \delta Vs\delta\mu

          if (!isrigid) {
#ifdef CONSIDER_FRAME_INDIFFERENCE
            base_matrix gphiy0gphiyinv(N, N);
            gmm::mult(gpp.grad_phiy0(), gpp.grad_phiy_inv(), gphiy0gphiyinv);
            gmm::mult(gphiy0gphiyinv, gpp.I_nxny(), auxNN1);
            gmm::rank_one_update(auxNN1, gpp.nx0(),
                                 gmm::scaled(gpp.ny(),scalar_type(1)/gpp.nxdotny()));
            gmm::mult(dVsF, auxNN1, auxNN2);
            // Caution: auxNN2 re-used in the second sub term

            // LXUX term
            // first sub term
            gmm::resize(Melem, ndof_lx, ndof_ux); gmm::clear(Melem);
            gmm::mult(gpp.vbase_lx(), gmm::transposed(auxNN2), auxLXN1);
            // Caution: auxLXN1 re-used in the third sub term
            gmm::mult(auxLXN1, gmm::transposed(gpp.vbase_ux()), Melem);

            // second sub term
            base_matrix auxLXUX(ndof_lx, ndof_ux);
            gmm::mult(auxNN2, gpp.I_nxnx(), auxNN1);
            gmm::mult(auxNN1, gmm::transposed(gpp.grad_phix_inv()), auxNN2);
            gmm::mult(gpp.vbase_lx(), gmm::transposed(auxNN2), auxLXN2);
            gmm::mult(auxLXN2, gmm::transposed(graddeltaunx), auxLXUX);
            gmm::scale(auxLXUX, -g);
            gmm::add(auxLXUX, Melem);
            gmm::scale(Melem, -weight*alpha*FMULT/r);
            mat_elem_assembly(M, I_lx, I_ux, Melem, *mf_lx, cvx, *mf_ux, cvx);

            // LXUY term
            // third sub term
            gmm::resize(Melem, ndof_lx, ndof_uy); gmm::clear(Melem);
            // Caution: auxLXN1 re-used
            gmm::mult(auxLXN1, gmm::transposed(gpp.vbase_uy()), Melem);
            gmm::scale(Melem, weight*alpha*FMULT/r);
            mat_elem_assembly(M, I_lx, I_uy, Melem, *mf_lx, cvx, *mf_uy, cvy);
#else
            base_matrix I_gphiy0gphiyinv(N, N);
            gmm::mult(gmm::scaled(gpp.grad_phiy0(), scalar_type(-1)),
                      gpp.grad_phiy_inv(), I_gphiy0gphiyinv);
            gmm::add(gmm::identity_matrix(), I_gphiy0gphiyinv);

            // LXUX term
            // first sub term
            gmm::resize(Melem, ndof_lx, ndof_ux); gmm::clear(Melem);
            gmm::mult(I_gphiy0gphiyinv, gpp.I_nxny(), auxNN1);
            for (size_type j = 0; j < N; ++j) auxNN1(j,j) -= scalar_type(1);
            gmm::mult(dVsF, auxNN1, auxNN2);
            gmm::mult(gpp.vbase_lx(), gmm::transposed(auxNN2), auxLXN2);
            // Caution: auxLXN2 re-used in the third sub term
            gmm::mult(auxLXN2, gmm::transposed(gpp.vbase_ux()), Melem);

            // second sub term
            base_matrix auxLXUX(ndof_lx, ndof_ux);
            gmm::mult(dVsF, I_gphiy0gphiyinv, auxNN1);
            gmm::mult(auxNN1, gpp.I_nxny(), auxNN2);
            gmm::mult(auxNN2, gmm::transposed(gpp.grad_phix_inv()), auxNN1);
            gmm::mult(gpp.vbase_lx(), gmm::transposed(auxNN1), auxLXN1);
            gmm::mult(auxLXN1, gmm::transposed(graddeltaunx), auxLXUX);
            gmm::scale(auxLXUX, -g);
            gmm::add(auxLXUX, Melem);
            gmm::scale(Melem, weight*alpha*FMULT/r);
            mat_elem_assembly(M, I_lx, I_ux, Melem, *mf_lx, cvx, *mf_ux, cvx);

            // LXUY term
            // third sub term
            gmm::resize(Melem, ndof_lx, ndof_uy); gmm::clear(Melem);
            // Caution: auxLXN2 re-used
            gmm::mult(auxLXN2, gmm::transposed(gpp.vbase_uy()), Melem);
            gmm::scale(Melem, -weight*alpha*FMULT/r);
            mat_elem_assembly(M, I_lx, I_uy, Melem, *mf_lx, cvx, *mf_uy, cvy);
#endif
          } else {
            // LXUX term
            gmm::mult(gpp.vbase_lx(), gmm::transposed(dVsF), auxLXN1);
            gmm::mult(auxLXN1, gmm::transposed(gpp.vbase_ux()), Melem);
            gmm::scale(Melem, -weight*alpha*FMULT/r);
            mat_elem_assembly(M, I_lx, I_ux, Melem, *mf_lx, cvx, *mf_ux, cvx);
          }
        }
#endif
      }

      if (version & model::BUILD_RHS) {

        if (!(version & model::BUILD_MATRIX))
          aug_friction(lambda, g, gpp.Vs(), nx, r, f_coeff, F);

#ifdef CONSIDER_TERM1

        // Term lambda.\delta v(X)
        gmm::mult(gpp.vbase_ux(), lambda, auxUX);
        gmm::scale(auxUX, weight);
        vec_elem_assembly(V, I_ux, auxUX, *mf_ux, cvx);
#endif

#ifdef CONSIDER_TERM2

        // Term -lambda.\delta v(Y)
        if (!isrigid) {
          gmm::mult(gpp.vbase_uy(), lambda, auxUY);
          gmm::scale(auxUY, -weight);
          vec_elem_assembly(V, I_uy, auxUY, *mf_uy, cvy);
        }
#endif

#ifdef CONSIDER_TERM3

        // Term -(1/r)(lambda - F).\delta \mu
        // (1/r)(lambda).\delta \mu is skipped because globally added before
        base_vector auxLX(ndof_lx);
        gmm::mult(gpp.vbase_lx(), gmm::scaled(F, weight*FMULT/r), auxLX);
        vec_elem_assembly(V, I_lx, auxLX, *mf_lx, cvx);
#endif
      }

    }
  }


  size_type add_integral_large_sliding_contact_brick_raytrace
  (model &md, multi_contact_frame &mcf,
   const std::string &dataname_r, const std::string &dataname_friction_coeff,
   const std::string &dataname_alpha) {

    bool with_friction = (dataname_friction_coeff.size() > 0);
    pbrick pbri
      = std::make_shared<integral_large_sliding_contact_brick>(mcf,
							       with_friction);

    model::termlist tl; // A unique global unsymmetric term
    tl.push_back(model::term_description(true, false));

    model::varnamelist dl(1, dataname_r);
    if (with_friction) dl.push_back(dataname_friction_coeff);
    if (dataname_alpha.size()) dl.push_back(dataname_alpha);

    model::varnamelist vl;

    bool selfcontact = mcf.is_self_contact();

    dal::bit_vector uvar, mvar;
    for (size_type i = 0; i < mcf.nb_boundaries(); ++i) {
      size_type ind_u = mcf.ind_varname_of_boundary(i);
      if (!(uvar.is_in(ind_u))) {
        vl.push_back(mcf.varname(ind_u));
        uvar.add(ind_u);
      }
      size_type ind_lambda = mcf.ind_multname_of_boundary(i);

      if (selfcontact || mcf.is_slave_boundary(i))
        GMM_ASSERT1(ind_lambda != size_type(-1), "Large sliding contact "
                    "brick: a multiplier should be associated to each slave "
                    "boundary in the multi_contact_frame object.");
      if (ind_lambda != size_type(-1) && !(mvar.is_in(ind_lambda))) {
        vl.push_back(mcf.multname(ind_lambda));
        mvar.add(ind_u);
      }
    }

    return md.add_brick(pbri, vl, dl, tl, model::mimlist(), size_type(-1));
  }



  //=========================================================================
  //
  //  Large sliding brick with field extension principle.
  //  Deprecated. To be adapated to the high-level generic assembly
  //
  //=========================================================================


  // ----------------------------------------------------------------------
  //
  // Brick for large sliding contact with friction using raytracing contact
  // detection and the high-level generic assemly
  //
  // ----------------------------------------------------------------------

  struct intergral_large_sliding_contact_brick_raytracing
    : public virtual_brick {

    struct contact_boundary {
      size_type region;
      std::string varname_u;
      std::string varname_lambda;
      std::string varname_w;
      bool is_master;
      bool is_slave;
      const mesh_im *mim;
      
      std::string expr;
    };

    std::vector<contact_boundary> boundaries;
    std::string transformation_name;
    std::string u_group;
    std::string w_group;
    std::string friction_coeff;
    std::string alpha;
    std::string augmentation_param;
    model::varnamelist vl, dl;
    model::mimlist ml;

    bool sym_version, frame_indifferent;

    void add_contact_boundary(model &md, const mesh_im &mim, size_type region,
                              bool is_master, bool is_slave,
                              const std::string &u,
                              const std::string &lambda,
                              const std::string &w = "") {
      std::string test_u = "Test_" + sup_previous_and_dot_to_varname(u);
      std::string test_u_group = "Test_" + sup_previous_and_dot_to_varname(u_group);
      std::string test_lambda = "Test_" + sup_previous_and_dot_to_varname(lambda);
      GMM_ASSERT1(is_slave || is_master, "The contact boundary should be "
                  "either master, slave or both");
      const mesh_fem *mf = md.pmesh_fem_of_variable(u);
      GMM_ASSERT1(mf, "The displacement variable should be a f.e.m. one");
      GMM_ASSERT1(&(mf->linked_mesh()) == &(mim.linked_mesh()),
                  "The displacement variable and the integration method "
                  "should share the same mesh");
      if (is_slave) {
        const mesh_fem *mf_l = md.pmesh_fem_of_variable(lambda);
        const im_data *mimd_l = md.pim_data_of_variable(lambda);
        GMM_ASSERT1(mf_l || mimd_l,
                    "The multiplier variable should be defined on a "
                    "mesh_fem or an im_data");
        GMM_ASSERT1(&(mf_l ? mf_l->linked_mesh() : mimd_l->linked_mesh())
                    == &(mim.linked_mesh()),
                    "The displacement and the multiplier fields "
                    "should be defined on the same mesh");
      }

      if (w.size()) {
        const mesh_fem *mf2 =  md.pmesh_fem_of_variable(w);
        GMM_ASSERT1(!mf2 || &(mf2->linked_mesh()) == &(mf->linked_mesh()),
                    "The data for the sliding velocity should be defined on "
                    " the same mesh as the displacement variable");
      }

      for (size_type i = 0; i < boundaries.size(); ++i) {
        const contact_boundary &cb = boundaries[i];
        if (&(md.mesh_fem_of_variable(cb.varname_u).linked_mesh())
            == &(mf->linked_mesh()) && cb.region == region)
          GMM_ASSERT1(false, "This contact boundary has already been added");
      }
      if (is_master)
        add_master_contact_boundary_to_raytracing_transformation
          (md, transformation_name, mf->linked_mesh(), u_group, region);
      else
         add_slave_contact_boundary_to_raytracing_transformation
          (md, transformation_name, mf->linked_mesh(), u_group, region);
      
      boundaries.push_back(contact_boundary());
      contact_boundary &cb = boundaries.back();
      cb.region = region;
      cb.varname_u = u;
      if (is_slave) cb.varname_lambda = lambda;
      cb.varname_w = w;
      cb.is_master = is_master;
      cb.is_slave = is_slave;
      cb.mim = &mim;
      if (is_slave) {
        std::string n, n0, Vs, g, Y;
        n = "Transformed_unit_vector(Grad_"+u+", Normal)";
        n0 = "Transformed_unit_vector(Grad_"+w+", Normal)";

        // Coulomb_friction_coupled_projection(lambda,
        //    Transformed_unit_vector(Grad_u, Normal),
        //    (u-Interpolate(ug,trans)-(w-Interpolate(wg,trans)))*alpha,
        //    (Interpolate(X,trans)+Interpolate(ug,trans)-X-u).
        //      Transformed_unit_vector(Grad_u, Normal), f, r)
        Y = "Interpolate(X,"+transformation_name+")";
        g = "("+Y+"+Interpolate("+u_group+","+transformation_name+")-X-"+u+")."+n;
        Vs = "("+u+"-Interpolate("+u_group+","+transformation_name+")";
        if (w.size()) {
          Vs += "-"+w+"+Interpolate("+w_group+","+transformation_name+")";
          if (frame_indifferent)
            Vs += "+("+g+")*("+n+"-"+n0+")";
        }
        Vs += ")*"+alpha;

        std::string coupled_projection_def =
          "Coulomb_friction_coupled_projection("
          + lambda+","+n+","+Vs+","+g+","+friction_coeff+","
          + augmentation_param+")";

        // Coulomb_friction_coupled_projection(lambda,
        //   Transformed_unit_vector(Grad_u, Normal), (u-w)*alpha,
        //   (Interpolate(X,trans)-X-u).Transformed_unit_vector(Grad_u,
        //                                                      Normal), f, r)
        g = "(Interpolate(X,"+transformation_name+")-X-"+u+")."+n;
        if (frame_indifferent && w.size())
          Vs = "("+u+"-"+w+"+"+g+"*("+n+"-"+n0+"))*"+alpha;
        else
          Vs = "("+u+(w.size() ? ("-"+w):"")+")*"+alpha;

        std::string coupled_projection_rig =
          "Coulomb_friction_coupled_projection("
          + lambda+","+n+","+Vs+","+g+","+ friction_coeff+","
          + augmentation_param+")";

        cb.expr =
          // -lambda.Test_u for non-symmetric version
          (sym_version ? "" : ("-"+lambda+"."+test_u))
          // -coupled_projection_def.Test_u and -coupled_projection_rig.Test_u
          // for symmetric version
          + (sym_version ? ("+ Interpolate_filter("+transformation_name+",-"
                            +coupled_projection_def+"."+test_u+",1)") : "")
          + (sym_version ? ("+ Interpolate_filter("+transformation_name+",-"
                            +coupled_projection_rig+"."+test_u+",2)") : "")
          // Interpolate_filter(trans,
          //                   lambda.Interpolate(Test_ug, contact_trans), 1)
          // or
          // Interpolate_filter(trans,
          //     coupled_projection_def.Interpolate(Test_ug, contact_trans), 1)
          + "+ Interpolate_filter("+transformation_name+","
          + (sym_version ? coupled_projection_def : lambda)
          + ".Interpolate("+test_u_group+"," + transformation_name+"), 1)"
          // -(1/r)*lambda.Test_lambda
          + "-(1/"+augmentation_param+")*"+lambda+"."+test_lambda
          // Interpolate_filter(trans,
          //   (1/r)*coupled_projection_rig.Test_lambda, 2)
          + "+ Interpolate_filter("+transformation_name+","
          + "(1/"+augmentation_param+")*"+ coupled_projection_rig
          + "."+test_lambda+", 2)"
          // Interpolate_filter(trans,
          //   (1/r)*coupled_projection_def.Test_lambda, 1)
          + "+ Interpolate_filter("+transformation_name+","
          + "(1/"+augmentation_param+")*" + coupled_projection_def + "."
          + test_lambda+", 1)";
      }
    }

    virtual void asm_real_tangent_terms(const model &md, size_type ,
                                        const model::varnamelist &,
                                        const model::varnamelist &,
                                        const model::mimlist &,
                                        model::real_matlist &,
                                        model::real_veclist &,
                                        model::real_veclist &,
                                        size_type,
                                        build_version) const {
      // GMM_ASSERT1(mims.size() == 1,
      //            "Generic linear assembly brick needs one and only one "
      //            "mesh_im"); // to be verified ...

      for (const contact_boundary &cb : boundaries) {
        if (cb.is_slave)
          md.add_generic_expression(cb.expr, *(cb.mim), cb.region);
      }
    }


    intergral_large_sliding_contact_brick_raytracing
    (const std::string &r,
     const std::string &f_coeff,const std::string &ug,
     const std::string &wg, const std::string &tr,
     const std::string &alpha_ = "1", bool sym_v = false,
     bool frame_indiff = false) {
      transformation_name = tr;
      u_group = ug; w_group = wg;
      friction_coeff = f_coeff;
      alpha = alpha_;
      augmentation_param = r;
      sym_version = sym_v;
      frame_indifferent = frame_indiff;
      
      set_flags("Integral large sliding contact bick raytracing",
                false /* is linear*/,
                false /* is symmetric */, false /* is coercive */,
                true /* is real */, false /* is complex */);
    }

  };

  
  const std::string &transformation_name_of_large_sliding_contact_brick
  (model &md, size_type indbrick) {
    pbrick pbr = md.brick_pointer(indbrick);
    intergral_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<intergral_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    return p->transformation_name;
  }

  const std::string &displacement_group_name_of_large_sliding_contact_brick
  (model &md, size_type indbrick) {
    pbrick pbr = md.brick_pointer(indbrick);
    intergral_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<intergral_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    return p->u_group;
  }

  const std::string &sliding_data_group_name_of_large_sliding_contact_brick
  (model &md, size_type indbrick) {
    pbrick pbr = md.brick_pointer(indbrick);
    intergral_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<intergral_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    return p->w_group;
  }

  void add_rigid_obstacle_to_large_sliding_contact_brick
  (model &md, size_type indbrick, const std::string &expr, size_type N) {
    pbrick pbr = md.brick_pointer(indbrick);
    intergral_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<intergral_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    add_rigid_obstacle_to_raytracing_transformation
      (md, p->transformation_name, expr, N);
  }

  void add_contact_boundary_to_large_sliding_contact_brick
  (model &md, size_type indbrick, const mesh_im &mim, size_type region,
   bool is_master, bool is_slave, const std::string &u,
   const std::string &lambda, const std::string &w) {

    pbrick pbr = md.brick_pointer(indbrick);
    intergral_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<intergral_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");

    bool found_u = false, found_lambda = false;
    for (const auto & v : p->vl) {
      if (v.compare(u) == 0) found_u = true;
      if (v.compare(lambda) == 0) found_lambda = true;
    }
    if (!found_u) p->vl.push_back(u);
    GMM_ASSERT1(!is_slave || lambda.size(),
                "You should define a multiplier on each slave boundary");
    if (is_slave && !found_lambda) p->vl.push_back(lambda);
    if (!found_u || (is_slave && !found_lambda))
      md.change_variables_of_brick(indbrick, p->vl);

    std::vector<std::string> ug = md.variable_group(p->u_group);
    found_u = false;
    for (const auto &uu : ug)
      if (uu.compare(u) == 0) { found_u = true; break; }
    if (!found_u) {
      ug.push_back(u);
      md.define_variable_group(p->u_group, ug);
    }

    if (w.size()) {
      bool found_w = false;
      for (const auto &ww : p->dl)
        if (ww.compare(w) == 0) { found_w = true; break; }
      if (!found_w) { 
        p->dl.push_back(w);
        md.change_data_of_brick(indbrick, p->dl);
      }
      std::vector<std::string> wg = md.variable_group(p->w_group);
      found_w = false;
      for (const auto &ww : wg)
        if (ww.compare(w) == 0) { found_w = true; break; }
      if (!found_w) {
        wg.push_back(w);
        md.define_variable_group(p->w_group, wg);
      }
    }

    bool found_mim = false;
    for (const auto &pmim : p->ml)
      if (pmim == &mim) { found_mim = true; break; }
    if (!found_mim) {
      p->ml.push_back(&mim);
      md.change_mims_of_brick(indbrick, p->ml);
    }

    p->add_contact_boundary(md, mim, region, is_master, is_slave,
                            u, lambda, w);
  } 

  size_type add_integral_large_sliding_contact_brick_raytracing
  (model &md, const std::string &augm_param,
   scalar_type release_distance, const std::string &f_coeff, 
   const std::string &alpha, bool sym_v, bool frame_indifferent) {

    char ugroupname[50], wgroupname[50], transname[50];
    for (int i = 0; i < 10000; ++i) {
      snprintf(ugroupname, 49, "disp__group_raytracing_%d", i);
      if (!(md.variable_group_exists(ugroupname))
          && !(md.variable_exists(ugroupname)))
        break;
    }
    md.define_variable_group(ugroupname, std::vector<std::string>());

    for (int i = 0; i < 10000; ++i) {
      snprintf(wgroupname, 49, "w__group_raytracing_%d", i);
      if (!(md.variable_group_exists(wgroupname))
          && !(md.variable_exists(wgroupname)))
        break;
    }
    md.define_variable_group(wgroupname, std::vector<std::string>());

    for (int i = 0; i < 10000; ++i) {
      snprintf(transname, 49, "trans__raytracing_%d", i);
      if (!(md.interpolate_transformation_exists(transname)))
        break;
    }
    add_raytracing_transformation(md, transname, release_distance);

    model::varnamelist vl, dl;
    if (md.variable_exists(augm_param)) dl.push_back(augm_param);
    if (md.variable_exists(f_coeff)) dl.push_back(f_coeff);
    if (md.variable_exists(alpha)) dl.push_back(alpha);
    
    auto p = std::make_shared<intergral_large_sliding_contact_brick_raytracing>
      (augm_param, f_coeff, ugroupname, wgroupname, transname, alpha,
       sym_v, frame_indifferent);
    pbrick pbr(p);
    p->dl = dl;
    
    return md.add_brick(pbr, p->vl, p->dl, model::termlist(), model::mimlist(),
                        size_type(-1));
  }



 struct Nitsche_large_sliding_contact_brick_raytracing
    : public virtual_brick {

    struct contact_boundary {
      size_type region;
      std::string varname_u;
      std::string sigma_u;
      std::string varname_w;
      bool is_master;
      bool is_slave;
      bool is_unbiased;
      const mesh_im *mim;
      
      std::string expr;
    };

    std::vector<contact_boundary> boundaries;
    std::string transformation_name;
    std::string u_group;
    std::string w_group;
    std::string friction_coeff;
    std::string alpha;
    std::string Nitsche_param;
    model::varnamelist vl, dl;
    model::mimlist ml;

    bool  sym_version, frame_indifferent, unbiased;

    void add_contact_boundary(model &md, const mesh_im &mim, size_type region,
                              bool is_master, bool is_slave, bool is_unbiased,
                              const std::string &u,
                              const std::string &sigma_u,
                              const std::string &w = "") {
      std::string test_u = "Test_" + sup_previous_and_dot_to_varname(u);
      std::string test_u_group = "Test_" + sup_previous_and_dot_to_varname(u_group);
      GMM_ASSERT1(is_slave || is_master, "The contact boundary should be "
                  "either master, slave or both");
      if (is_unbiased) {
                        GMM_ASSERT1((is_slave && is_master), "The contact boundary should be "
                          "both master and slave for the unbiased version");
                        is_slave=true; is_master=true;
                       }
      const mesh_fem *mf = md.pmesh_fem_of_variable(u);
      GMM_ASSERT1(mf, "The displacement variable should be a f.e.m. one");
      GMM_ASSERT1(&(mf->linked_mesh()) == &(mim.linked_mesh()),
                  "The displacement variable and the integration method "
                  "should share the same mesh");

      if (w.size()) {
        const mesh_fem *mf2 =  md.pmesh_fem_of_variable(w);
        GMM_ASSERT1(!mf2 || &(mf2->linked_mesh()) == &(mf->linked_mesh()),
                    "The data for the sliding velocity should be defined on "
                    " the same mesh as the displacement variable");
      }

      for (size_type i = 0; i < boundaries.size(); ++i) {
        const contact_boundary &cb = boundaries[i];
        if (&(md.mesh_fem_of_variable(cb.varname_u).linked_mesh())
            == &(mf->linked_mesh()) && cb.region == region)
          GMM_ASSERT1(false, "This contact boundary has already been added");
      }
      if (is_master)
        add_master_contact_boundary_to_raytracing_transformation
          (md, transformation_name, mf->linked_mesh(), u_group, region);
      else
         add_slave_contact_boundary_to_raytracing_transformation
          (md, transformation_name, mf->linked_mesh(), u_group, region);
      
      boundaries.push_back(contact_boundary());
      contact_boundary &cb = boundaries.back();
      cb.region = region;
      cb.varname_u = u;
      if (is_slave) cb.sigma_u = sigma_u;
      cb.varname_w = w;
      cb.is_master = is_master;
      cb.is_slave = is_slave;
      cb.is_unbiased= is_unbiased;
      cb.mim = &mim;
      if (is_slave) {
        std::string n, n0, Vs, g, Y, gamma;

        gamma ="("+Nitsche_param+"/element_size)";
        n = "Transformed_unit_vector(Grad_"+u+", Normal)";
        n0 = "Transformed_unit_vector(Grad_"+w+", Normal)";

        // For deformable bodies:
        // Coulomb_friction_coupled_projection(sigma(u),
        //    Transformed_unit_vector(Grad_u, Normal),
        //    (u-Interpolate(ug,trans)-(w-Interpolate(wg,trans)))*alpha,
        //    (Interpolate(X,trans)+Interpolate(ug,trans)-X-u).
        //      Transformed_unit_vector(Grad_u, Normal), f, r)
        Y = "Interpolate(X,"+transformation_name+")";
        g = "("+Y+"+Interpolate("+u_group+","+transformation_name+")-X-"+u+")."+n;
        Vs = "("+u+"-Interpolate("+u_group+","+transformation_name+")";
        if (w.size()) {
          Vs += "-"+w+"+Interpolate("+w_group+","+transformation_name+")";
          if (frame_indifferent)
            Vs += "+("+g+")*("+n+"-"+n0+")";
        }
        Vs += ")*"+alpha;

        std::string coupled_projection_def =
          "Coulomb_friction_coupled_projection("
          + sigma_u +","+n+","+Vs+","+g+","+friction_coeff+","
          + gamma +")";

        // For regid obstacle:
        // Coulomb_friction_coupled_projection(sigma(u),
        //   Transformed_unit_vector(Grad_u, Normal), (u-w)*alpha,
        //   (Interpolate(X,trans)-X-u).Transformed_unit_vector(Grad_u,
        //                                                      Normal), f, r)
        g = "(Interpolate(X,"+transformation_name+")-X-"+u+")."+n;
        if (frame_indifferent && w.size())
          Vs = "("+u+"-"+w+"+"+g+"*("+n+"-"+n0+"))*"+alpha;
        else
          Vs = "("+u+(w.size() ? ("-"+w):"")+")*"+alpha;

        std::string coupled_projection_rig =
          "Coulomb_friction_coupled_projection("
          + sigma_u +","+n+","+Vs+","+g+","+ friction_coeff+","
          + gamma +")";

        cb.expr =
          // 0.5* for non-biaised version
          (is_unbiased ? "-0.5*" : "-")
          // -coupled_projection_def.Test_u 
          + ("Interpolate_filter("+transformation_name+","
                            +coupled_projection_def+"."+test_u+",1) ") 
          +(is_unbiased ? "":"-Interpolate_filter("+transformation_name+","
                            +coupled_projection_rig+"."+test_u+",2) ")
          // Interpolate_filter(trans,
          //                   lambda.Interpolate(Test_ug, contact_trans), 1)
          // or
          // Interpolate_filter(trans,
          //     coupled_projection_def.Interpolate(Test_ug, contact_trans), 1)
          + (is_unbiased ? "+ 0.5*" : "+ ")
          +"Interpolate_filter("+transformation_name+","
                            +coupled_projection_def +".Interpolate("+test_u_group+"," + transformation_name+"), 1)"
          +(is_unbiased ? "":"+ Interpolate_filter("+transformation_name+","
                            +coupled_projection_rig +".Interpolate("+test_u_group+"," + transformation_name+"), 2)");                  
        }
      }

    virtual void asm_real_tangent_terms(const model &md, size_type ,
                                        const model::varnamelist &,
                                        const model::varnamelist &,
                                        const model::mimlist &,
                                        model::real_matlist &,
                                        model::real_veclist &,
                                        model::real_veclist &,
                                        size_type,
                                        build_version) const {
      // GMM_ASSERT1(mims.size() == 1,
      //            "Generic linear assembly brick needs one and only one "
      //            "mesh_im"); // to be verified ...

      for (const contact_boundary &cb : boundaries) {
        if (cb.is_slave)
          md.add_generic_expression(cb.expr, *(cb.mim), cb.region);
      }
    }


    Nitsche_large_sliding_contact_brick_raytracing
    ( bool unbia,
      const std::string &Nitsche_parameter,
     const std::string &f_coeff,const std::string &ug,
     const std::string &wg, const std::string &tr,
     const std::string &alpha_ = "1", bool sym_v = false,
     bool frame_indiff = false) {
      transformation_name = tr;
      u_group = ug; w_group = wg;
      friction_coeff = f_coeff;
      alpha = alpha_;
      Nitsche_param = Nitsche_parameter;
      sym_version = sym_v;
      frame_indifferent = frame_indiff;
      unbiased = unbia;

      set_flags("Integral large sliding contact bick raytracing",
                false /* is linear*/,
                false /* is symmetric */, false /* is coercive */,
                true /* is real */, false /* is complex */);
    }

  };

  
  const std::string &transformation_name_of_Nitsche_large_sliding_contact_brick
  (model &md, size_type indbrick) {
    pbrick pbr = md.brick_pointer(indbrick);
    Nitsche_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<Nitsche_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    return p->transformation_name;
  }

  const std::string &displacement_group_name_of_Nitsche_large_sliding_contact_brick
  (model &md, size_type indbrick) {
    pbrick pbr = md.brick_pointer(indbrick);
    Nitsche_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<Nitsche_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    return p->u_group;
  }

  const std::string &sliding_data_group_name_of_Nitsche_large_sliding_contact_brick
  (model &md, size_type indbrick) {
    pbrick pbr = md.brick_pointer(indbrick);
    Nitsche_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<Nitsche_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    return p->w_group;
  }

  void add_rigid_obstacle_to_Nitsche_large_sliding_contact_brick
  (model &md, size_type indbrick, const std::string &expr, size_type N) {
    pbrick pbr = md.brick_pointer(indbrick);
    Nitsche_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<Nitsche_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");
    add_rigid_obstacle_to_raytracing_transformation
      (md, p->transformation_name, expr, N);
  }

  void add_contact_boundary_to_Nitsche_large_sliding_contact_brick
  (model &md, size_type indbrick, const mesh_im &mim, size_type region,
   bool is_master, bool is_slave, bool is_unbiased, const std::string &u,
   const std::string &sigma_u, const std::string &w) {

    pbrick pbr = md.brick_pointer(indbrick);
    Nitsche_large_sliding_contact_brick_raytracing *p
      = dynamic_cast<Nitsche_large_sliding_contact_brick_raytracing *>
      (const_cast<virtual_brick *>(pbr.get()));
    GMM_ASSERT1(p, "Wrong type of brick");

    bool found_u = false, found_sigma = false;
    for (const auto & v : p->vl) {
      if (v.compare(u) == 0) found_u = true;
      if (v.compare(sigma_u) == 0) found_sigma = true;
    }
    if (!found_u) p->vl.push_back(u);
    GMM_ASSERT1(!is_slave || sigma_u.size(),
                "You should define an expression of sigma(u) on each slave boundary");
   // if (is_slave && !found_sigma) p->vl.push_back(sigma_u);
    if (!found_u)
      md.change_variables_of_brick(indbrick, p->vl);

    std::vector<std::string> ug = md.variable_group(p->u_group);
    found_u = false;
    for (const auto &uu : ug)
      if (uu.compare(u) == 0) { found_u = true; break; }
    if (!found_u) {
      ug.push_back(u);
      md.define_variable_group(p->u_group, ug);
    }

    if (w.size()) {
      bool found_w = false;
      for (const auto &ww : p->dl)
        if (ww.compare(w) == 0) { found_w = true; break; }
      if (!found_w) { 
        p->dl.push_back(w);
        md.change_data_of_brick(indbrick, p->dl);
      }
      std::vector<std::string> wg = md.variable_group(p->w_group);
      found_w = false;
      for (const auto &ww : wg)
        if (ww.compare(w) == 0) { found_w = true; break; }
      if (!found_w) {
        wg.push_back(w);
        md.define_variable_group(p->w_group, wg);
      }
    }

    bool found_mim = false;
    for (const auto &pmim : p->ml)
      if (pmim == &mim) { found_mim = true; break; }
    if (!found_mim) {
      p->ml.push_back(&mim);
      md.change_mims_of_brick(indbrick, p->ml);
    }

    p->add_contact_boundary(md, mim, region, is_master, is_slave,is_unbiased,
                            u, sigma_u, w);
  } 

  size_type add_Nitsche_large_sliding_contact_brick_raytracing
  (model &md, bool is_unbiased, const std::string &Nitsche_param,
   scalar_type release_distance, const std::string &f_coeff, 
   const std::string &alpha, bool sym_v, bool frame_indifferent) {

    char ugroupname[50], wgroupname[50], transname[50];
    for (int i = 0; i < 10000; ++i) {
      snprintf(ugroupname, 49, "disp__group_raytracing_%d", i);
      if (!(md.variable_group_exists(ugroupname))
          && !(md.variable_exists(ugroupname)))
        break;
    }
    md.define_variable_group(ugroupname, std::vector<std::string>());

    for (int i = 0; i < 10000; ++i) {
      snprintf(wgroupname, 49, "w__group_raytracing_%d", i);
      if (!(md.variable_group_exists(wgroupname))
          && !(md.variable_exists(wgroupname)))
        break;
    }
    md.define_variable_group(wgroupname, std::vector<std::string>());

    for (int i = 0; i < 10000; ++i) {
      snprintf(transname, 49, "trans__raytracing_%d", i);
      if (!(md.interpolate_transformation_exists(transname)))
        break;
    }
    add_raytracing_transformation(md, transname, release_distance);

    model::varnamelist vl, dl;
    if (md.variable_exists(Nitsche_param)) dl.push_back(Nitsche_param);
    if (md.variable_exists(f_coeff)) dl.push_back(f_coeff);
    if (md.variable_exists(alpha)) dl.push_back(alpha);
    
    auto p = std::make_shared<Nitsche_large_sliding_contact_brick_raytracing>
      (is_unbiased, Nitsche_param , f_coeff, ugroupname, wgroupname, transname, alpha,
       sym_v, frame_indifferent);
    pbrick pbr(p);
    p->dl = dl;
    
    return md.add_brick(pbr, p->vl, p->dl, model::termlist(), model::mimlist(),
                        size_type(-1));
  }

}





  /* end of namespace getfem.                                             */
