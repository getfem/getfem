/*===========================================================================

 Copyright (C) 2004-2026 Julien Pommier, Yves Renard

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

#include "getfem/getfem_mesher.h"
#include <functional>
#include <map>

namespace getfem {

  void mesher_level_set::init_grad(void) const {
    gradient.resize(base.dim());
    for (dim_type d=0; d < base.dim(); ++d) {
      gradient[d] = base; gradient[d].derivative(d);
    }
    initialized = 1; 
  }

  void mesher_level_set::init_hess(void) const {
    if (initialized < 1) init_grad();
    hessian.resize(base.dim()*base.dim());
    for (dim_type d=0; d < base.dim(); ++d) {
      for (dim_type e=0; e < base.dim(); ++e) {
        hessian[d*base.dim()+e] = gradient[d];
        hessian[d*base.dim()+e].derivative(e);
      }
    }
    initialized = 2;
  }

  scalar_type mesher_level_set::grad(const base_node &P,
                                     base_small_vector &G) const {
    if (initialized < 1) init_grad();
    gmm::resize(G, P.size());
    for (size_type i = 0; i < P.size(); ++i)
      G[i] = bgeot::to_scalar(gradient[i].eval(P.begin()));
    return (*this)(P);
  }

  void mesher_level_set::hess(const base_node &P, base_matrix &H) const {
    if (initialized < 2) init_hess();
    gmm::resize(H, P.size(), P.size()); 
    for (size_type i = 0; i < base.dim(); ++i)
      for (size_type j = 0; j < base.dim(); ++j) {
        H(i,j) =  bgeot::to_scalar(hessian[i*P.size()+j].eval(P.begin()));
      }
  }


  //
  // Exported functions
  //

  bool try_projection(const mesher_signed_distance& dist, base_node &X,
                      bool on_surface) {
    base_small_vector G; base_node Y = X;
    scalar_type d = dist.grad(X, G), dmin = gmm::abs(d);
    size_type iter(0), count_falt(0);
    if (on_surface || d > 0.0)
      while (iter == 0 || dmin > 1e-15 || gmm::vect_dist2(X, Y) > 1e-15 ) {
        gmm::copy(X, Y);
        if (++iter > 1000) {
          GMM_WARNING4("Try projection failed, 1000 iterations\n\n");
          return false;
          // return (gmm::abs(d) < 1E-10); // is there a possibility to detect
        }         // the impossibility without making 1000 iterations ?
        gmm::scale(G, -d / std::max(1E-8, gmm::vect_norm2_sqr(G)));
        gmm::add(G, X);
//        scalar_type alpha(1);
//        scalar_type dn = dist(X);
//         while (0 && gmm::abs(dn) > 2. * gmm::abs(d) && alpha > 0.1) {
//           alpha /= 2;
//           gmm::add(gmm::scaled(G, -alpha), X);
//           dn = dist(X);
//         }
//        if (gmm::abs(alpha) < 1E-15) return (gmm::abs(d) < 1E-10);
        d = dist.grad(X, G);
        if (gmm::abs(d) >= dmin*0.95) ++count_falt;
        else { count_falt = 0; dmin = gmm::abs(d); }
        // if (count_falt > 20) return (gmm::abs(d) < 1E-10);
        if (count_falt > 20) return false;
      }
    return true;
  }
  
  // Try to find an intersection of a set of signed distance d_i.
  // Newton method on v solution to d_i(X+Gv) = 0, where the column of
  // G are the gradients of d_i. 
  bool pure_multi_constraint_projection
  (const std::vector<const mesher_signed_distance*> &list_constraints,
   base_node &X, const dal::bit_vector &cts) {
    size_type nbco = cts.card(), i(0), info, N = X.size();
    if (!nbco) return true;
    // cout << "nbco = " << nbco << endl;
    std::vector<const mesher_signed_distance*> ls(nbco);
    std::vector<scalar_type> d(nbco), v(nbco);
    gmm::lapack_ipvt ipvt(nbco);
    gmm::col_matrix<base_node> G(N, nbco);
    gmm::dense_matrix<scalar_type> H(nbco, nbco);
    base_small_vector dd(N);
    for (dal::bv_visitor ic(cts); !ic.finished(); ++ic, ++i)
      { ls[i] = list_constraints[ic]; d[i] = -(ls[i]->grad(X, G[i])); }
    base_node oldX, aux(N);
    size_type iter = 0;
    scalar_type residual(0), alpha(0), det(0);

    if (nbco == 1) {
      // cout << "one constraint" << endl;
      try_projection(*(ls[0]), X, true);
      d[0] = -(ls[0]->grad(X, G[0]));
    } else {
      do {
        oldX = X;
        det = scalar_type(0); info = 1;
        alpha = -scalar_type(1);
        
        if (nbco <= N) {
          if (nbco < N)
            gmm::mult(gmm::transposed(G), G, H);
          else
            gmm::copy(gmm::transposed(G), H);
          // cout << "H = " << H << endl;
          info = gmm::lu_factor(H, ipvt);
          det = scalar_type(1);
          for (i = 0; i < nbco; ++i) det *= H(i,i);
        }
        // cout << "G = " << G << endl;
        
        if (info || gmm::abs(det) < 1E-20) {
          dal::bit_vector cts_red = cts;
          int eliminated = 0;
          i = 0;
          for (dal::bv_visitor ic(cts); !ic.finished(); ++ic, ++i) {
            for (size_type j = 0; j < i; ++j)
              gmm::add(gmm::scaled(G[j], -gmm::vect_sp(G[j], G[i])), G[i]);
            scalar_type norm_gi = gmm::vect_norm2(G[i]);
            // cout << "norm_gi = " << norm_gi << endl;
            if (norm_gi < 1E-10)
              { cts_red[ic] = false; eliminated++; }
            else
              gmm::scale(G[i], scalar_type(1)/norm_gi);
          }
          // cout << "G after = " << G << endl;
          if (eliminated >= 1) {
            // cout << "rec call with " << eliminated << " eliminated constraints" << endl;
            pure_multi_constraint_projection(list_constraints, X, cts_red); 
            for (i = 0; i < nbco; ++i) d[i] = -(ls[i]->grad(X, G[i]));
            
            det = scalar_type(0); info = 1;
            if (nbco <= N) {
              if (nbco < N)
                gmm::mult(gmm::transposed(G), G, H);
              else
                gmm::copy(G, H);
              info = gmm::lu_factor(H, ipvt);
              det = scalar_type(1);
              for (i = 0; i < nbco; ++i) det *= H(i,i);
            }
            
          }
        }
        
        if (gmm::vect_norm2(d) > 1e-11) {
          if (info || gmm::abs(det) < 1E-20) {
            for (i = 0; i < nbco; ++i)
              try_projection(*(ls[i]), X, true);
            for (i = 0; i < nbco; ++i) d[i] = -(ls[i]->grad(X, G[i]));
          }
          else {
            gmm::lu_solve(H, ipvt, v, d);
            if (nbco < N)
              gmm::mult(G, v, dd);
            else
              gmm::copy(v, dd);
            GMM_ASSERT1(nbco <= N, "internal error");
            gmm::add(dd, X);
            for (i = 0; i < nbco; ++i) d[i] = -(ls[i]->grad(X, G[i]));
            alpha = scalar_type(1);
            if (iter > 0)
              while (gmm::vect_norm2(d) > residual && alpha > 1E-10) {
                alpha /= scalar_type(2);
                gmm::add(gmm::scaled(dd, -alpha), X);
                for (i = 0; i < nbco; ++i) d[i] = -(ls[i]->grad(X, G[i]));
              }
            if (alpha < 1E-15) break;
          }
        }
        
        ++iter;
        residual = gmm::vect_norm2(d);
        // cout << "residual = " << residual << " alpha = " << alpha;
        // cout << " gmm::vect_dist2(oldX,X) = " << gmm::vect_dist2(oldX,X) << endl;
      } while (residual > 1e-14 && (residual > 1e-11 || iter < 15)
               && iter < 200);
      // cout << "final residual = " << residual << endl;
    }
    for (i = 0; i < nbco; ++i) if (gmm::abs(d[i]) > SEPS) {
      //cout << "PURE MULTI HAS FAILED for " << cts << " nb iter = " << iter << endl;
      return false;
    }
    return true;
  }




  // return the eigenvalue of maximal abolute value for a
  // symmetric base_matrix
  static scalar_type max_vp(const base_matrix& M) {
    size_type m = mat_nrows(M);
    GMM_ASSERT1(is_hermitian(M), "Matrix is not symmetric");
    std::vector<scalar_type> eig(m);
    gmm::symmetric_qr_algorithm(M, eig);
    scalar_type emax(0);
    for (size_type i = 0; i < m; ++i) emax = std::max(emax, gmm::abs(eig[i]));
    return emax;
  }

  scalar_type curvature_radius_estimate(const mesher_signed_distance &dist,
                                        base_node X, bool proj) {  
    if (proj) try_projection(dist, X, true);
    base_small_vector V;
    base_matrix H;
    dist.grad(X, V);
    dist.hess(X, H);
    return gmm::vect_norm2(V) / std::max(1E-10, max_vp(H));
  }

  scalar_type min_curvature_radius_estimate
  (const std::vector<const mesher_signed_distance*> &list_constraints,
   const base_node &X, const dal::bit_vector &cts, size_type hide_first) {
    scalar_type r0 = 1E+10;
    for (dal::bv_visitor j(cts); !j.finished(); ++j) 
      if (j >= hide_first) {
      scalar_type r
        = curvature_radius_estimate(*(list_constraints[j]), X);
      r0 = std::min(r, r0);
    }
    return r0;
  }


  //
  // local functions
  //


  // The square of the Frobenius condition number of M (n x n), or -1 if M
  // is singular for the computer (a flat element: its inversion may fail
  // with some LU factorizations, and the mesher must not stop there).
  template <typename MAT> scalar_type
  safe_Frobenius_condition_number_sqr(const MAT& M) {
    size_type n = mat_ncols(M);
    base_matrix B(n,n);
    gmm::mult(gmm::transposed(M), M, B);
    scalar_type trB = gmm::mat_trace(B);
    scalar_type det = bgeot::lu_inverse(&(*(B.begin())), n, false);
    if (!(gmm::abs(det) > scalar_type(0))) return scalar_type(-1);
    scalar_type r = trB * gmm::abs(gmm::mat_trace(B));
    return std::isfinite(r) ? r : scalar_type(-1);
  }

  // Its gradient; zero for a singular M (no direction to improve it).
  template <typename MAT, typename MAT2> void
  Frobenius_condition_number_sqr_gradient(const MAT& M, MAT2& G) { 
    typedef typename gmm::linalg_traits<MAT>::value_type T;
    typedef typename gmm::number_traits<T>::magnitude_type R;
    
    size_type n = mat_ncols(M);
    gmm::dense_matrix<T> B(n,n), C(n,n);
    gmm::mult(gmm::transposed(M), M, B);
    R trB = gmm::mat_trace(B);
    R det = bgeot::lu_inverse(&(*(B.begin())), n, false);
    if (!(gmm::abs(det) > R(0))) { gmm::clear(G); return; }
    R trBinv = gmm::mat_trace(B);
    gmm::mult(B,B,C);
    gmm::mult(gmm::scaled(M, T(-2)*trB), C, G);
    gmm::add(gmm::scaled(M, T(2)*trBinv), G);
  }


  struct pt_attribute {
    bool fixed;
    dal::bit_vector constraints;
    bool operator<(const pt_attribute &other) const {
      if (fixed && !other.fixed) return true;
      else if (!fixed && other.fixed) return false;
      else {
        if (constraints.last_true() > other.constraints.last_true())
          return false;
        else if (constraints.last_true() < other.constraints.last_true())
          return true;
        else if (constraints.card() > other.constraints.card()) return true;
        else if (constraints.card() < other.constraints.card()) return false;
        else for (dal::bv_visitor i1(constraints), i2(other.constraints);
                  !i1.finished(); ++i1, ++i2) {
          if (size_type(i1) < size_type(i2)) return true;
          else if (size_type(i1) > size_type(i2)) return false;
        }
      }
      return false;
    }
  };

  struct mesher {
    pmesher_signed_distance dist;
    const mesher_virtual_function& edge_len;
    bool uniform_size;          // edge_len is constant (1): the plain grid
    scalar_type h0, dist_point_hull, boundary_threshold_flatness;
    size_type N, K, iter_max, iter_wtcc;
    int prefind, noisy;
    base_node bounding_box_min, bounding_box_max;
    base_vector L, L0;

    std::vector<base_node> pts, pts_prev;
    std::vector<const pt_attribute*> pts_attr;
    std::set<pt_attribute> attributes_set;
    gmm::dense_matrix<size_type> t;    
    
    scalar_type ptol, ttol, L0mult, deltat, geps, deps;

    std::vector<const mesher_signed_distance*> constraints;

    gmm::dense_matrix<scalar_type> W;
    bgeot::mesh_structure edges_mesh;
    // only the boundary is kept (the outer faces of the mesh)
    bool surface;

    std::vector<size_type> attracted_points;
    std::vector<base_node> attractor_points;

    mesher(size_type K_,
           const pmesher_signed_distance &dist_, 
           const mesher_virtual_function &edge_len_, 
           scalar_type h0_,
           mesh &m, const std::vector<base_node> &fixed_points,
           int noise, size_type itm, int pref,
           scalar_type dph, scalar_type btf, bool surface_ = false)
      : dist(dist_), edge_len(edge_len_), surface(surface_),
        uniform_size(dynamic_cast<const mvf_constant *>(&edge_len_) != nullptr),
        dist_point_hull(dph),
        boundary_threshold_flatness(btf), iter_max(itm), prefind(pref),
        noisy(noise) {
      if (noise == -1) noisy = gmm::traces_level::level() - 2;
      K=K_; h0=h0_;
      ptol = 0.0025;
      ttol = .1;
      dist->bounding_box(bounding_box_min,bounding_box_max);
      N = bounding_box_min.size();
      if (N == 2) { 
        L0mult = 1.2; deltat = .2; geps = .001*h0; 
      } else {
        L0mult=1+0.4/pow(scalar_type(2),scalar_type(N-1));
        deltat=.1; geps=1e-1*h0;
      }
      deps=sqrt(1e-8)*h0;
      dist->register_constraints(this->constraints);

      bgeot::pgeometric_trans pgt = bgeot::simplex_geotrans(N,1);
      gmm::resize(W,N,N);
      base_matrix G(N,N+1); 
      vectors_to_base_matrix(G,
            bgeot::equilateral_simplex_of_reference(dim_type(N))->points());
      gmm::mult(G, bgeot::geotrans_precomp(pgt, pgt->convex_ref()->pspt(),
					   0)->grad(0), W);
      bgeot::lu_inverse(&(*(W.begin())), N);
      do_build_mesh(m,fixed_points);
    }

    template<class TAB> scalar_type simplex_quality(const TAB &ppts) {
      base_matrix G(N,N), GW(N, N);
      for (size_type i=0; i < N; ++i) {
        base_node P = ppts[i+1] - ppts[0];
        std::copy(P.const_begin(), P.const_begin()+N, G.begin()+i*N);
      }
      gmm::mult(G, W, GW);
      return gmm::abs(1./gmm::condition_number(GW));
    }

    scalar_type worst_element, best_element;
    
    scalar_type fbcond_cost_function(const base_vector &c) {
      unsigned nbt = unsigned(gmm::mat_ncols(t));
      scalar_type cost = 0;
      base_matrix S(N,N), SW(N,N);
      worst_element = 1.; best_element = 1E40;
      for (unsigned i=0; i < nbt; ++i) {
        for (size_type j=0; j < N; ++j) {
          for (size_type k=0; k < N; ++k) {
            S(k,j) = c[t(j+1,i)*N+k] - c[t(0,i)*N+k];
          }
        }
        gmm::mult(S,W,SW);
        scalar_type qual = (bgeot::lu_det(&(*(SW.begin())), N) < 1E-16)
          ? scalar_type(-1) : safe_Frobenius_condition_number_sqr(SW);
        if (qual < 0) cost += 1e30;
        else {
          cost += qual;
          worst_element = std::max(worst_element, qual / scalar_type(N*N));
          best_element = std::min(best_element, qual / scalar_type(N*N));
        }
      }
      return cost / scalar_type(N * N);
    }

    void fbcond_cost_function_derivative(const base_vector& c,
                                         base_vector &grad) {
      gmm::clear(grad);
      base_matrix Dcond(N,N), G(N,N), S(N,N), SW(N,N);
      unsigned nbt = unsigned(gmm::mat_ncols(t));
      
      for (unsigned i=0; i < nbt; ++i) {
        for (size_type j=0; j < N; ++j) {
          for (size_type k=0; k < N; ++k) {
            S(k,j) = c[t(j+1,i)*N+k] - c[t(0,i)*N+k];
          }
        }
        gmm::mult(S,W,SW);
        Frobenius_condition_number_sqr_gradient(SW,Dcond);
        gmm::mult(Dcond, gmm::transposed(W), G);
        // gmm::mult(W, gmm::transposed(Dcond), G);
        for (size_type j=0; j < N; ++j) {
          for (size_type k=0; k < N; ++k) {
            grad[t(j+1,i)*N+k] += G(k,j);
            grad[t(0,i)*N+k] -= G(k,j);
          }
        }
      }
      for (unsigned i=0; i < pts.size(); ++i) {
        const dal::bit_vector &cts = pts_attr[i]->constraints;
        if (pts_attr[i]->fixed || cts.card() >= N
            || (cts.card() && !slide)) {
          for (size_type k=0; k < N; ++k) grad[i*N+k] = 0;
        } else if (cts.card()) {
          // a point on the boundary slides on its constraints: the gradient
          // is projected on their tangent space (Gram-Schmidt on the normals)
          std::vector<base_small_vector> nn;
          base_small_vector n(N), g(N);
          base_node P(N);
          for (size_type k=0; k < N; ++k) P[k] = c[i*N+k];
          for (dal::bv_visitor ic(cts); !ic.finished(); ++ic) {
            constraints[ic]->grad(P, n);
            for (const auto &e : nn)
              gmm::add(gmm::scaled(e, -gmm::vect_sp(n, e)), n);
            scalar_type no = gmm::vect_norm2(n);
            if (no > 1e-12) { n /= no; nn.push_back(n); }
          }
          for (size_type k=0; k < N; ++k) g[k] = grad[i*N+k];
          for (const auto &e : nn)
            gmm::add(gmm::scaled(e, -gmm::vect_sp(g, e)), g);
          for (size_type k=0; k < N; ++k) grad[i*N+k] = g[k];
        }
      }
      gmm::scale(grad, scalar_type(1) / scalar_type(N * N));
      
    }

    struct fbcond_cost_function_object {
      mesher &m;
      fbcond_cost_function_object(mesher &m_) : m(m_) {}
      scalar_type operator()(const base_vector& c) const
      { return m.fbcond_cost_function(c); }
    };

    struct fbcond_cost_function_derivative_object {
      mesher &m;
      fbcond_cost_function_derivative_object(mesher &m_) : m(m_) {}
      void operator()(const base_vector& c, base_vector &grad) const
      { m.fbcond_cost_function_derivative(c, grad); }
    };

    // in optimize_quality, the points on the boundary slide on it (in 3D)
    bool slide = false;

    void optimize_quality() {
      slide = (N >= 3);

      size_type nbt = gmm::mat_ncols(t);

      if (noisy > 0) cout << "Quality post-optimization\n";
      base_vector X(pts.size() * N);
      for (unsigned i=0; i < pts.size(); ++i)
        gmm::copy_n(pts[i].const_begin(), N, X.begin() + i*N);

      base_matrix S(N,N), SW(N,N);
      for (unsigned i=0; i < nbt; ++i) {
        for (size_type j=0; j < N; ++j) {
          for (size_type k=0; k < N; ++k) {
            S(k,j) = X[t(j+1,i)*N+k] - X[t(0,i)*N+k];
          }
        }
        if (bgeot::lu_det(&(*(S.begin())), N) < 0) {
          std::swap(t(0,i), t(1,i));
          for (size_type j=0; j < N; ++j) {
            for (size_type k=0; k < N; ++k) {
              S(k,j) = X[t(j+1,i)*N+k] - X[t(0,i)*N+k];
            }
          }
        }
        if (noisy > 0 && gmm::abs(bgeot::lu_det(&(*(S.begin())), N)) < 1e-10)
          cout << "Element " << i << " is very bad, det = "
               << gmm::abs(lu_det(S)) << "\n";
        gmm::mult(S,W,SW);
      }
      
      if (noisy > 0) {     
        cout << "Initial quality: "
             << fbcond_cost_function(X)/scalar_type(nbt);
        cout << ", best element: " << sqrt(best_element)
             << " worst element: " << sqrt(worst_element) << endl;      
      }  
      base_vector X0(X);
      scalar_type cost0 = fbcond_cost_function(X);
      gmm::iteration iter; iter.set_noisy(noisy-1); iter.set_maxiter(1000);
      iter.set_resmax(5E-2*sqrt(scalar_type(nbt)));
      gmm::bfgs(fbcond_cost_function_object(*this), 
                fbcond_cost_function_derivative_object(*this),
                X, 10, iter, 0, 0.001, float(gmm::mat_ncols(t)));

      // the points on the boundary are put back on their constraints (a
      // point which cannot is not moved)
      for (unsigned i=0; slide && i < pts.size(); ++i) {
        const dal::bit_vector &cts = pts_attr[i]->constraints;
        if (pts_attr[i]->fixed || cts.card() == 0 || cts.card() >= N)
          continue;
        base_node P(N), P0(N);
        for (size_type k=0; k < N; ++k) { P[k] = X[i*N+k]; P0[k] = X0[i*N+k]; }
        bool ok_pt = pure_multi_constraint_projection(P, cts)
          && gmm::abs((*dist)(P)) <= 1e-8*h0;
        // nor nearer to another constraint (an edge of the boundary) than
        // h0/10, when it was not
        for (size_type ic = 0; ok_pt && ic < constraints.size(); ++ic)
          if (!cts.is_in(ic)) {
            scalar_type dn = gmm::abs((*(constraints[ic]))(P));
            if (dn < h0/10 && dn < gmm::abs((*(constraints[ic]))(P0)))
              ok_pt = false;
          }
        if (!ok_pt) P = P0;
        for (size_type k=0; k < N; ++k) X[i*N+k] = P[k];
      }

      // The optimization can diverge (an almost flat element gives an
      // almost infinite gradient): its result is kept only if it improves
      // the cost and moves no point by more than h0.
      bool ok = (fbcond_cost_function(X) <= cost0);
      for (unsigned i=0; ok && i < pts.size(); ++i) {
        scalar_type d2 = 0;
        for (size_type k=0; k < N; ++k)
          d2 += gmm::sqr(X[i*N+k] - X0[i*N+k]);
        if (!(d2 <= h0*h0)) ok = false;
      }
      if (!ok) {
        if (noisy > 0) cout << "Quality post-optimization rejected\n";
        gmm::copy(X0, X);
      }

      if (noisy > 0) cout << "Final quality: "
                          << fbcond_cost_function(X)/scalar_type(nbt)
                          << ", best element: " << sqrt(best_element)
                          << " worst element: " << sqrt(worst_element) << endl;

      for (unsigned i=0; i < pts.size(); ++i)
        gmm::copy_n(X.begin() + i*N, N, pts[i].begin());      
    }

    void delete_element(size_type ic) {
      if (ic != gmm::mat_ncols(t)-1) {
        for (size_type k=0; k < N+1; ++k)
          std::swap(t(k,ic), t(k,gmm::mat_ncols(t)-1));
      }
      t.resize(N+1,gmm::mat_ncols(t)-1);
    }

    scalar_type quality_of_element(size_type i) {
      return simplex_quality(gmm::index_ref_iterator
                             (pts.begin(), gmm::mat_col(t,i).begin()));
    }

    void control_mesh_surface(void) {
        mesh m;
        adapt_mesh(m, 1);
        dal::bit_vector ii = m.convex_index(), points_to_project;
        size_type ic, ipt;        
        for (ic << ii; ic != size_type(-1); ic << ii) {
          for (short_type f = 0; f <= N; ++f) {
            if (!m.is_convex_having_neighbor(ic,f)) {
              for (unsigned i = 0; i < N; ++i) {
                ipt = m.ind_points_of_face_of_convex(ic, f)[i];
                if (pts_attr[ipt]->constraints.card() == 0)
                  points_to_project.add(ipt);
                else if ((*dist)(pts[ipt]) < -1e-2) 
                  cout << "WARNING, point " << ipt 
                       << " incoherent !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!";
              }
            }
          }
        }
        if (points_to_project.card()) {
          iter_wtcc = 0;
          if (noisy > 1)
            cout << "points to project : " << points_to_project << endl;
          ii = points_to_project;
          for (ipt << ii; ipt != size_type(-1); ipt << ii)
            surface_projection_and_update_constraints(ipt);
        }
    }

    void suppress_flat_boundary_elements(void) {
      size_type nb_deleted = 0;
      do {
        mesh m;
        adapt_mesh(m, 1);
        std::vector<base_small_vector> normals;
        dal::bit_vector ii = m.convex_index();
        dal::bit_vector flat_bound_elemnts;
        size_type ic;
        
        for (ic << ii; ic != size_type(-1); ic << ii) {
          scalar_type max_flatness = -2.0;
          normals.resize(0);
          for (short_type f = 0; f <= N; ++f) {
            if (!m.is_convex_having_neighbor(ic,f)) {
              if (quality_of_element(ic) < 1E-8) max_flatness = 1E-8;
              else {
                base_small_vector n = m.normal_of_face_of_convex(ic, f);
                normals.push_back(n / gmm::vect_norm2(n));
              }
            }
          }
          
          if (noisy > 1 && max_flatness != -2.0)
            cout << "flatness of element " << ic << " : " << max_flatness;
          if (normals.size() >= 2) {
            if (noisy > 1) cout << "flatness of element " << ic << " : ";
            
            for (unsigned i = 1; i < normals.size(); ++i)
              for (unsigned j = 0; j < i; ++j) {
                scalar_type flatness=1.0-gmm::vect_sp(normals[i], normals[j]);
                max_flatness = std::max(max_flatness, flatness);
                if (noisy > 1) cout << flatness << " ";
              }
          }
          // an element having a vertex inside the domain is kept: its
          // removal would leave a hole
          bool inner_vertex = false;
          for (short_type k = 0; k <= N; ++k)
            if (pts_attr[m.ind_points_of_convex(ic)[k]]->constraints.card()
                == 0) inner_vertex = true;
          if (max_flatness < boundary_threshold_flatness
              && max_flatness!=-2.0 && !inner_vertex) {
            flat_bound_elemnts.add(ic); 
            if (noisy > 1) cout << " -> deleting";
          }
          if ((normals.size() >= 2 || max_flatness != -2.0) && noisy > 1)
            cout << endl;
          
        }
        ii = flat_bound_elemnts; nb_deleted = flat_bound_elemnts.card();
        for (ic = ii.take_last(); ic != size_type(-1); ic = ii.take_last())
          delete_element(ic);
      } while (nb_deleted > 0);
    }
    

    bool try_projection(base_node &X)
    { return getfem::try_projection(*dist, X); }

    void projection(base_node &X) {
      base_small_vector G(X.size());
      scalar_type d = dist->grad(X, G);
      size_type it(0);
      if (d > 0.0)
        while (gmm::abs(d) > 1e-10) {
          ++it;
          GMM_ASSERT1(it <= 10000, "Object empty, or bad signed distance");
//           cout << "iter " << it << " X = " << X << " dist = " << d << 
//             " grad = " << G << endl;
          gmm::add(gmm::scaled(G, -d / gmm::vect_norm2_sqr(G)), X);
          d = dist->grad(X, G);
        }
    }
    
    void surface_projection(base_node &X) { 
      base_small_vector G;
      scalar_type d = dist->grad(X, G);
      size_type it(0);
      while (gmm::abs(d) > 1e-10) {
        ++it;
        GMM_ASSERT1(it <= 10000, "Object empty, or bad signed distance X="
                    << X << ", G=" << G << " d = " << d);
//          if (it > 9980) 
//           cout << "iter " << it << " X = " << X << " dist = " << d << 
//              " grad = " << G << endl;
        gmm::add(gmm::scaled(G, -d / gmm::vect_norm2_sqr(G)), X);
        d = dist->grad(X, G);
      }
    }

    void projection(base_node &X, dal::bit_vector& bv)
    { projection(X); bv.clear(); (*dist)(X,bv); }

    void constraint_projection(base_node &X, size_type cnum) {
      base_small_vector G;
      scalar_type d = constraints[cnum]->grad(X, G);
      while (gmm::abs(d) > 1e-10) {
        gmm::add(gmm::scaled(G, -d / gmm::vect_norm2_sqr(G)), X);
        d=constraints[cnum]->grad(X, G);
      }
    }

    bool pure_multi_constraint_projection(base_node &X,
                                          const dal::bit_vector &cts) {
      getfem::pure_multi_constraint_projection(constraints, X, cts);

//       base_node oldX;
//       size_type cnt = 0;
//       do {     
//         oldX = X;
//         for (dal::bv_visitor ic(cts); !ic.finished(); ++ic)
//           constraint_projection(X,ic);
//         ++cnt;
//       } while (cts.card() && gmm::vect_dist2(oldX,X) > 1e-14 && cnt < 1000);
//       if (cnt >= 1000) return false;
//       if (cts.card()) {
      dal::bit_vector ct2;
      (*dist)(X, ct2);
      return ct2.contains(cts);
//       }
//       return true;
    }

    bool multi_constraint_projection(base_node &X,
                                     const dal::bit_vector &cts) {
      if (!(cts.card())) { projection(X); return true; }
      else {
        base_node oldX;
        size_type cnt = 0;
        do {     
          oldX = X;
          for (dal::bv_visitor ic(cts); !ic.finished(); ++ic)
            constraint_projection(X,ic);
          projection(X);
          ++cnt;
        } while (gmm::vect_dist2(oldX,X) > 1e-14 && cnt < 1000);
        if (cnt >= 1000) return false;
        dal::bit_vector ct2;
        (*dist)(X, ct2);
        return ct2.contains(cts);
      }
    }

    void tangential_displacement(base_small_vector &X,
                                 const dal::bit_vector &cts) {
      base_small_vector G;
      base_matrix normals(N, cts.card());
      size_type cnt = 0;
      for (dal::bv_visitor ic(cts); !ic.finished(); ++ic) {
        constraints[ic]->grad(X, G);
        gmm::copy(G, gmm::mat_col(normals, cnt));
        for (size_type k=0; k < cnt; ++k) {
          gmm::add(gmm::scaled(gmm::mat_col(normals, k),
                               -gmm::vect_sp(gmm::mat_col(normals,k),
                                             gmm::mat_col(normals,cnt))),
                   gmm::mat_col(normals,cnt));
          scalar_type n = gmm::vect_norm2(gmm::mat_col(normals, cnt));
          if (n < 1e-8) continue;
          gmm::scale(gmm::mat_col(normals, cnt), 1./n);
          gmm::add(gmm::scaled(gmm::mat_col(normals, cnt),
                               -gmm::vect_sp(X,gmm::mat_col(normals, cnt))),X);
          ++cnt;
        }
      }
    }

    const pt_attribute* get_attr(bool fixed, const dal::bit_vector &bv) {
      pt_attribute a; 
      a.fixed = fixed;
      a.constraints = bv; 
      return &(*attributes_set.insert(a).first);
    }

    void surface_projection_and_update_constraints(size_type ip) { 
      surface_projection(pts[ip]);
      dal::bit_vector new_cts;
      (*dist)(pts[ip], new_cts);
      pts_attr[ip] = get_attr(pts_attr[ip]->fixed, new_cts);
    }

    bool frozen = false; // the constraints of the points do not change
    bool features_sampled = false;

    void project_and_update_constraints(size_type ip) {
      const dal::bit_vector& cts = pts_attr[ip]->constraints;
      if (frozen) {
        if (cts.card()) {
          base_node P = pts[ip];
          if (pure_multi_constraint_projection(P, cts)
              || gmm::abs((*dist)(P)) < 1e-8*h0) { pts[ip] = P; return; }
          // the constraints are no more the right ones (two coincident
          // constraints of which one is not on the boundary any more):
          // the point is projected on the boundary, with its new constraints
          P = pts[ip];
          if (try_projection(P)) {
            dal::bit_vector new_cts;
            (*dist)(P, new_cts);
            if (new_cts.card()) {
              pts[ip] = P;
              pts_attr[ip] = get_attr(pts_attr[ip]->fixed, new_cts);
            }
          }
        }
        return;
      }
      dal::bit_vector new_cts;
      multi_constraint_projection(pts[ip], cts);
      (*dist)(pts[ip], new_cts);
      // the edges and corners are sampled: a point stays on at most one
      // constraint, except on a seam of tangent constraints (which is not
      // a sharp edge)
      if (features_sampled && new_cts.card() > 1 && !cts.contains(new_cts)
          && independent_normals(pts[ip], new_cts)) {
        if (cts.card()) {
          base_node P = pts[ip];
          if (pure_multi_constraint_projection(P, cts)) pts[ip] = P;
          return;
        }
        // an inner point which went out near an edge is put back inside
        base_small_vector g(N);
        dist->grad(pts[ip], g);
        scalar_type ng = gmm::vect_norm2(g);
        if (ng > 1e-12)
          pts[ip] -= (scalar_type(0.3) * local_h(pts[ip]) / ng) * g;
        return;
      }
      if (noisy > 1 && !new_cts.contains(cts)) {
        cout << "Point #" << ip << " has been downgraded from "
             << cts << " to " << new_cts << endl;
      }
      else if (noisy > 1 && new_cts.card() > cts.card()) {
        cout << "Point #" << ip << " has been upgraded from " 
             << cts << " to " << new_cts << endl;
      }
      if (new_cts != cts) {
        pts_attr[ip] = get_attr(pts_attr[ip]->fixed, new_cts);
        iter_wtcc = 0;
      }
      
    }
    
    template <class VECT> void move_carefully(size_type ip, const VECT &VV) {
      base_node V(N); gmm::copy(VV, V);
//       if (pts_attr[ip]->constraints.card() != 0) {
//         base_small_vector grad;
//      dist->grad(pts[ip], grad);
//         scalar_type r = gmm::vect_norm2_sqr(grad);
//         gmm::add(gmm::scaled(grad, -gmm::vect_sp(V, grad) / r), V);
//       }
      scalar_type norm = gmm::vect_norm2(V);
      if (norm > h0/scalar_type(4)) V *= h0 / (scalar_type(4) * norm);
      if (frozen && pts_attr[ip]->constraints.card() == 0) {
        // an inner point stays inside, at h0/20 at least from the boundary
        base_node P(N);
        for (size_type j = 0; j < 6; ++j, V /= scalar_type(2)) {
          P = pts[ip] + V;
          if ((*dist)(P) < -h0/20) { pts[ip] = P; break; }
        }
        return;
      }
      if (features_sampled && pts_attr[ip]->constraints.card() == 1) {
        // a point of a face does not come nearer than 0.3 h to an edge
        size_type c = pts_attr[ip]->constraints.first_true();
        scalar_type r = 0.3 * local_h(pts[ip]);
        base_node P(N), P0 = pts[ip];
        for (size_type j = 0; j < 4; ++j, V /= scalar_type(2)) {
          pts[ip] = P0 + V;
          project_and_update_constraints(ip);
          bool near = false;
          for (size_type k = 0; k < constraints.size() && !near; ++k) {
            if (k == c) continue;
            scalar_type dk = gmm::abs((*(constraints[k]))(pts[ip]));
            if (dk >= r || dk >= gmm::abs((*(constraints[k]))(P0))) continue;
            P = pts[ip];
            dal::bit_vector ck; ck.add(c); ck.add(k);
            if (on_feature(P, ck) && gmm::vect_dist2(P, pts[ip]) < r)
              near = true;
          }
          if (!near) return;
        }
        pts[ip] = P0;
        return;
      }
      gmm::add(V, pts[ip]);
      project_and_update_constraints(ip);
    }

     template <class VECT> void move_carefully(const VECT &V) {
       scalar_type norm_max(0), lambda(1);
       size_type npt = gmm::vect_size(V) / N;
       for (size_type i = 0; i < npt; ++i)
         norm_max = std::max(norm_max, gmm::vect_norm2
                             (gmm::sub_vector(V, gmm::sub_interval(i*N, N))));
       if (norm_max > h0/scalar_type(3.7))
                lambda = h0 / (scalar_type(3.7) * norm_max);
       
       for (size_type i = 0; i < npt; ++i)
                move_carefully(i, gmm::scaled(gmm::sub_vector
                                       (V, gmm::sub_interval(i*N, N)),lambda));
     }

    void distribute_points_regularly(const std::vector<base_node>
                                     &fixed_points) {
      size_type nbpt = 1;
      std::vector<size_type> gridnx(N);
      mesh m;
      base_node eff_boxmin(N), eff_boxmax(N);
      bool eff_box_init = false;

      for (size_type i=0; i < N; ++i) 
        h0 = std::min(h0, bounding_box_max[i] - bounding_box_min[i]);
      GMM_ASSERT1(h0 >= 1E-10, "h0 = " << h0 << " too small, aborting.");

      // In 3D, the cubic grid is the worst starting point for Delaunay: the
      // eight vertices of each cell are on a sphere, the triangulation is
      // degenerate and the flat tetrahedra which are removed leave cracks
      // (non conforming faces) where the points do not move. A body
      // centered cubic grid (the centers of the cells are added) has a
      // unique Delaunay triangulation, with well shaped tetrahedra. The
      // spacing 2^(1/3)*h0 keeps the density of points of the cubic grid.
      bool bcc = (N == 3);
      for (size_type i=0; i < N; ++i) {
        scalar_type h = h0;
        if (N == 2 && i == 1) h = sqrt(3.)/2. * h0;
        if (bcc) h = cbrt(2.) * h0;
        scalar_type nx = (bounding_box_max[i]-bounding_box_min[i])/h;
        // the grid is coarser in 3D: rounded rather than truncated
        gridnx[i] = 1 + (bcc ? std::max(size_type(1), size_type(nx + 0.5))
                             : size_type(nx));
        nbpt *= gridnx[i];
      }

      /* build the regular grid and filter points outside */
      for (size_type i=0; i < fixed_points.size(); ++i) {
        if ((*dist)(fixed_points[i]) < geps &&
            m.search_point(fixed_points[i]) == size_type(-1)) {
          m.add_point(fixed_points[i]); 
          pts.push_back(fixed_points[i]); 
          pts_attr.push_back(get_attr(true,dal::bit_vector()));
        }
        else if (noisy > 0)
          cout << "Removed duplicate fixed point: "<<fixed_points[i]<<"\n";
      }
      base_node Q(N);
      // a candidate point P, snapped to the constraints (the boundary) when
      // it is closer to them than about the local spacing hl
      auto add_candidate = [&](const base_node &P, scalar_type hl) {
        dal::bit_vector co;
        if ((prefind == 1 && (*dist)(P) < 0) || prefind == 2) {
          for (size_type k = 0; k < constraints.size() && co.card() < N; ++k) {
            gmm::copy(P, Q);
            if (gmm::abs((*(constraints[k]))(Q)) < hl) {
              constraint_projection(Q, k);
              if ((*dist)(Q) > -geps &&
                  (gmm::vect_dist2(P, Q) < hl / scalar_type(2))) co.add(k);
            }
          }
        }
        gmm::copy(P, Q);
        if (co.card() > 0) {
          bool ok = pure_multi_constraint_projection(Q, co);
          if (!ok || gmm::abs((*dist)(Q)) > geps) { gmm::copy(P, Q); co.clear(); }
        }

        if (prefind == 3) {
          try_projection(Q);
        }

        if ((*dist)(Q) < geps) {
          if (m.search_point(Q) == size_type(-1)) {
            //cout << "adding point : " << Q << endl;
            if (!eff_box_init)
              { eff_boxmin = eff_boxmax = Q; eff_box_init = true; }
            else for (size_type k = 0; k < N; ++k) {
              eff_boxmin[k] = std::min(eff_boxmin[k], Q[k]);
              eff_boxmax[k] = std::max(eff_boxmax[k], Q[k]);
            }
            m.add_point(Q); pts.push_back(Q);
            pts_attr.push_back(get_attr(false, co));
          }
        }
      };

      // where the size function is below 1, the cell of a point of the grid
      // gets a finer grid of n^N points, each one kept with the probability
      // that gives the density of the size (as in distmesh): deterministic
      unsigned long rnd = 12345;
      auto uniform = [&rnd]() {
        rnd = (rnd * 6364136223846793005UL + 1442695040888963407UL);
        return scalar_type((rnd >> 11) & ((1UL << 52) - 1)) / scalar_type(1UL << 52);
      };
      std::vector<scalar_type> cell(N);
      for (size_type k = 0; k < N; ++k)
        cell[k] = (gridnx[k] > 1) ? (bounding_box_max[k] - bounding_box_min[k])
                                    / scalar_type(gridnx[k]-1) : h0;
      size_type nmax = (N <= 2) ? 64 : 24;
      base_node P(N), R(N);
      for (size_type i=0; i < (bcc ? 2*nbpt : nbpt); ++i) {
        bool center = (i >= nbpt), skip = false;
        for (size_type k=0, r = (center ? i - nbpt : i); k < N; ++k) {
          unsigned p =  unsigned(r % gridnx[k]);
          P[k] = p * (bounding_box_max[k] - bounding_box_min[k]) /
            scalar_type((gridnx[k]-1)) + bounding_box_min[k];
          if (N==2 && k==0 && ((r/gridnx[0])&1)==1) P[k] += h0/2;
          if (center) {
            P[k] += cell[k] / scalar_type(2);
            if (p+1 == gridnx[k]) skip = true;
          }
          r /= gridnx[k];
        }
        if (skip) continue;
        scalar_type f = uniform_size ? scalar_type(1) : edge_len(P);
        if (f >= scalar_type(0.999)) { add_candidate(P, h0); continue; }
        if ((*dist)(P) > h0 * scalar_type(N)) continue;   // far out of the domain
        size_type n = std::min(nmax, size_type(std::ceil(scalar_type(1) / std::max(f, scalar_type(1e-12)))));
        size_type nsub = 1;
        for (size_type k = 0; k < N; ++k) nsub *= n;
        for (size_type j = 0; j < nsub; ++j) {
          for (size_type k = 0, r = j; k < N; ++k) {
            R[k] = P[k] + cell[k] * ((scalar_type(r % n) + scalar_type(0.5)) / scalar_type(n)
                                     - scalar_type(0.5));
            r /= n;
          }
          scalar_type fr = std::max(edge_len(R), scalar_type(1e-12));
          scalar_type keep = pow(scalar_type(1) / (scalar_type(n) * fr), scalar_type(N));
          if (keep >= scalar_type(1) || uniform() < keep)
            add_candidate(R, h0 * std::max(fr, scalar_type(1) / scalar_type(n)));
        }
      }
      if (noisy > 0) cout << "effective bounding box : " << eff_boxmin << " : " << eff_boxmax << endl;
      if (prefind == 3) {
        h0 = std::min(h0, gmm::vect_dist2(eff_boxmin, eff_boxmax)
                      / scalar_type(2));
      }
    }

    void add_point_hull(void) { 
      if (dist_point_hull > 0) {
        size_type nbpt = pts.size(), nbadd(0);
        base_node P, Q;
        base_small_vector V;
        for (unsigned i=0; i < nbpt; ++i) {
          if (pts_attr[i]->constraints.card()) {
            P = pts[i];
            dist->grad(P, V);
            scalar_type d = gmm::vect_norm2(V);
            if (d > 0) {
              P += V * (dist_point_hull*h0/d);
              if ((*dist)(P)*sqrt(scalar_type(N)) > dist_point_hull*h0) {
                Q = P;
                // (the projection may fail far from the object, for a
                // signed distance which is only approximate there)
                if (getfem::try_projection(*dist, Q)
                    && gmm::vect_dist2(P, Q) > dist_point_hull*h0/scalar_type(2))
                  { pts.push_back(P); ++nbadd; }
              }
            }
          }
        }
        if (noisy > 1) cout << "point hull: " << nbadd << " points added\n";
      }
    }


    scalar_type pts_dist_max(const std::vector<base_node> &A, 
                      const std::vector<base_node> &B) {
      scalar_type dist_max = 0;
      for (size_type i=0; i < pts.size(); ++i) 
        dist_max = std::max(dist_max, gmm::vect_dist2_sqr(A[i],B[i]));
      return sqrt(dist_max);
    }

    struct cleanup_points_compare {
      const std::vector<base_node> &pts;
      const std::vector<const pt_attribute*> &attr;
      cleanup_points_compare(const std::vector<base_node> &pts_, 
                             const std::vector<const pt_attribute*> &attr_)
        : pts(pts_), attr(attr_) {}
      bool operator()(size_type a, size_type b) {
        // compare the attributes, not their addresses: the order (hence the
        // mesh) must not depend on where they happen to be allocated
        if (attr[a] != attr[b]) return *(attr[a]) < *(attr[b]);
        return pts[a] < pts[b];
      }
    };
    void cleanup_points() {
      std::vector<size_type> idx(pts.size());
      for (size_type i=0; i < idx.size(); ++i) idx[i] = i;
   
      std::sort(idx.begin(), idx.end(), cleanup_points_compare(pts,pts_attr));
      bgeot::kdtree tree;
      bgeot::kdtree_tab_type neighbors;
      dal::bit_vector keep_pts; keep_pts.add(0,idx.size());
      for (size_type i=0, i0=0; i < idx.size(); ++i) {
        const base_node &P = pts[idx[i]];
        const pt_attribute *a = pts_attr[idx[i]];
        tree.add_point_with_id(P,i);
        if (i == idx.size()-1 || a != pts_attr[idx[i+1]]) {
          for (size_type j=i0; j < i+1; ++j) {
            base_node bmin = P, bmax = P;
            scalar_type h = h0*edge_len(P);
            for (size_type k = 0; k < N; ++k)
              { bmin[k] -= h/20.; bmax[k] += h/20.; }
            
            tree.points_in_box(neighbors, bmin, bmax);
            for (size_type k=0; k < neighbors.size(); ++k) {
              if (neighbors[k].i != i && keep_pts.is_in(neighbors[k].i)
                  && keep_pts.is_in(i)) {
                if (noisy > 0)
                  cout << "point #" << i << " " << P
                       << " is too near from point #"  << neighbors[k].i
                       << pts[idx[neighbors[k].i]] << " : will be removed\n";
                keep_pts.sup(i);
              }
            }
          }
          tree.clear();
          i0 = i+1;
        }
      }
      pts_prev.resize(keep_pts.card());
      size_type cnt = 0;
      std::vector<const pt_attribute*> pts_attr2(keep_pts.card());
      for (dal::bv_visitor i(keep_pts); !i.finished(); ++i, ++cnt) {
        pts_prev[cnt].swap(pts[idx[i]]);
        pts_attr2[cnt] = pts_attr[idx[i]];
      }
      pts_attr.swap(pts_attr2);
      pts.resize(pts_prev.size()); 
      std::copy(pts_prev.begin(), pts_prev.end(), pts.begin());
    }

    scalar_type worst_q;
    base_node worst_q_P;

    // radius of the inscribed ball of the simplex i: N |volume| / (measure
    // of its boundary)
    scalar_type inradius_of_element(size_type i) {
      if (N < 2) return gmm::vect_dist2(pts[t(0,i)], pts[t(1,i)]) / 2.;
      base_matrix E(N, N), F(N, N-1), FF(N-1, N-1);
      for (size_type k = 0; k < N; ++k)
        for (size_type d = 0; d < N; ++d)
          E(d, k) = pts[t(k+1,i)][d] - pts[t(0,i)][d];
      scalar_type fact = 1; // (N-1)!
      for (size_type k = 2; k < N; ++k) fact *= scalar_type(k);
      scalar_type vol = gmm::abs(gmm::lu_det(E)) / (fact*scalar_type(N));
      scalar_type bnd = 0;
      for (size_type f = 0; f <= N; ++f) {
        size_type o = (f == 0) ? 1 : 0, c = 0;
        for (size_type k = 0; k <= N; ++k)
          if (k != f && k != o) {
            for (size_type d = 0; d < N; ++d)
              F(d, c) = pts[t(k,i)][d] - pts[t(o,i)][d];
            ++c;
          }
        gmm::mult(gmm::transposed(F), F, FF);
        bnd += sqrt(gmm::abs(gmm::lu_det(FF))) / fact;
      }
      return (bnd > 0) ? scalar_type(N) * vol / bnd : scalar_type(0);
    }

    // Points of the boundary to be added to recover it where the Delaunay
    // triangulation does not follow it (see select_elements).
    std::vector<base_node> recovery_pts;
    std::vector<dal::bit_vector> recovery_cts;
    // flat simplices inside the domain: removing them leaves a crack
    size_type nb_flat_inside;
    // inner points connected to the hull
    dal::bit_vector hull_connected;

    // the point of the boundary nearest to G, far enough from the vertices
    // of the simplex i
    void add_recovery_point(const base_node &G, size_type i) {
      base_node Q = G;
      if (!getfem::try_projection(*dist, Q, true)) return;
      dal::bit_vector bv;
      (*dist)(Q, bv);
      if (gmm::abs((*dist)(Q)) > 1e-8*h0 || !bv.card()) return;
      for (size_type k=0; k <= N; ++k)
        if (gmm::vect_dist2(Q, pts[t(k,i)]) < local_h(Q)/4) return;
      recovery_pts.push_back(Q); recovery_cts.push_back(bv);
    }

    // the point of the boundary nearest to the middle of the edge (ia, ib)
    // (on the intersection of the constraints of ia and ib when possible)
    void add_recovery_point(size_type ia, size_type ib) {
      base_node Q = 0.5*(pts[ia] + pts[ib]);
      dal::bit_vector cts = pts_attr[ia]->constraints
        | pts_attr[ib]->constraints;
      if (cts.card() > N || !pure_multi_constraint_projection(Q, cts)) {
        Q = 0.5*(pts[ia] + pts[ib]);
        if (!getfem::try_projection(*dist, Q, true)) return;
      }
      dal::bit_vector bv;
      if (gmm::abs((*dist)(Q, bv)) > 1e-8*h0 || !bv.card()) return;
      if (gmm::vect_dist2(Q, pts[ia]) < local_h(Q)/4
          || gmm::vect_dist2(Q, pts[ib]) < local_h(Q)/4) return;
      recovery_pts.push_back(Q); recovery_cts.push_back(bv);
    }

    // The last triangulations: the boundary is recovered where the
    // triangulation does not follow it (points added on the edges of the
    // boundary crossed by the mesh, inner points too near the boundary
    // moved on it) and the flat simplices inside are broken by moving the
    // points a little. The triangulation is made again, at most three times.
    void final_triangulation() {
      for (size_type round = 0; ; ++round) {
        size_type nbpt = pts.size();
        add_point_hull();
        bgeot::qhull_delaunay(pts, t);
        pts.resize(nbpt);
        select_elements((prefind == 3) ? 0 : 1);
        suppress_flat_boundary_elements();
        if (prefind == 3 || round >= 3) break;
        bool changed = recover_boundary_near_inner_points();
        if (insert_recovery_points()) changed = true;
        if (nb_flat_inside) { jiggle_points(1e-2); changed = true; }
        if (!changed) break;
      }
    }

    // add the recovery points far enough from the existing ones
    size_type insert_recovery_points() {
      size_type nb = 0;
      for (size_type j = 0; j < recovery_pts.size(); ++j) {
        bool far = !(surface && near_edge(recovery_pts[j], recovery_cts[j],
                                          scalar_type(0.3)));
        for (size_type i = 0; far && i < pts.size(); ++i)
          if (gmm::vect_dist2(pts[i], recovery_pts[j])
              < local_h(recovery_pts[j])/4) far = false;
        if (far) {
          pts.push_back(recovery_pts[j]);
          pts_attr.push_back(get_attr(false, recovery_cts[j]));
          ++nb;
        }
      }
      if (noisy > 0 && nb) cout << nb << " points added on the boundary\n";
      return nb;
    }

    // An inner point connected to a point of the hull (outside) is too
    // near the boundary for the triangulation to follow it: it is moved
    // on the boundary when it is near it, otherwise its projection on
    // the boundary is added. Return true if a point was moved or added.
    bool recover_boundary_near_inner_points() {
      bool changed = false;
      for (dal::bv_visitor ip(hull_connected); !ip.finished(); ++ip) {
        base_node Q = pts[ip];
        scalar_type d = (*dist)(Q);
        if (d > 0 || !getfem::try_projection(*dist, Q, true)) continue;
        dal::bit_vector bv;
        if (gmm::abs((*dist)(Q, bv)) > 1e-8*h0 || !bv.card()) continue;
        if (-d < local_h(Q)/3) {
          pts[ip] = Q; pts_attr[ip] = get_attr(false, bv); changed = true;
        } else {
          recovery_pts.push_back(Q); recovery_cts.push_back(bv);
        }
      }
      return changed;
    }

    // A symmetric set of points (a symmetric domain meshed from a regular
    // grid) can have flat simplices in its Delaunay triangulation. The
    // points are moved by a small pseudo random vector (the points on the
    // boundary are projected back on their constraints) to break them.
    void jiggle_points(scalar_type amp) {
      unsigned long rnd = 987654321;
      auto uniform = [&rnd]() {
        rnd = (rnd * 6364136223846793005UL + 1442695040888963407UL);
        return scalar_type((rnd >> 11) & ((1UL << 52) - 1))
          / scalar_type(1UL << 52);
      };
      base_node P(N);
      for (size_type i = 0; i < pts.size(); ++i) {
        if (pts_attr[i]->fixed) continue;
        P = pts[i];
        for (size_type k = 0; k < N; ++k)
          P[k] += amp * h0 * (scalar_type(2)*uniform() - scalar_type(1));
        const dal::bit_vector &cts = pts_attr[i]->constraints;
        if (cts.card() && (!pure_multi_constraint_projection(P, cts)
                           || gmm::abs((*dist)(P)) > 1e-8*h0)) continue;
        if (!cts.card() && (*dist)(P) > -amp*h0) continue;
        pts[i] = P;
      }
    }

    void select_elements(int version) {
      size_type nbpt = pts.size();
      recovery_pts.resize(0); recovery_cts.resize(0); nb_flat_inside = 0;
      hull_connected.clear();

      worst_q = 1.;
      base_node weights(N+1);
      for (size_type i=0; i < gmm::mat_ncols(t); )  {
        bool ext_simplex = false;
        // bool boundary_simplex = true;
        bool on_boundary_simplex = false;
        bool is_bridge_simplex = false;
        size_type bridge_k = 0, bridge_l = 0;
        scalar_type q(0), dG(0);
        base_node G;
        
        for (size_type k=0; k <= N; ++k)
          if (t(k, i) >= nbpt) ext_simplex = true;
        // an inner point connected to a point of the hull: the boundary is
        // not recovered by the triangulation there
        if (ext_simplex && version == 1)
          for (size_type k=0; k <= N; ++k)
            if (t(k, i) < nbpt && !pts_attr[t(k,i)]->fixed
                && pts_attr[t(k,i)]->constraints.card() == 0)
              hull_connected.add(t(k, i));

        if (!ext_simplex) {
          G = pts[t(0,i)];
          for (size_type k=1; k <= N; ++k) G += pts[t(k,i)];
          gmm::scale(G, scalar_type(1)/scalar_type(N+1));
          dG = (*dist)(G);
          gmm::clear(weights);
          
          q = quality_of_element(i);
          
          for (size_type k=0; k <= N; ++k) {
            if (!(pts_attr[t(k,i)]->constraints.card() == 0))
              on_boundary_simplex = true;
            // else
            //  boundary_simplex = false;
          }
          
          if (version == 1 && on_boundary_simplex) 
            for (size_type k=1; k < N+1; ++k) 
              for (size_type l=0; l < k; ++l) {
                const dal::bit_vector &ctk = pts_attr[t(k,i)]->constraints;
                const dal::bit_vector &ctl = pts_attr[t(l,i)]->constraints;
                dal::bit_vector all_cts = ctk | ctl;
                if (ctk.contains(all_cts) || ctl.contains(all_cts)) continue;
                // An edge whose middle is outside, but near a single face on
                // which one of its ends is, is a chord of that face: its
                // middle is outside by the sag of the chord (a curved face,
                // or a rounding error on a plane face, the points being
                // projected up to about 1e-10), which is small compared to
                // the edge length. A bridge over a part of the complementary
                // set (a reentrant edge, even between two points of a same
                // plane face) leaves the domain by a distance comparable to
                // its length, its middle being near that edge.
                scalar_type dmid = (*dist)(0.5*(pts[t(k,i)] + pts[t(l,i)]));
                scalar_type tol = 1e-6*h0;
                if (dmid > tol) {
                  bool chord = false;
                  base_node Q = 0.5*(pts[t(k,i)] + pts[t(l,i)]);
                  dal::bit_vector bv;
                  if (getfem::try_projection(*dist, Q, true)) {
                    (*dist)(Q, bv);
                    chord = (bv.card() == 1 && all_cts.contains(bv));
                  }
                  if (chord)
                    tol = std::max(tol, 0.1*gmm::vect_dist2(pts[t(k,i)],
                                                            pts[t(l,i)]));
                }
                if (dmid > tol)
                  { is_bridge_simplex = true; bridge_k = k; bridge_l = l; }
              }
        }
        // A simplex having a face on a curved part of the boundary can have
        // its center of gravity slightly outside, by the sag of that face:
        // it is kept if its center is outside by less than a fraction of its
        // inscribed radius and of h0, unless all its vertices are on a same
        // face (it is then on the wrong side of it). Otherwise, if it has a
        // vertex inside the domain, its removal leaves a hole: the
        // projection of its center on the boundary is kept to be added.
        if (!ext_simplex && dG > 0) {
          dal::bit_vector common = pts_attr[t(0,i)]->constraints;
          bool inner_vertex = (common.card() == 0);
          for (size_type k=1; k <= N; ++k) {
            common &= pts_attr[t(k,i)]->constraints;
            if (pts_attr[t(k,i)]->constraints.card() == 0) inner_vertex = true;
          }
          if (common.card() == 0 && dG < 1e-3*h0
              && dG < 0.2*inradius_of_element(i)) dG = 0;
          else if (inner_vertex && version == 1) add_recovery_point(G, i);
        }
        // A bridge simplex which is mostly inside crosses an edge (a
        // reentrant corner) of the boundary between two of its points:
        // removing it leaves a hole. The point of that edge nearest to the
        // middle of the bridge is kept to be added to the mesh.
        if (!ext_simplex && is_bridge_simplex && dG <= 0)
          add_recovery_point(t(bridge_k,i), t(bridge_l,i));
        if (!ext_simplex && !is_bridge_simplex && dG <= 0 && q < 1e-14)
          ++nb_flat_inside;
        if (ext_simplex || dG > 0 || is_bridge_simplex || q < 1e-14) {
          delete_element(i);
        } else {
          ++i;
          if (q < worst_q) {
            worst_q = q;
            worst_q_P = G*(scalar_type(1)/scalar_type(N+1));
          }
        }
      }
      
    }

    void adapt_mesh(mesh &m, size_type degree) {
      std::vector<base_node> cvpts(N+1), cvpts2;
      size_type cvnum;
      m.clear();
      for (size_type ip=0; ip < pts.size(); ++ip) {
        size_type z;
        bgeot::small_vector<scalar_type> P = pts[ip];
        while ((z = m.add_point(P)) != ip) {
          if (noisy > 0) cout << "WARNING : points are too near ...\n";
          bgeot::small_vector<scalar_type> Z(N); gmm::fill_random(Z);
          gmm::add(gmm::scaled(Z, h0/1000.0), P);
        }
      }
      for (size_type i=0; i < t.size()/(N+1); ++i) {
        for (size_type k=0; k < N+1; ++k) cvpts[k] = pts[t[i*(N+1)+k]];
        if (degree == 1) {
          cvnum = m.add_convex(bgeot::simplex_geotrans(N,1), &t[i*(N+1)]);
          assert(cvnum == i);
        } else {
          bgeot::pgeometric_trans pgt =
            bgeot::simplex_geotrans(N,short_type(degree));
          cvpts2.resize(pgt->nb_points());
          for (size_type k=0; k < pgt->nb_points(); ++k) {
            cvpts2[k] = bgeot::simplex_geotrans(N,1)->transform
              (pgt->convex_ref()->points()[k], cvpts);
          }
          cvnum = m.add_convex_by_points(pgt, cvpts2.begin());
          assert(cvnum == i);
        }
      }
      if (degree>1) {
        //m.optimize_structure();
        getfem::mesh_region border_faces;
        getfem::outer_faces_of_mesh(m, border_faces);
        std::vector<base_node> straight(m.points_index().last_true()+1);
        for (dal::bv_visitor ip(m.points_index()); !ip.finished(); ++ip)
          straight[ip] = m.points()[ip];
        dal::bit_vector ptdone; ptdone.sup(0,m.points_index().last_true());
        for (getfem::mr_visitor it(border_faces); !it.finished(); ++it) {
          mesh::ind_pt_face_ct fpts_
            = m.ind_points_of_face_of_convex(it.cv(), it.f());
          std::vector<size_type> fpts(fpts_.size());
          std::copy(fpts_.begin(), fpts_.end(), fpts.begin());
          interpolate_face(m, ptdone, fpts, 
                           m.trans_of_convex(it.cv())->structure()
                           ->faces_structure()[it.f()]);
        }
        dal::bit_vector on_border;
        for (getfem::mr_visitor it(border_faces); !it.finished(); ++it) {
          mesh::ind_pt_face_ct fp = m.ind_points_of_face_of_convex(it.cv(),
                                                                   it.f());
          for (size_type k = 0; k < fp.size(); ++k) on_border.add(fp[k]);
        }
        untangle_curved_elements(m, straight, on_border);
      }
    }

    // A face of the boundary of the mesh having a vertex which is not on
    // the boundary of the domain is inside the domain: a hole or a crack
    // (non conforming faces) of the mesh.
    void check_boundary_faces(const mesh &m) {
      getfem::mesh_region border_faces;
      getfem::outer_faces_of_mesh(m, border_faces);
      size_type nb = 0;
      for (getfem::mr_visitor it(border_faces); !it.finished(); ++it) {
        mesh::ind_pt_face_ct fpts
          = m.ind_points_of_face_of_convex(it.cv(), it.f());
        for (size_type k = 0; k < fpts.size(); ++k)
          if (fpts[k] < pts.size()
              && pts_attr[fpts[k]]->constraints.card() == 0)
            { ++nb; break; }
      }
      if (nb)
        GMM_WARNING1("mesher: " << nb << " faces of the boundary of the mesh "
                     "are inside the domain (holes or cracks in the mesh)");
    }

    // The projection of the nodes of the boundary faces can fold an element
    // (a tetrahedron with two faces on a saddle shaped part of the boundary,
    // or with a face on a part of the boundary too curved for the size of
    // the element): its Jacobian determinant changes of sign. The element
    // is folded when its determinant at a geometric node is less than 3%
    // of the straight one. Its inner nodes of high degree (on no face of
    // the boundary) are first moved by the mean displacement of its nodes
    // on the boundary, in three steps. If it is still folded, its nodes on
    // the boundary are pulled back towards their position on the straight
    // element. The nodes are shared, so the mesh stays conforming; it is
    // only less curved there.
    void untangle_curved_elements(mesh &m,
                                  const std::vector<base_node> &straight,
                                  const dal::bit_vector &on_border) {
      std::vector<unsigned> tries(m.convex_index().last_true()+1, 0);
      bgeot::pgeometric_trans pgt_old = 0;
      bgeot::pgeotrans_precomp pgp = 0;
      base_matrix G, K(N, N);
      for (size_type pass = 0; pass < 40; ++pass) {
        bool changed = false;
        for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv) {
          bgeot::pgeometric_trans pgt = m.trans_of_convex(cv);
          if (pgt->is_linear() || pgt->dim() != N) continue;
          if (pgt != pgt_old) {
            pgt_old = pgt;
            pgp = bgeot::geotrans_precomp(pgt, pgt->pgeometric_nodes(), 0);
          }
          const auto &ipts = m.ind_points_of_convex(cv);
          size_type nbp = pgt->nb_points();
          G.resize(N, nbp);
          for (size_type k = 0; k < nbp; ++k)
            gmm::copy(straight[ipts[k]], gmm::mat_col(G, k));
          gmm::mult(G, pgp->grad(0), K);
          scalar_type det0 = gmm::lu_det(K);
          if (det0 == scalar_type(0)) continue;
          for (size_type k = 0; k < nbp; ++k)
            gmm::copy(m.points()[ipts[k]], gmm::mat_col(G, k));
          bool folded = false;
          for (size_type ip = 0; ip < nbp && !folded; ++ip) {
            gmm::mult(G, pgp->grad(ip), K);
            if (gmm::lu_det(K) / det0 < scalar_type(0.03)) folded = true;
          }
          if (!folded) continue;
          if (tries[cv] < 3) {
            base_node dm(N); size_type nm = 0;
            for (size_type k = 0; k < nbp; ++k)
              if (on_border.is_in(ipts[k]))
                { dm += m.points()[ipts[k]]; dm -= straight[ipts[k]]; ++nm; }
            bool inner = false;
            if (nm) {
              dm *= scalar_type(tries[cv]+1) / scalar_type(3*nm);
              for (size_type k = 0; k < nbp; ++k)
                if (ipts[k] >= pts.size() && !on_border.is_in(ipts[k])) {
                  m.points()[ipts[k]] = straight[ipts[k]] + dm;
                  inner = true;
                }
            }
            ++tries[cv];
            if (inner) { changed = true; continue; }
          }
          for (size_type k = 0; k < nbp; ++k) {
            base_node &P = m.points()[ipts[k]];
            const base_node &P0 = straight[ipts[k]];
            scalar_type d = gmm::vect_dist2(P, P0);
            if (d == scalar_type(0)) continue;
            if (d < 1e-3*h0) gmm::copy(P0, P);
            else { P -= P0; P *= scalar_type(0.5); P += P0; }
            changed = true;
          }
        }
        if (!changed) break;
      }
    }



    void interpolate_face(mesh &m, dal::bit_vector& ptdone, 
                          const std::vector<size_type>& ipts,
                          bgeot::pconvex_structure cvs) {
      if (cvs->dim() == 0) return;
      else if (cvs->dim() > 1) {
        std::vector<size_type> fpts;
        for (short_type f=0; f < cvs->nb_faces(); ++f) {
          fpts.resize(cvs->nb_points_of_face(f));
          for (size_type k=0; k < fpts.size(); ++k)
            fpts[k] = ipts[cvs->ind_points_of_face(f)[k]];
          interpolate_face(m,ptdone,fpts,cvs->faces_structure()[f]);
        }
      }
      dal::bit_vector cts; size_type cnt = 0;
      for (size_type i=0; i < ipts.size(); ++i) {
        if (ipts[i] < pts.size()) { 
          if (cnt == 0) cts = pts_attr[ipts[i]]->constraints;
          else cts &= pts_attr[ipts[i]]->constraints;
          ++cnt;
        }
      }
      if (cts.card()) {
        // dal::bit_vector new_cts;
        for (size_type i=0; i < ipts.size(); ++i) {
          if (ipts[i] >= pts.size() && !ptdone[ipts[i]]) { 
            base_node &P = m.points()[ipts[i]];
            multi_constraint_projection(P, cts);
            // (*dist)(P, new_cts);
          }
        }
      }
    }

    void special_constraints_management(void) {

      bgeot::kdtree tree;
      bgeot::kdtree_tab_type neighbors;
      bool tree_empty = true;
      mesh::ind_set iAneighbors, iBneighbors, common_pts;
          
      attractor_points.resize(0); attracted_points.resize(0);
      
      for (dal::bv_visitor ie(edges_mesh.convex_index());
           !ie.finished(); ++ie) {
        size_type iA = edges_mesh.ind_points_of_convex(ie)[0];
        size_type iB = edges_mesh.ind_points_of_convex(ie)[1];
        // if (L[ie] > L0[ie]) continue;
        if (pts_attr[iA] == pts_attr[iB] ||
            pts_attr[iA]->constraints.card() == 0 ||
            pts_attr[iB]->constraints.card() == 0) continue;
        if (pts_attr[iA]->constraints == pts_attr[iB]->constraints)
          continue;
        dal::bit_vector bv1(pts_attr[iA]->constraints);
        bv1.setminus(pts_attr[iB]->constraints);
        dal::bit_vector bv2(pts_attr[iB]->constraints);
        bv2.setminus(pts_attr[iA]->constraints);
        if (bv1.card() && bv2.card()) {
          bv1 |= bv2;
          edges_mesh.ind_points_to_point(iA, iAneighbors);
          edges_mesh.ind_points_to_point(iB, iBneighbors);
          common_pts.resize(0);
          for (size_type i = 0; i < iAneighbors.size(); ++i)
            if (std::find(iBneighbors.begin(), iBneighbors.end(),
                          iAneighbors[i]) != iBneighbors.end())
              common_pts.push_back(iAneighbors[i]);
          bool do_projection = true;
          if ((*dist)(.5*(pts[iA]+pts[iB])) < 0) {
            for (mesh::ind_set::iterator it = common_pts.begin();
                 it != common_pts.end(); ++it) {
              if (pts_attr[*it]->constraints.contains(bv1)) {
                do_projection = false;
                break;
              }
            }
          }
          if (do_projection) {
            
            if (pts_attr[iA]->constraints.card()
                < pts_attr[iB]->constraints.card()) std::swap(iA,iB);
            
            base_node PA = pts[iA];
            bool okA = multi_constraint_projection(PA, bv1);
            base_node PB = pts[iB];
            bool okB = multi_constraint_projection(PB, bv1);
            
            if (okB && !okA)
              { std::swap(PA,PB); std::swap(iA,iB); std::swap(okB, okA); }
            
            if (okB && (gmm::vect_dist2(PA,pts[iA])
                        > 1.1*gmm::vect_dist2(PB,pts[iB]))) {
              // 1.5 au lieu de 1.1 ?
              std::swap(iA,iB); std::swap(PA,PB);
            }
            
            
            scalar_type hA = local_h(PA);
            if (okA && gmm::vect_dist2(PA, pts[iA]) < hA*0.75) {
              
              if (tree_empty) {
                for (size_type i=0; i < pts.size(); ++i)
                  tree.add_point_with_id(pts[i],i);
                tree_empty = false;
              }
              
              base_node bmin = PA, bmax = PA;
              for (size_type k = 0; k < N; ++k)
                { bmin[k] -= hA/1.8; bmax[k] += hA/1.8; }
              tree.points_in_box(neighbors, bmin, bmax);
              for (size_type k=0; k < neighbors.size(); ++k) {
                if (neighbors[k].i != iA && neighbors[k].i != iB)
                  do_projection = false;
              }
              
              if (do_projection) {
                attractor_points.push_back(PA);
                attracted_points.push_back(iA);
              }
            }
          }
        }
      }
    }


    void running_delaunay(bool mct) {
      if (noisy > 0)
        cout << "NEW DELAUNAY, running on " << pts.size() << " points\n";
      size_type nbpt = pts.size();
      add_point_hull();
      bgeot::qhull_delaunay(pts, t);
      pts.resize(nbpt);
      if (noisy > 1) cout << "number of elements before selection = "
                          << gmm::mat_ncols(t) << "\n";
      if (mct) {
        select_elements(0);
        edges_mesh.clear();
        for (size_type i=0; i < gmm::mat_ncols(t); ++i)
          for (size_type j=0; j < N+1; ++j)
            for (size_type k=j+1; k < N+1; ++k)
              edges_mesh.add_segment(t(j,i), t(k,i));
        special_constraints_management();
      }
      select_elements(1);
      if (noisy > 0) cout << "number of elements after selection = "
                          << gmm::mat_ncols(t) << "\n";
      edges_mesh.clear();
      for (size_type i=0; i < gmm::mat_ncols(t); ++i)
        for (size_type j=0; j < N+1; ++j)
          for (size_type k=j+1; k < N+1; ++k)
            edges_mesh.add_segment(t(j,i), t(k,i));
    }

    void standard_move_strategy(base_vector &X) {
      for (dal::bv_visitor ie(edges_mesh.convex_index());
           !ie.finished(); ++ie) {
        size_type iA = edges_mesh.ind_points_of_convex(ie)[0];
        size_type iB = edges_mesh.ind_points_of_convex(ie)[1];
        base_node bar = pts[iB]-pts[iA];
        scalar_type F = std::max(L0[ie]-L[ie], 0.);

        // Two points at the same place (L = 0): no direction to push them
        // apart (bar*(F/L) would be 0*inf = NaN, and NaN coordinates break
        // the whole mesh); they are merged by the next cleanup of the points.
        if (F && L[ie] > 0) {
          base_node Fbar = (bar)*(F/L[ie]);
          
          if (!pts_attr[iA]->fixed) // pts[iA] -= deltat*Fbar; 
            gmm::add(gmm::scaled(Fbar, -deltat),
                     gmm::sub_vector(X, gmm::sub_interval(iA*N, N)));
          if (!pts_attr[iB]->fixed) // pts[iB] += deltat*Fbar;
            gmm::add(gmm::scaled(Fbar, deltat),
                     gmm::sub_vector(X, gmm::sub_interval(iB*N, N)));
        }
      }
    }

    // Optimal Delaunay triangulation (L. Chen, J. Xu; P. Alliez et al.):
    // each inner point goes to the mean of the circumcenters of its
    // simplices, weighted by their volume (and by the density of points
    // given by the size function). X is the displacement of the inner
    // points (it is not changed for the other ones).
    void odt_move_strategy(base_vector &X) {
      size_type npt = pts.size();
      std::vector<scalar_type> wsum(npt, scalar_type(0));
      base_vector acc(npt*N);
      base_matrix A(N, N); base_vector b(N), c(N);
      for (size_type i = 0; i < gmm::mat_ncols(t); ++i) {
        const base_node &P0 = pts[t(0,i)];
        for (size_type k = 0; k < N; ++k) {
          const base_node &Pk = pts[t(k+1,i)];
          b[k] = 0;
          for (size_type d = 0; d < N; ++d) {
            A(k, d) = 2*(Pk[d] - P0[d]);
            b[k] += gmm::sqr(Pk[d] - P0[d]);
          }
        }
        scalar_type vol = gmm::abs(gmm::lu_det(A));
        if (vol < 1e-12 * pow(h0, scalar_type(N))) continue;
        gmm::lu_solve(A, c, b);
        base_node G = P0;
        for (size_type k = 1; k <= N; ++k) G += pts[t(k,i)];
        G /= scalar_type(N+1);
        scalar_type w = vol;
        if (!uniform_size) w /= pow(std::max(edge_len(G), 1e-12),
                                    scalar_type(N));
        for (size_type k = 0; k <= N; ++k) {
          size_type ip = t(k,i);
          wsum[ip] += w;
          for (size_type d = 0; d < N; ++d)
            acc[ip*N+d] += w * (P0[d] + c[d]);
        }
      }
      for (size_type ip = 0; ip < npt; ++ip)
        if (wsum[ip] > 0 && !pts_attr[ip]->fixed
            && pts_attr[ip]->constraints.card() == 0)
          for (size_type d = 0; d < N; ++d)
            X[ip*N+d] = acc[ip*N+d] / wsum[ip] - pts[ip][d];
    }

    // A few sweeps of optimal Delaunay triangulation smoothing of the inner
    // points, each one after a new triangulation, once the points are in
    // equilibrium. A point is not moved outside the domain, nor nearer to
    // the boundary than h0/4 when it was farther.
    void odt_smoothing(size_type nsweeps) {
      base_vector X(pts.size() * N);
      for (size_type sweep = 0; sweep < nsweeps; ++sweep) {
        size_type nbpt = pts.size();
        add_point_hull();
        bgeot::qhull_delaunay(pts, t);
        pts.resize(nbpt);
        select_elements(1);
        X.resize(nbpt * N); gmm::clear(X);
        odt_move_strategy(X);
        scalar_type maxd = 0;
        base_node P(N);
        for (size_type ip = 0; ip < nbpt; ++ip) {
          if (pts_attr[ip]->fixed || pts_attr[ip]->constraints.card())
            continue;
          scalar_type d0 = (*dist)(pts[ip]);
          for (scalar_type lambda = 1; lambda > 0.1; lambda /= 2) {
            for (size_type d = 0; d < N; ++d)
              P[d] = pts[ip][d] + lambda * X[ip*N+d];
            scalar_type dd = (*dist)(P);
            if (dd < 0 && (dd < -local_h(P)/4 || dd < d0)) {
              maxd = std::max(maxd, gmm::vect_dist2(P, pts[ip]));
              pts[ip] = P; break;
            }
          }
        }
        if (noisy > 0) cout << "ODT sweep " << sweep << ", max displacement "
                            << maxd << endl;
        if (maxd < 1e-3 * h0) break;
      }
    }


    // The points of the faces of the boundary (on one constraint) are
    // thinned so that no two of them are nearer than r h(x), the fixed
    // points (corners, edges) having the priority: the points snapped on
    // the boundary from a random distribution (with a size function) are
    // clustered.
    // For the meshes of the boundary only: the points of the boundary are
    // replaced by a Poisson disk sampling of it (no two points closer than
    // r h(x)), the corners and the points on the edges being kept, and the
    // inner points too close to the boundary are removed. The points which
    // are snapped to the boundary from a graded distribution in the volume
    // follow the size function badly: too many where the elements grow
    // fast, too few where they do not.
    void resample_boundary(scalar_type r) {
      scalar_type hmin = boundary_hmin();
      scalar_type c = r * hmin;                  // cells of the hash grid
      std::map<std::vector<long>, std::vector<base_node> > grid;
      auto key = [&](const base_node &P) {
        std::vector<long> kk(N);
        for (size_type k = 0; k < N; ++k) kk[k] = long(std::floor(P[k] / c));
        return kk;
      };
      auto near = [&](const base_node &P, scalar_type rr) {
        std::vector<long> k0 = key(P), kk(N);
        long w = long(std::ceil(rr / c));
        size_type nc = 1;
        for (size_type k = 0; k < N; ++k) nc *= size_type(2*w+1);
        for (size_type j = 0; j < nc; ++j) {
          for (size_type k = 0, q = j; k < N; ++k, q /= size_type(2*w+1))
            kk[k] = k0[k] + long(q % size_type(2*w+1)) - w;
          auto it = grid.find(kk);
          if (it != grid.end())
            for (const base_node &Q : it->second)
              if (gmm::vect_dist2(P, Q) < rr) return true;
        }
        return false;
      };

      // the fixed points are kept, the other points of the boundary and
      // the inner points closer to it than h(x)/2 are removed
      std::vector<base_node> pts2;
      std::vector<const pt_attribute*> attr2;
      for (size_type ip = 0; ip < pts.size(); ++ip) {
        bool keep = pts_attr[ip]->fixed
          || (pts_attr[ip]->constraints.card() == 0
              && (*dist)(pts[ip]) < -scalar_type(0.5) * local_h(pts[ip]));
        if (keep) { pts2.push_back(pts[ip]); attr2.push_back(pts_attr[ip]); }
        if (pts_attr[ip]->fixed) grid[key(pts[ip])].push_back(pts[ip]);
      }

      // dense samples of the boundary: the points of a grid of step hmin/3
      // (hmin/10 on a curve, in 2D) close to the boundary, projected on it,
      // out of the edges, taken in a pseudo random order (a random
      // sequential packing, about as dense as the optimal one for r = 0.8,
      // while the order of the grid gives a square pattern, far less dense)
      std::vector<base_node> cand;
      std::vector<dal::bit_vector> cand_cts;
      dal::bit_vector co;
      for (const base_node &P : near_boundary_grid(hmin / scalar_type(N == 2 ? 10 : 3))) {
        base_node Q = P;
        if (!try_projection(Q) || gmm::abs((*dist)(Q)) > geps) continue;
        co.clear();
        for (size_type k = 0; k < constraints.size(); ++k)
          if (gmm::abs((*(constraints[k]))(Q)) < geps) co.add(k);
        if (co.card() == 0) continue;
        if (co.card() > 1) {   // coincident constraints, or an edge
          if (independent_normals(Q, co)) continue;  // already sampled
          size_type k0 = co.first_true(); co.clear(); co.add(k0);
        }
        cand.push_back(Q); cand_cts.push_back(co);
      }
      unsigned long rnd = 2468013579UL;
      for (size_type i = cand.size(); i > 1; --i) {   // Fisher-Yates
        rnd = (rnd * 6364136223846793005UL + 1442695040888963407UL);
        size_type j = size_type((rnd >> 17) % i);
        std::swap(cand[i-1], cand[j]); std::swap(cand_cts[i-1], cand_cts[j]);
      }
      size_type nb_new = 0;
      for (size_type i = 0; i < cand.size(); ++i) {
        if (near(cand[i], r * local_h(cand[i]))) continue;
        grid[key(cand[i])].push_back(cand[i]);
        pts2.push_back(cand[i]); attr2.push_back(get_attr(false, cand_cts[i]));
        ++nb_new;
      }
      if (noisy > 0) cout << "Boundary resampled: " << pts.size() << " -> "
                          << pts2.size() << " points, " << nb_new
                          << " on the boundary\n";
      pts.swap(pts2); pts_attr.swap(attr2);
    }

    // whether the point P of a face (constraints cts) is nearer than
    // r h(P) to an edge of the boundary
    bool near_edge(const base_node &P, const dal::bit_vector &cts,
                   scalar_type r) {
      if (cts.card() != 1) return false;
      size_type c = cts.first_true();
      scalar_type rr = r * local_h(P);
      for (size_type k = 0; k < constraints.size(); ++k) {
        if (k == c || gmm::abs((*(constraints[k]))(P)) >= rr) continue;
        base_node Q = P;
        dal::bit_vector ck; ck.add(c); ck.add(k);
        if (on_feature(Q, ck) && gmm::vect_dist2(P, Q) < rr) return true;
      }
      return false;
    }

    // The points of the faces nearer than r h(x) to an edge or a corner
    // of the boundary are removed (they make flat elements, which are
    // removed, leaving a corner or an edge out of the mesh).
    void remove_points_near_features(scalar_type r) {
      std::vector<base_node> pts2;
      std::vector<const pt_attribute*> attr2;
      for (size_type ip = 0; ip < pts.size(); ++ip) {
        bool near = !pts_attr[ip]->fixed
          && near_edge(pts[ip], pts_attr[ip]->constraints, r);
        if (!near) { pts2.push_back(pts[ip]); attr2.push_back(pts_attr[ip]); }
      }
      if (noisy > 0 && pts2.size() < pts.size())
        cout << pts.size() - pts2.size()
             << " points too near the edges removed\n";
      pts.swap(pts2); pts_attr.swap(attr2);
    }

    base_small_vector facet_normal(size_type a, size_type b, size_type c) {
      base_small_vector u = pts[b] - pts[a], v = pts[c] - pts[a], n(3);
      n[0] = u[1]*v[2] - u[2]*v[1];
      n[1] = u[2]*v[0] - u[0]*v[2];
      n[2] = u[0]*v[1] - u[1]*v[0];
      return n;
    }

    // quality of the triangle (a, b, c) of the boundary, 4 sqrt(3) area /
    // (sum of the squared lengths of the edges): 1 for an equilateral
    // triangle, negative when its orientation is not the one of n0
    scalar_type facet_quality(size_type a, size_type b, size_type c,
                              const base_small_vector &n0) {
      base_small_vector n = facet_normal(a, b, c);
      scalar_type l = gmm::vect_dist2_sqr(pts[a], pts[b])
        + gmm::vect_dist2_sqr(pts[b], pts[c])
        + gmm::vect_dist2_sqr(pts[c], pts[a]);
      scalar_type q = scalar_type(2) * sqrt(scalar_type(3))
        * gmm::vect_norm2(n) / std::max(l, scalar_type(1e-300));
      return (gmm::vect_sp(n, n0) > 0) ? q : -q;
    }

    // Improvement of the triangles of a mesh of the boundary (3D): edge
    // flips between nearly coplanar triangles (not across a sharp edge),
    // and smoothing of the points of the faces, kept on their constraint,
    // a move being accepted only if it improves the worst of the
    // triangles around the point.
    void optimize_surface(std::vector<size_type> &T) {
      size_type nbt = T.size() / 3;
      scalar_type cos_flat = cos(scalar_type(10) * M_PI / scalar_type(180));
      auto unit = [](base_small_vector n) {
        scalar_type r = gmm::vect_norm2(n);
        if (r > 0) n /= r;
        return n;
      };
      for (size_type round = 0; round < 10; ++round) {
        // edge flips
        size_type nb_flips = 0;
        for (size_type pass = 0; pass < 3; ++pass) {
          std::map<std::pair<size_type, size_type>, std::vector<size_type> >
            edges;
          for (size_type i = 0; i < nbt; ++i)
            for (size_type k = 0; k < 3; ++k) {
              size_type a = T[3*i+k], b = T[3*i+(k+1)%3];
              edges[std::make_pair(std::min(a,b), std::max(a,b))].push_back(i);
            }
          std::vector<bool> touched(nbt, false);
          size_type nf = 0;
          for (auto &e : edges) {
            if (e.second.size() != 2) continue;
            size_type i1 = e.second[0], i2 = e.second[1];
            if (touched[i1] || touched[i2]) continue;
            size_type a = e.first.first, b = e.first.second, c = 0, d = 0;
            // (a, b, c) and (b, a, d) with the orientation of the triangles
            size_type k1 = 0;
            while (T[3*i1+k1] != a) ++k1;
            bool ab = (T[3*i1+(k1+1)%3] == b);
            if (!ab) std::swap(a, b);
            for (size_type k = 0; k < 3; ++k) {
              if (T[3*i1+k] != a && T[3*i1+k] != b) c = T[3*i1+k];
              if (T[3*i2+k] != a && T[3*i2+k] != b) d = T[3*i2+k];
            }
            if (c == d || edges.count(std::make_pair(std::min(c,d),
                                                     std::max(c,d))))
              continue;
            base_small_vector n1 = unit(facet_normal(a, b, c));
            base_small_vector n2 = unit(facet_normal(b, a, d));
            if (gmm::vect_sp(n1, n2) < cos_flat) continue;
            base_small_vector n0 = unit(n1 + n2);
            scalar_type q_old = std::min(facet_quality(a, b, c, n0),
                                         facet_quality(b, a, d, n0));
            scalar_type q_new = std::min(facet_quality(c, d, b, n0),
                                         facet_quality(d, c, a, n0));
            if (q_new <= q_old * scalar_type(1.05)) continue;
            // the new edge stays near the boundary
            base_node M = (pts[c] + pts[d]) / scalar_type(2);
            if (gmm::abs((*dist)(M))
                > scalar_type(0.05) * gmm::vect_dist2(pts[c], pts[d]))
              continue;
            T[3*i1] = c; T[3*i1+1] = d; T[3*i1+2] = b;
            T[3*i2] = d; T[3*i2+1] = c; T[3*i2+2] = a;
            touched[i1] = touched[i2] = true;
            ++nf;
          }
          nb_flips += nf;
          if (nf == 0) break;
        }
        // smoothing
        std::vector<std::vector<size_type> > ball(pts.size());
        for (size_type i = 0; i < nbt; ++i)
          for (size_type k = 0; k < 3; ++k) ball[T[3*i+k]].push_back(i);
        size_type nb_moves = 0;
        for (size_type ip = 0; ip < pts.size(); ++ip) {
          if (ball[ip].empty() || pts_attr[ip]->fixed
              || pts_attr[ip]->constraints.card() != 1) continue;
          base_small_vector n0(3);
          base_node G(3);
          scalar_type area = 0, q_old = 1;
          for (size_type i : ball[ip]) {
            base_small_vector n = facet_normal(T[3*i], T[3*i+1], T[3*i+2]);
            scalar_type ar = gmm::vect_norm2(n);
            n0 += n;
            G += (ar / scalar_type(3)) * (pts[T[3*i]] + pts[T[3*i+1]]
                                          + pts[T[3*i+2]]);
            area += ar;
          }
          if (area <= 0) continue;
          G /= area; n0 = unit(n0);
          for (size_type i : ball[ip])
            q_old = std::min(q_old, facet_quality(T[3*i], T[3*i+1],
                                                  T[3*i+2], n0));
          base_node P0 = pts[ip];
          for (scalar_type lambda = 1; lambda > 0.1; lambda /= 2) {
            base_node P = P0 + lambda * (G - P0);
            if (!pure_multi_constraint_projection(P, pts_attr[ip]->constraints)
                || gmm::abs((*dist)(P)) > 1e-8*h0) continue;
            pts[ip] = P;
            scalar_type q_new = 1;
            for (size_type i : ball[ip])
              q_new = std::min(q_new, facet_quality(T[3*i], T[3*i+1],
                                                    T[3*i+2], n0));
            if (q_new > q_old) { ++nb_moves; break; }
            pts[ip] = P0;
          }
        }
        if (noisy > 0)
          cout << "Surface optimization, round " << round << ": " << nb_flips
               << " flips, " << nb_moves << " moves\n";
        if (nb_flips == 0 && nb_moves == 0) break;
      }
    }

    scalar_type local_h(const base_node &P) {
      return h0 * (uniform_size ? scalar_type(1)
                   : std::max(edge_len(P), scalar_type(1e-3)));
    }

    // whether the normals of the constraints cts at P are independent
    bool independent_normals(const base_node &P, const dal::bit_vector &cts) {
      size_type nc = cts.card(), i = 0;
      base_matrix G(N, nc), GG(nc, nc);
      base_small_vector g(N);
      for (dal::bv_visitor ic(cts); !ic.finished(); ++ic, ++i) {
        constraints[ic]->grad(P, g);
        scalar_type ng = gmm::vect_norm2(g);
        if (ng < 1e-12) return false;
        for (size_type k = 0; k < N; ++k) G(k, i) = g[k] / ng;
      }
      gmm::mult(gmm::transposed(G), G, GG);
      return gmm::abs(gmm::lu_det(GG)) > 1e-4;
    }

    // Q on the constraints cts and on the boundary of the domain, the
    // normals of the constraints being independent (two constraints can
    // be on a same plane, for a union of boxes for instance)
    bool on_feature(base_node &Q, const dal::bit_vector &cts) {
      // (first a cheap test at the given point: the normals of coincident
      // constraints, the planes of a union of boxes for instance, are
      // parallel everywhere)
      if (!independent_normals(Q, cts)) return false;
      if (!pure_multi_constraint_projection(Q, cts)) return false;
      dal::bit_vector bv;
      (*dist)(Q, bv);
      if (gmm::abs((*dist)(Q)) >= 1e-8*h0 || !bv.contains(cts)) return false;
      if (!independent_normals(Q, cts)) return false;
      size_type nc = cts.card(), i = 0;
      base_matrix G(N, nc);
      base_small_vector g(N);
      for (dal::bv_visitor ic(cts); !ic.finished(); ++ic, ++i) {
        constraints[ic]->grad(Q, g);
        gmm::copy(g / gmm::vect_norm2(g), gmm::mat_col(G, i));
      }
      // each constraint has to be a part of the boundary near Q (and not
      // only a surface crossing it there, inside an other object of a
      // union for instance): some points of it near Q are on the boundary,
      // but not on the other constraints
      scalar_type delta = local_h(Q) / scalar_type(20);
      i = 0;
      for (dal::bv_visitor ic(cts); !ic.finished(); ++ic, ++i) {
        // an orthonormal basis of the tangent space of the constraint ic
        std::vector<base_small_vector> T;
        for (size_type k = 0; k < N && T.size() + 1 < N; ++k) {
          base_small_vector e(N); e[k] = 1;
          gmm::add(gmm::scaled(gmm::mat_col(G, i),
                               -gmm::vect_sp(gmm::mat_col(G, i), e)), e);
          for (const auto &f : T)
            gmm::add(gmm::scaled(f, -gmm::vect_sp(f, e)), e);
          scalar_type ne = gmm::vect_norm2(e);
          if (ne > 1e-6) T.push_back(e / ne);
        }
        bool found = false;
        size_type ndir = (N == 2) ? 2 : 12;
        for (size_type j = 0; j < ndir && !found; ++j) {
          scalar_type th = 2*M_PI*scalar_type(j)/scalar_type(ndir);
          base_node P = Q;
          if (N == 2) P += (j ? -delta : delta) * T[0];
          else { P += delta*cos(th) * T[0]; P += delta*sin(th) * T[1]; }
          { // projection on the constraint ic (at most 50 iterations)
            base_small_vector gp(N);
            scalar_type d = constraints[ic]->grad(P, gp);
            for (size_type it = 0; gmm::abs(d) > 1e-10 && it < 50; ++it) {
              gmm::add(gmm::scaled(gp, -d / gmm::vect_norm2_sqr(gp)), P);
              d = constraints[ic]->grad(P, gp);
            }
            if (gmm::abs(d) > 1e-10) continue;
          }
          if (gmm::abs((*dist)(P)) > 1e-8*h0) continue;
          bool other = false;
          for (dal::bv_visitor jc(cts); !jc.finished(); ++jc)
            if (jc != ic && gmm::abs((*(constraints[jc]))(P)) < 1e-3*delta)
              other = true;
          if (!other) found = true;
        }
        if (!found) return false;
      }
      return true;
    }

    // the constraints near P (at a distance less than r)
    dal::bit_vector near_constraints(const base_node &P, scalar_type r) {
      dal::bit_vector bv;
      for (size_type k = 0; k < constraints.size(); ++k)
        if (gmm::abs((*(constraints[k]))(P)) < r) bv.add(k);
      return bv;
    }

    struct feature_pt { base_node P; dal::bit_vector cts; };

    void add_feature(std::vector<feature_pt> &F, const base_node &P,
                     scalar_type tol) {
      for (const auto &f : F) if (gmm::vect_dist2(f.P, P) < tol) return;
      feature_pt f; f.P = P; (*dist)(P, f.cts);
      F.push_back(f);
    }

    // tangent of the curve on the constraints a and b (3D)
    base_small_vector edge_tangent(const base_node &P, size_type a,
                                   size_type b) {
      base_small_vector ga(N), gb(N), t(N);
      constraints[a]->grad(P, ga); constraints[b]->grad(P, gb);
      t[0] = ga[1]*gb[2] - ga[2]*gb[1];
      t[1] = ga[2]*gb[0] - ga[0]*gb[2];
      t[2] = ga[0]*gb[1] - ga[1]*gb[0];
      scalar_type n = gmm::vect_norm2(t);
      if (n > 1e-12) t /= n;
      return t;
    }

    // Trace the edge on a and b from P in the direction dir: the points of
    // the polyline (P excluded) and whether it ended on a corner (its last
    // point) or by closing the loop (closed).
    std::vector<base_node>
    trace_edge(const base_node &P, size_type a, size_type b,
               base_small_vector dir, const std::vector<feature_pt> &corners,
               bool &closed, bool &at_corner) {
      std::vector<base_node> line;
      dal::bit_vector ab; ab.add(a); ab.add(b);
      base_node X = P, Y(N);
      closed = at_corner = false;
      scalar_type length = 0;
      for (size_type it = 0; it < 100000; ++it) {
        scalar_type s = local_h(X) / scalar_type(8);
        base_small_vector t = edge_tangent(X, a, b);
        if (gmm::vect_sp(t, dir) < 0) t *= scalar_type(-1);
        // a corner within the step ends the edge
        for (const auto &c : corners)
          if (c.cts.contains(ab) && gmm::vect_dist2(c.P, X) < 1.5*s
              && gmm::vect_sp(c.P - X, t) > 0)
            { line.push_back(c.P); at_corner = true; return line; }
        bool ok = false;
        for (scalar_type ss = s; ss > s / scalar_type(64); ss /= 2) {
          Y = X + ss * t;
          if (on_feature(Y, ab) && gmm::vect_dist2(Y, X) < 2*ss) {
            ok = true; s = ss; break;
          }
        }
        if (!ok) return line;   // the edge ends (on a corner not found)
        length += gmm::vect_dist2(X, Y);
        if (length > 4*s && gmm::vect_dist2(Y, P) < 1.5*s)
          { closed = true; return line; }
        line.push_back(Y);
        dir = Y - X; X = Y;
      }
      return line;
    }

    // points at the spacing given by the size function on a polyline, its
    // ends excluded (they are corners) or, if it is closed, all around
    std::vector<base_node> resample(const std::vector<base_node> &L,
                                    bool closed) {
      std::vector<base_node> res;
      size_type n = L.size();
      if (n < 2) return res;
      std::vector<scalar_type> w(1, 0);
      size_type nseg = closed ? n : n - 1;
      for (size_type i = 0; i < nseg; ++i) {
        const base_node &A = L[i], &B = L[(i+1) % n];
        // (the mean length of the edges of the boundary of the meshes is
        // about 1.25 h), and at most 40 degrees of turn of the curve
        // between two points, for a curve of small radius
        scalar_type turn = 0;
        if (closed || i+1 < nseg) {
          const base_node &C = L[(i+2) % n];
          base_small_vector u = B - A, v = C - B;
          scalar_type nu = gmm::vect_norm2(u), nv = gmm::vect_norm2(v);
          if (nu > 0 && nv > 0)
            turn = acos(std::max(scalar_type(-1), std::min(scalar_type(1),
                        gmm::vect_sp(u, v) / (nu*nv))));
        }
        w.push_back(w.back()
                    + std::max(gmm::vect_dist2(A, B)
                               / (scalar_type(1.25) * local_h(0.5*(A+B))),
                               turn / (scalar_type(40) * M_PI / 180)));
      }
      scalar_type W = w.back();
      size_type m = std::max(size_type(closed ? 3 : 1),
                             size_type(W + scalar_type(0.5)));
      size_type kmin = closed ? 0 : 1;
      for (size_type k = kmin; k < m; ++k) {
        scalar_type target = W * scalar_type(k) / scalar_type(m);
        size_type i = 0;
        while (i+1 < w.size() && w[i+1] < target) ++i;
        scalar_type lambda = (w[i+1] > w[i])
          ? (target - w[i]) / (w[i+1] - w[i]) : scalar_type(0);
        res.push_back(L[i] + lambda * (L[(i+1) % n] - L[i]));
      }
      return res;
    }

    // the points of a grid of step s nearer to the boundary than s
    std::vector<base_node> near_boundary_grid(scalar_type s) {
      std::vector<base_node> res;
      scalar_type H = std::max(h0, s);
      std::vector<size_type> nx(N);
      size_type nbc = 1, nbf = 1, nsf = size_type(std::ceil(H / s));
      for (size_type k = 0; k < N; ++k) {
        nx[k] = 1 + size_type(std::ceil((bounding_box_max[k]
                                         - bounding_box_min[k]) / H));
        nbc *= nx[k]; nbf *= nsf;
      }
      base_node C(N), P(N);
      for (size_type i = 0; i < nbc; ++i) {
        for (size_type k = 0, q = i; k < N; ++k) {
          C[k] = bounding_box_min[k] + (scalar_type(q % nx[k]) + scalar_type(0.5)) * H;
          q /= nx[k];
        }
        if (gmm::abs((*dist)(C)) > H * sqrt(scalar_type(N))) continue;
        for (size_type j = 0; j < nbf; ++j) {
          for (size_type k = 0, q = j; k < N; ++k, q /= nsf)
            P[k] = C[k] - H / scalar_type(2) + (scalar_type(q % nsf) + scalar_type(0.5)) * s;
          if (gmm::abs((*dist)(P)) <= s) res.push_back(P);
        }
      }
      return res;
    }

    // the smallest size of the elements near the boundary
    scalar_type boundary_hmin() {
      scalar_type hmin = h0;
      for (size_type ip = 0; ip < pts.size(); ++ip)
        if (pts_attr[ip]->constraints.card()
            || (*dist)(pts[ip]) > -local_h(pts[ip]))
          hmin = std::min(hmin, local_h(pts[ip]));
      return hmin;
    }

    void add_boundary_features() {
      size_type nbpt = pts.size();
      std::vector<feature_pt> corners, edges;
      std::vector<base_node> edge_lines; // the traced polylines
      // the seeds: the points near the boundary, and for a mesh of the
      // boundary, whose inner points are sparse, a grid near the boundary
      std::vector<base_node> seed(pts.begin(), pts.begin() + nbpt);
      if (surface) {
        std::vector<base_node> g = near_boundary_grid(boundary_hmin() / 2);
        seed.insert(seed.end(), g.begin(), g.end());
      }
      // corners: projections of the points near several constraints on N
      // of them
      for (size_type ip = 0; ip < seed.size(); ++ip) {
        if ((*dist)(seed[ip]) < -local_h(seed[ip])) continue;
        dal::bit_vector nc = near_constraints(seed[ip], local_h(seed[ip]));
        if (nc.card() < N) continue;
        std::vector<size_type> v;
        for (dal::bv_visitor k(nc); !k.finished(); ++k) v.push_back(k);
        if (v.size() > 8) v.resize(8);
        std::vector<size_type> sel(N);
        // all the subsets of N constraints of v
        std::function<void(size_type, size_type)> rec
          = [&](size_type start, size_type depth) {
          if (depth == N) {
            dal::bit_vector cts;
            for (size_type k = 0; k < N; ++k) cts.add(sel[k]);
            base_node Q = seed[ip];
            if (on_feature(Q, cts)
                && gmm::vect_dist2(Q, seed[ip]) < 1.5*local_h(seed[ip]))
              add_feature(corners, Q, 1e-6*h0);
            return;
          }
          for (size_type j = start; j < v.size(); ++j)
            { sel[depth] = v[j]; rec(j+1, depth+1); }
        };
        rec(0, 0);
      }
      // edges, in 3D: from the projections of the points near two
      // constraints on them, traced in both directions
      if (N == 3) {
        std::map<std::pair<size_type, size_type>, std::vector<base_node> >
          seeds, done;
        for (size_type ip = 0; ip < seed.size(); ++ip) {
          if ((*dist)(seed[ip]) < -local_h(seed[ip])) continue;
          dal::bit_vector nc = near_constraints(seed[ip], local_h(seed[ip]));
          std::vector<size_type> v;
          for (dal::bv_visitor k(nc); !k.finished(); ++k) v.push_back(k);
          for (size_type i = 0; i < v.size(); ++i)
            for (size_type j = i+1; j < v.size(); ++j) {
              dal::bit_vector ab; ab.add(v[i]); ab.add(v[j]);
              base_node Q = seed[ip];
              if (on_feature(Q, ab)
                  && gmm::vect_dist2(Q, seed[ip]) < 1.5*local_h(seed[ip]))
                seeds[std::make_pair(v[i], v[j])].push_back(Q);
            }
        }
        for (auto &sd : seeds) {
          size_type a = sd.first.first, b = sd.first.second;
          std::vector<base_node> &traced = done[sd.first];
          for (const base_node &P : sd.second) {
            bool covered = false;
            for (const base_node &T : traced)
              if (gmm::vect_dist2(T, P) < local_h(P) / scalar_type(2))
                { covered = true; break; }
            if (covered) continue;
            base_small_vector t = edge_tangent(P, a, b);
            bool closed1, corner1, closed2, corner2;
            std::vector<base_node> L1 = trace_edge(P, a, b, t, corners,
                                                   closed1, corner1);
            std::vector<base_node> L;
            if (closed1) {
              L.push_back(P); L.insert(L.end(), L1.begin(), L1.end());
            } else {
              t *= scalar_type(-1);
              std::vector<base_node> L2 = trace_edge(P, a, b, t, corners,
                                                     closed2, corner2);
              L.assign(L2.rbegin(), L2.rend());
              L.push_back(P);
              L.insert(L.end(), L1.begin(), L1.end());
            }
            traced.insert(traced.end(), L.begin(), L.end());
            edge_lines.insert(edge_lines.end(), L.begin(), L.end());
            dal::bit_vector ab; ab.add(a); ab.add(b);
            for (base_node Q : resample(L, closed1)) {
              // (the resampled points are on the chords of the polyline)
              if (!on_feature(Q, ab)) continue;
              bool near_corner = false;
              for (const auto &c : corners)
                if (gmm::vect_dist2(c.P, Q) < local_h(Q) / scalar_type(2))
                  near_corner = true;
              if (!near_corner)
                add_feature(edges, Q, local_h(Q) / scalar_type(2));
            }
          }
        }
      }
      if (noisy > 0)
        cout << "Boundary features: " << corners.size() << " corners, "
             << edges.size() << " points on edges\n";
      // the points of the grid too near the features are removed
      std::vector<feature_pt> F(corners);
      F.insert(F.end(), edges.begin(), edges.end());
      if (F.empty()) return;
      features_sampled = true;
      bgeot::kdtree tree;
      for (size_type i = 0; i < F.size(); ++i)
        tree.add_point_with_id(F[i].P, i);
      bgeot::kdtree ltree;
      for (size_type i = 0; i < edge_lines.size(); ++i)
        ltree.add_point_with_id(edge_lines[i], i);
      bgeot::kdtree_tab_type nb;
      std::vector<base_node> pts2;
      std::vector<const pt_attribute*> attr2;
      for (size_type ip = 0; ip < nbpt; ++ip) {
        if (pts_attr[ip]->fixed) { pts2.push_back(pts[ip]);
          attr2.push_back(pts_attr[ip]); continue; }
        scalar_type r = local_h(pts[ip]) / scalar_type(2);
        base_node bmin = pts[ip], bmax = pts[ip];
        for (size_type k = 0; k < N; ++k) { bmin[k] -= r; bmax[k] += r; }
        tree.points_in_box(nb, bmin, bmax);
        bool near = false;
        for (const auto &n : nb)
          if (gmm::vect_dist2(F[n.i].P, pts[ip]) < r) near = true;
        // nor too near an edge
        if (!near) {
          ltree.points_in_box(nb, bmin, bmax);
          for (const auto &n : nb)
            if (gmm::vect_dist2(edge_lines[n.i], pts[ip]) < 0.6*r) near = true;
        }
        if (!near) { pts2.push_back(pts[ip]); attr2.push_back(pts_attr[ip]); }
      }
      for (const auto &f : F)
        { pts2.push_back(f.P); attr2.push_back(get_attr(true, f.cts)); }
      pts.swap(pts2); pts_attr.swap(attr2);
    }

    void do_build_mesh(mesh &m,
                       const std::vector<base_node> &fixed_points) {

      distribute_points_regularly(fixed_points);
      // In 3D, the boundary is built first: its edges and corners are
      // sampled, the constraints of the points are frozen after 50
      // iterations and the springs are stopped after 100 iterations, the
      // optimal Delaunay triangulation smoothing doing the rest. The
      // springs alone take hundreds or thousands of iterations, mainly to
      // find the edges and corners of the boundary.
      bool boundary_first = (N == 3 && prefind != 3);
      if (boundary_first) add_boundary_features();
      if (surface) resample_boundary(scalar_type(N == 2 ? 0.75 : 0.8));
      std::vector<base_node> pts2(pts.size(),base_node(N));
      size_type count = 0, count_id = 0, count_ct = 0;
      bool pt_changed = false;
      iter_wtcc = 0;
      attracted_points.resize(0);
      attractor_points.resize(0);

      do {
        if (noisy > 1) {
          cout << "Iter " << count << " / " << count + iter_max - iter_wtcc;
          if (count && pts_prev.size() == pts.size())
            cout << ", dist_max since last delaunay ="
                 << pts_dist_max(pts, pts_prev) << ", tol=" << ttol*h0;
          cout << endl;
        }
        if (count==0 || pts_prev.size() != pts.size()
            || (pts_dist_max(pts, pts_prev) > ttol*h0 && count_id >= 5)) {
          size_type nbpt = pts.size();
          cleanup_points(); /* and copy pts to pts_prev */
          if (noisy == 1) cout << "Iter " << count << " ";
          bool mct = false;
          if (!frozen && (count_ct >= 20 || pt_changed)) {
            mct = true;
            count_ct = 0;
          }
          running_delaunay(mct);
          pt_changed = nbpt != pts.size();
          count_id = 0;
        }
        ++count_id; ++count_ct;
        pts2 = pts;

        // computation of L and L0.
        size_type nbcv = edges_mesh.convex_index().card();
        GMM_ASSERT1(nbcv != 0, "no more edges!");
        L.resize(nbcv); L0.resize(nbcv);
        scalar_type sL = 0, sL0 = 0;
        for (dal::bv_visitor ie(edges_mesh.convex_index());
             !ie.finished(); ++ie) {
          const base_node &A = pts[edges_mesh.ind_points_of_convex(ie)[0]];
          const base_node &B = pts[edges_mesh.ind_points_of_convex(ie)[1]];
          base_node C(A); C+=B; C /= scalar_type(2);
          L[ie] = gmm::vect_dist2(A, B);
          L0[ie] = edge_len(C);
          sL += pow(L[ie],scalar_type(N));
          sL0 += pow(L0[ie],scalar_type(N));
        }
        gmm::scale(L0, L0mult * pow(sL/sL0, scalar_type(1)/scalar_type(N)));

        // Moving the points with standard strategy
        base_vector X(pts.size() * N);
        standard_move_strategy(X);
        for (size_type i = 0; i < attracted_points.size(); ++i) {
          size_type npt = attracted_points[i];
          gmm::copy(attractor_points[i] - pts[npt],
                    gmm::sub_vector(X, gmm::sub_interval(npt*N, N)));
        }

        move_carefully(X);

        scalar_type maxdp = pts_dist_max(pts,pts2);
        if (noisy > 1) 
          cout << ", maxdp = " << maxdp << ", ptol = "
               << ptol << " CV=" << sqrt(maxdp)*deltat/h0 << "\n";
        ++count; ++iter_wtcc;
        if (boundary_first && !frozen && count == 50) {
          frozen = true; iter_wtcc = 0;
          attracted_points.resize(0); attractor_points.resize(0);
          if (noisy > 0) cout << "Constraints frozen\n";
        }

        if (iter_wtcc == 100) control_mesh_surface();

        // m.clear();
        // for (size_type i=0; i < t.size()/(N+1); ++i)
        //  m.add_convex_by_points(bgeot::simplex_geotrans(N,1),
        //                 dal::index_ref_iterator(pts.begin(), &t[i*(N+1)]));
        // char s[50]; snprintf(s, 49, "toto%02d.mesh", count);
        // m.write_to_file(s);

        if ( (count > 40 && sqrt(maxdp)*deltat < ptol * h0)
             || iter_wtcc>iter_max || count > 10000
             || (boundary_first && count >= 100)) {

//           {
//             m.clear();
//             adapt_mesh(m,K);
//             m.optimize_structure();
//             getfem::vtk_export exp("toto1.vtk");
//             exp.exporting(m);
//             exp.write_mesh_quality(m);
//           }

          if (noisy > 0) cout << "Mesher: " << count << " iterations\n";
          control_mesh_surface();
          // (t is rebuilt by the smoothing)
          if (surface) remove_points_near_features(scalar_type(0.3));
          // (a few sweeps for a mesh of the boundary: its inner elements only
          // have to be valid)
          if (N >= 3 && prefind != 3) odt_smoothing(surface ? 5 : boundary_first ? 30 : 10);
          final_triangulation();

          if (prefind != 3 && !surface) optimize_quality();

          // ajout d'un point au barycentre des elements trop plats :
          size_type nbpt = pts.size();
          if (prefind != 3)
             for (unsigned cv = 0; cv < gmm::mat_ncols(t); ++cv) {
              if (quality_of_element(cv) < 0.05) {
                base_node G = pts[t(0,cv)];
                for (size_type k=1; k <= N; ++k) G += pts[t(k,cv)];
                gmm::scale(G, scalar_type(1)/scalar_type(N+1));
                pts.push_back(G);
                pts_attr.push_back(get_attr(false, dal::bit_vector()));
              }
            }

          if (pts.size() != nbpt) {
            control_mesh_surface();
            final_triangulation();
            if (prefind != 3 && !surface) optimize_quality();
          }
          break;
        }


      } while (true);

      m.clear();
      if (!surface) {
        adapt_mesh(m,K);
        check_boundary_faces(m);
      } else {
        // the mesh of the outer faces: the facets (triangles in 3D) of the
        // boundary of the mesh, oriented outward, improved, then with
        // their nodes (curved for K > 1)
        adapt_mesh(m,1);
        check_boundary_faces(m);
        getfem::mesh_region border_faces;
        getfem::outer_faces_of_mesh(m, border_faces);
        std::vector<size_type> T;
        for (getfem::mr_visitor it(border_faces); !it.finished(); ++it) {
          mesh::ind_pt_face_ct fp = m.ind_points_of_face_of_convex(it.cv(),
                                                                   it.f());
          // the outward normal: away from the opposite vertex
          size_type iopp = size_type(-1);
          for (size_type k = 0; k <= N; ++k) {
            size_type ip = m.ind_points_of_convex(it.cv())[k];
            if (std::find(fp.begin(), fp.end(), ip) == fp.end()) iopp = ip;
          }
          std::vector<size_type> f(fp.begin(), fp.end());
          if (N == 3) {
            base_small_vector n = facet_normal(f[0], f[1], f[2]);
            if (gmm::vect_sp(n, pts[iopp] - pts[f[0]]) > 0)
              std::swap(f[1], f[2]);
          }
          T.insert(T.end(), f.begin(), f.end());
        }
        if (N == 3) optimize_surface(T);
        m.clear();
        for (size_type ip=0; ip < pts.size(); ++ip) {
          bgeot::small_vector<scalar_type> P = pts[ip];
          while (m.add_point(P) != ip) {
            bgeot::small_vector<scalar_type> Z(N); gmm::fill_random(Z);
            gmm::add(gmm::scaled(Z, h0/1000.0), P);
          }
        }
        bgeot::pgeometric_trans pgt1 = bgeot::simplex_geotrans(dim_type(N-1), 1);
        bgeot::pgeometric_trans pgt
          = bgeot::simplex_geotrans(dim_type(N-1), short_type(K));
        std::vector<base_node> fpts(N), nodes(pgt->nb_points());
        for (size_type i = 0; i < T.size(); i += N) {
          for (size_type k = 0; k < N; ++k) fpts[k] = pts[T[i+k]];
          for (size_type k = 0; k < pgt->nb_points(); ++k)
            nodes[k] = pgt1->transform(pgt->convex_ref()->points()[k], fpts);
          m.add_convex_by_points(pgt, nodes.begin());
        }
        if (K > 1) {
          dal::bit_vector ptdone;
          for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv) {
            std::vector<size_type> ipts(m.ind_points_of_convex(cv).begin(),
                                        m.ind_points_of_convex(cv).end());
            interpolate_face(m, ptdone, ipts, pgt->structure());
          }
        }
        // without the inner points
        mesh ms;
        for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv)
          ms.add_convex_by_points(pgt, m.points_of_convex(cv).begin());
        m.clear();
        m.copy_from(ms);
      }
      // m.write_to_file("toto.mesh");
      m.optimize_structure();


//       getfem::vtk_export exp("toto4.vtk");
//       exp.exporting(m);
//       exp.write_mesh_quality(m);

//       getfem::stored_mesh_slice sl;
//       sl.build(m, getfem::slicer_explode(0.8), 8);
//       getfem::vtk_export exp2("totoq.vtk");
//       exp2.exporting(sl);
//       exp2.write_mesh();
//       exp2.write_mesh_quality(m);
//       getfem::dx_export exp3("totoq.dx");
//       exp3.exporting(sl);
//       exp3.write_mesh();




//       getfem::stored_mesh_slice slb; slb.build(m, getfem::slicer_boundary(m), 4);
//       getfem::stored_mesh_slice sl2;
//       getfem::mesh_slicer ms(m); 


//       getfem::slicer_build_stored_mesh_slice bb(sl2);
//       ms.push_back_action(bb);
//       getfem::convex_face_ct cvlst;
//       for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv) {
//         scalar_type q = m.convex_quality_estimate(cv);
//         if (q< 0.2) 
//           cvlst.push_back(getfem::convex_face(cv));
//         //cout << "cv " << cv << ": q=" << q << "\n";
//       }
//       //ms.exec(3, cvlst);
//       sl2.merge(slb);
      

//       getfem::vtk_export exp3("totoq2.vtk");
//       exp3.exporting(sl2);
//       exp3.write_mesh();
//       exp3.write_mesh_quality(m);
    }
    

  };



  void build_mesh(mesh &m, const pmesher_signed_distance& dist,
                  scalar_type h0, const std::vector<base_node> &fixed_points,
                  size_type K, int noise, size_type iter_max, int prefind,
                  scalar_type dist_point_hull,
                  scalar_type boundary_threshold_flatness) {
    mesher mg(K, dist, getfem::mvf_constant(1), h0, m, fixed_points, noise,
              iter_max, prefind, dist_point_hull, boundary_threshold_flatness);
  }

  void build_mesh(mesh &m, const pmesher_signed_distance& dist,
                  scalar_type h0, const mesher_virtual_function &edge_len,
                  const std::vector<base_node> &fixed_points,
                  size_type K, int noise, size_type iter_max, int prefind,
                  scalar_type dist_point_hull,
                  scalar_type boundary_threshold_flatness) {
    mesher mg(K, dist, edge_len, h0, m, fixed_points, noise,
              iter_max, prefind, dist_point_hull, boundary_threshold_flatness);
  }

  // The size of the elements for a surface mesh: h0 edge_len(P) on the
  // boundary, growing as h0 + slope d(P) inside (d: distance to the
  // boundary), relative to hmax.
  struct mvf_surface_sizes : public mesher_virtual_function {
    const mesher_signed_distance &dist;
    const mesher_virtual_function &edge_len;
    scalar_type h0, hmax, slope;
    mvf_surface_sizes(const mesher_signed_distance &d,
                      const mesher_virtual_function &e, scalar_type h,
                      scalar_type hm, scalar_type s)
      : dist(d), edge_len(e), h0(h), hmax(hm), slope(s) {}
    scalar_type operator()(const base_node &P) const override {
      scalar_type d = gmm::abs(dist(P));
      return std::min(scalar_type(1),
                      std::min(h0 * edge_len(P), h0 + slope * d) / hmax);
    }
  };

  void build_surface_mesh(mesh &m, const pmesher_signed_distance& dist,
                          scalar_type h0,
                          const mesher_virtual_function &edge_len,
                          const std::vector<base_node> &fixed_points,
                          size_type K, int noise, size_type iter_max,
                          int prefind, scalar_type dist_point_hull,
                          scalar_type boundary_threshold_flatness) {
    // the volume is meshed with elements growing away from the boundary
    // (up to 8 h0, less in a thin domain), then its outer faces are kept
    base_node bmin, bmax;
    dist->bounding_box(bmin, bmax);
    scalar_type ext = gmm::vect_dist2(bmin, bmax);
    for (size_type k = 0; k < bmin.size(); ++k)
      ext = std::min(ext, bmax[k] - bmin[k]);
    scalar_type hmax = std::max(h0, std::min(8 * h0, ext / 2));
    mvf_surface_sizes sizes(*dist, edge_len, h0, hmax, 0.5);
    mesher mg(K, dist, sizes, hmax, m, fixed_points, noise, iter_max,
              prefind, dist_point_hull, boundary_threshold_flatness, true);
  }

  void build_surface_mesh(mesh &m, const pmesher_signed_distance& dist,
                          scalar_type h0,
                          const std::vector<base_node> &fixed_points,
                          size_type K, int noise, size_type iter_max,
                          int prefind, scalar_type dist_point_hull,
                          scalar_type boundary_threshold_flatness) {
    build_surface_mesh(m, dist, h0, getfem::mvf_constant(1), fixed_points, K,
                       noise, iter_max, prefind, dist_point_hull,
                       boundary_threshold_flatness);
  }

  void mvf_point_sizes::add(const std::vector<base_node> &pts, scalar_type s) {
    if (pts.empty()) return;
    GMM_ASSERT1(s > 0, "the sizes must be positive");
    if (s >= h) return;                          // no finer than the global size
    for (size_type k = 0; k < sizes.size(); ++k)
      if (gmm::abs(sizes[k] - s) <= 1e-12 * h) {
        for (const base_node &P : pts) trees[k]->add_point(P);
        return;
      }
    sizes.push_back(s);
    trees.push_back(std::make_unique<bgeot::kdtree>());
    for (const base_node &P : pts) trees.back()->add_point(P);
  }

  scalar_type mvf_point_sizes::min_size() const {
    scalar_type r = 1;
    for (scalar_type s : sizes) r = std::min(r, s / h);
    return r;
  }

  scalar_type mvf_point_sizes::operator()(const base_node &P) const {
    scalar_type r = h;
    bgeot::index_node_pair ipt;
    for (size_type k = 0; k < sizes.size(); ++k) {
      if (sizes[k] >= r) continue;
      scalar_type d = sqrt(trees[k]->nearest_neighbor(ipt, P));
      r = std::min(r, sizes[k] + slope * d);
    }
    return r / h;
  }
  
}

