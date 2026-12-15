/*===========================================================================

 Copyright (C) 2000-2026 Yves Renard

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

#include "getfem/bgeot_torus.h"
#include "getfem/dal_singleton.h"
#include "getfem/getfem_integration.h"
#include "gmm/gmm_dense_lu.h"
#include "getfem/bgeot_permutations.h"
#include "getfem/bgeot_geotrans_inv.h"
#include "getfem/getfem_im_list.h"
#include "getfem/dal_naming_system.h"
#include "getfem/getfem_omp.h"
#include "getfem/getfem_torus.h"

namespace getfem {

  /*
   * dummy integration method
   */
  static pintegration_method im_none(im_param_list &params,
                               std::vector<dal::pstatic_stored_object> &) {
    GMM_ASSERT1(params.size() == 0, "IM_NONE does not accept any parameter");
    return std::make_shared<integration_method>();
  }

  /* ******************************************************************** */
  /* Exact integral of a monomial on the reference simplex of dimension    */
  /* n (used to build the Newton-Cotes formulae).                          */
  /* ******************************************************************** */

  static long_scalar_type
  simplex_int_monomial(const bgeot::power_index &power, dim_type n) {
    long_scalar_type res = LONG_SCAL(1);
    short_type fa = 1;
    bgeot::power_index::const_iterator itm = power.begin(),
      itme = power.end();
    for ( ; itm != itme; ++itm)
      for (int k = 1; k <= *itm; ++k, ++fa)
        res *= long_scalar_type(k) / long_scalar_type(fa);

    for (int k = 0; k < n; k++) { res /= long_scalar_type(fa); fa++; }
    return res;
  }

  /* ********************************************************************* */
  /* Approximated integration                                              */
  /* ********************************************************************* */

  void approx_integration::add_point(const base_node &pt,
                                     scalar_type w,
                                     short_type f,
                                     bool include_empty) {
    GMM_ASSERT1(!valid, "Impossible to modify a valid integration method.");
    if (gmm::abs(w) > 1.0E-15 || include_empty) {
      ++f;
      if (gmm::abs(w) <= 1.0E-15) w = scalar_type(0);
      GMM_ASSERT1(f <= cvr->structure()->nb_faces(), "Wrong argument.");
      size_type i = pt_to_store[f].search_node(pt);
      if (i == size_type(-1)) {
        i = pt_to_store[f].add_node(pt);
        int_coeffs.resize(int_coeffs.size() + 1);
        for (size_type j = f; j <= cvr->structure()->nb_faces(); ++j)
          repartition[j] += 1;
        for (size_type j = int_coeffs.size(); j > repartition[f]; --j)
          int_coeffs[j-1] = int_coeffs[j-2];
        int_coeffs[repartition[f]-1] = 0.0;
      }
      int_coeffs[((f == 0) ? 0 : repartition[f-1]) + i] += w;
    }
  }

  void approx_integration::add_point_norepeat(const base_node &pt,
                                              scalar_type w,
                                              short_type f) {
    short_type f2 = f; ++f2;
    if (pt_to_store[f2].search_node(pt) == size_type(-1)) add_point(pt,w,f);
  }

  void approx_integration::add_point_full_symmetric(base_node pt,
                                                    scalar_type w) {
    dim_type n = cvr->structure()->dim();
    dim_type k;
    base_node pt2(n);
    if (n+1 == cvr->structure()->nb_faces()) {
      // simplices
      // for a point at (x,y) you have to consider the other points
      // at (y,x) (x,1-x-y) (1-x-y,x) (y,1-x-y) (1-x-y,y)
      base_node pt3(n+1);
      std::copy(pt.begin(), pt.end(), pt3.begin());
      pt3[n] = 1;  for (k = 0; k < n; ++k) pt3[n] -= pt[k];
      std::vector<int> ind(n); std::fill(ind.begin(), ind.end(), 0);
      std::vector<bool> ind2(n+1);
      for (;;) {

        std::fill(ind2.begin(), ind2.end(), false);
        bool good = true;
        for (k = 0; k < n; ++k)
          if (ind2[ind[k]]) { good = false; break; } else ind2[ind[k]] = true;
        if (good) {
          for (k = 0; k < n; ++k) pt2[k] = pt3[ind[k]];
          add_point_norepeat(pt2, w);
        }
        ind[0]++; k = 0;
        while(ind[k] == n+1) { ind[k++] = 0; if (k == n) return; ind[k]++; }
      }
    }

    else if (cvr->structure()->nb_points() == (size_type(1) << n)) {
      // parallelepidedic
      for (size_type i = 0; i < (size_type(1) << n); ++i) {
        for (k = 0; k < n; ++k)
          if (i & (size_type(1) << k)) pt2[k]=pt[k]; else pt2[k] = 1.0-pt[k];
        add_point_norepeat(pt2, w);
      }
    }
    else
      GMM_ASSERT1(false, "Fully symmetric option is only valid for"
                  "simplices and parallelepipedic elements");
  }

  void approx_integration::add_method_on_face(pintegration_method ppi,
                                              short_type f) {
    papprox_integration pai = ppi->approx_method();
    GMM_ASSERT1(!valid, "Impossible to modify a valid integration method.");
    GMM_ASSERT1(*key_of_stored_object(pai->structure())
                == *key_of_stored_object(structure()->faces_structure()[f]),
                "structures missmatch");
    GMM_ASSERT1(ppi->type() == IM_APPROX, "Impossible with IM_NONE.");

    dim_type N = pai->structure()->dim();
    scalar_type det = 1.0;
    base_node pt(N+1);
    std::vector<base_node> pts(N);
    for (size_type i = 0; i < N; ++i)
      pts[i] = (cvr->dir_points_of_face(f))[i+1]
             - (cvr->dir_points_of_face(f))[0];
    if (N) {
      base_matrix a(N+1, N), b(N, N), tmp(N, N);
      for (dim_type i = 0; i < N+1; ++i)
        for (dim_type j = 0; j < N; ++j)
          a(i, j) = pts[j][i];

      gmm::mult(gmm::transposed(a), a, b);
      det = ::sqrt(gmm::abs(gmm::lu_det(b)));
    }
    for (size_type i = 0; i < pai->nb_points_on_convex(); ++i) {
      pt = (cvr->dir_points_of_face(f))[0];
      for (dim_type j = 0; j < N; ++j)
        pt += pts[j] * ((*(pai->pintegration_points()))[i])[j];
      add_point(pt, pai->coeff(i) * det, f);
    }
  }

  void approx_integration::valid_method() {
    std::vector<base_node> ptab(int_coeffs.size());
    // std::vector<scalar_type> int_coeffs2(int_coeffs);
    size_type i = 0;
    for (short_type f = 0; f <= cvr->structure()->nb_faces(); ++f) {
      // size_type j = i;
      for (PT_TAB::const_iterator it = pt_to_store[f].begin();
           it != pt_to_store[f].end(); ++it /* , ++j */) {
        // int_coeffs[i] = int_coeffs2[j];
        ptab[i++] = *it;
      }
    }
    GMM_ASSERT1(i == int_coeffs.size(), "internal error.");
    pint_points = bgeot::store_point_tab(ptab);
    pt_to_store = std::vector<PT_TAB>();
    valid = true;
  }


  /* ********************************************************************* */
  /* methods stored in getfem_im_list.h                                    */
  /* ********************************************************************* */

  /// search a method in getfem_im_list.h
  static pintegration_method
  im_list_integration(std::string name,
                      std::vector<dal::pstatic_stored_object> &dependencies) {
    // cerr << "searching " << name << endl;
    for (int i = 0; i < NB_IM; ++i)
      if (!name.compare(im_desc_tab[i].method_name)) {
        bgeot::pgeometric_trans pgt
          = bgeot::geometric_trans_descriptor(im_desc_tab[i].geotrans_name);
        dim_type N = pgt->structure()->dim();
        base_node pt(N);
        auto pai = std::make_shared<approx_integration>(pgt->convex_ref());
        size_type fr = im_desc_tab[i].firstreal;
        for (size_type j = 0; j < im_desc_tab[i].nb_points; ++j) {
          for (dim_type k = 0; k < N; ++k)
            pt[k] = atof(im_desc_real[fr+j*(N+1)+k]);
          // pt[k] = LONG_SCALAR_ATOF(im_desc_real[fr+j*(N+1)+k]);

          switch (im_desc_node_type[im_desc_tab[i].firsttype + j]) {
          case 2: {
            base_node pt2(pt.size());
            for (bgeot::permutation p(pt.size()); !p.finished(); ++p) {
              p.apply_to(pt,pt2);
              pai->add_point_full_symmetric(pt2,
                                            atof(im_desc_real[fr+j*(N+1)+N]));
              // pai->add_point_full_symmetric(pt2,
              //                LONG_SCALAR_ATOF(im_desc_real[fr+j*(N+1)+N]));
            }
          } break;
          case 1: {
            pai->add_point_full_symmetric(pt,atof(im_desc_real[fr+j*(N+1)+N]));
            // pai->add_point_full_symmetric(pt,
            //                   LONG_SCALAR_ATOF(im_desc_real[fr+j*(N+1)+N]));
          } break;
          case 0: {
            pai->add_point(pt, atof(im_desc_real[fr+j*(N+1)+N]));
            // pai->add_point(pt,LONG_SCALAR_ATOF(im_desc_real[fr+j*(N+1)+N]));
          } break;
          default: GMM_ASSERT1(false, "");
          }
        }

        for (short_type f = 0; N > 0 && f < pgt->structure()->nb_faces(); ++f)
          pai->add_method_on_face
            (int_method_descriptor
             (im_desc_face_meth[im_desc_tab[i].firstface + f]), f);

        pai->valid_method();
        // cerr << "finding " << name << endl;

        pintegration_method p(std::make_shared<integration_method>(pai));
        dependencies.push_back(p->approx_method()->ref_convex());
        dependencies.push_back(p->approx_method()->pintegration_points());
        return p;
      }
    return pintegration_method();
  }


  /* ********************************************************************* */
  /* Gauss method.                                                         */
  /* ********************************************************************* */

  struct Legendre_polynomials {
    std::vector<base_poly> polynomials;
    std::vector<std::vector<long_scalar_type>> roots;
    int nb_lp;
    Legendre_polynomials() : nb_lp(-1) {}
    void init(short_type de) {
      polynomials.resize(de+2);
      roots.resize(de+2);
      if (nb_lp < 0) {
        polynomials[0] = base_poly(1,0);
        polynomials[0].one();
        polynomials[1] = base_poly(1,1,0);
        roots[1].resize(1);
        roots[1][0] = 0.0;
        nb_lp = 1;
      }
      while (nb_lp < de) {
        ++nb_lp;
        polynomials[nb_lp] =
          (base_poly(1,1,0) * polynomials[nb_lp-1]
           * ((2.0 * long_scalar_type(nb_lp) - 1.0) / long_scalar_type(nb_lp)))
          + (polynomials[nb_lp-2]
           * ((1.0 - long_scalar_type(nb_lp)) / long_scalar_type(nb_lp)));
        roots[nb_lp].resize(nb_lp);
        roots[nb_lp][nb_lp/2] = 0.0;
        long_scalar_type a = -1.0, b, c, d, e, cv, ev, ecart, ecart2;
        for (int k = 0; k < nb_lp / 2; ++k) { // + symetry ...
          b = roots[nb_lp-1][k];

          c = a, d = b;
          cv = polynomials[nb_lp].eval(&c);
          int imax = 10000;
          ecart = 2.0 * (d - c);
          while(c != d) {
            --imax; if (imax == 0) break;
            e = (c + d) / 2.0;
            ecart2 = d - c; if (ecart2 >= ecart) break;
            ecart = ecart2;
            ev = polynomials[nb_lp].eval(&e);
            if (ev * cv < 0.) { d = e; } else { c = e; cv = ev; }
          }

          roots[nb_lp][k] = c;
          roots[nb_lp][nb_lp-k-1] = -c;
          a = b;
        }
      }
    }
  };

  struct gauss_approx_integration_ : public approx_integration {
    gauss_approx_integration_(short_type nbpt);
  };

  gauss_approx_integration_::gauss_approx_integration_(short_type nbpt) {
    GMM_ASSERT1(nbpt <= 32000, "too much points");

    cvr = bgeot::simplex_of_reference(1);
    std::vector<base_node> int_points(nbpt+2);
    int_coeffs.resize(nbpt+2);
    repartition.resize(3);
    repartition[0] = nbpt;
    repartition[1] = nbpt + 1;
    repartition[2] = nbpt + 2;

    Legendre_polynomials Lp;
    Lp.init(nbpt);

    for (short_type i = 0; i < nbpt; ++i) {
      int_points[i].resize(1);
      long_scalar_type lr = Lp.roots[nbpt][i];
      int_points[i][0] = 0.5 + 0.5 * bgeot::to_scalar(lr);
      int_coeffs[i] = bgeot::to_scalar((1.0 - gmm::sqr(lr))
                    / gmm::sqr( long_scalar_type(nbpt)
                               * (Lp.polynomials[nbpt-1].eval(&lr))));
    }

    int_points[nbpt].resize(1);
    int_points[nbpt][0] = 1.0; int_coeffs[nbpt] = 1.0;

    int_points[nbpt+1].resize(1);
    int_points[nbpt+1][0] = 0.0; int_coeffs[nbpt+1] = 1.0;
    pint_points = bgeot::store_point_tab(int_points);
    valid = true;
  }


  static pintegration_method
  gauss1d(im_param_list &params,
          std::vector<dal::pstatic_stored_object> &dependencies) {
    GMM_ASSERT1(params.size() == 1, "Bad number of parameters : "
                << params.size() << " should be 1.");
    GMM_ASSERT1(params[0].type() == 0, "Bad type of parameters");
    int n = int(::floor(params[0].num() + 0.01));
    GMM_ASSERT1(n >= 0 && n < 32000 && double(n) == params[0].num(),
                "Bad parameters");
    if (n & 1) {
      std::stringstream name;
      name << "IM_GAUSS1D(" << n-1 << ")";
      return int_method_descriptor(name.str());
    }
    else {
      papprox_integration
        pai = std::make_shared<gauss_approx_integration_>(short_type(n/2 + 1));
      pintegration_method p = std::make_shared<integration_method>(pai);
      dependencies.push_back(p->approx_method()->ref_convex());
      dependencies.push_back(p->approx_method()->pintegration_points());
      return p;
    }
  }

  /* ********************************************************************* */
  /* integration on simplexes                                              */
  /* ********************************************************************* */

  struct Newton_Cotes_approx_integration_ : public approx_integration
  {
    // void calc_base_func(base_poly &p, short_type K, base_node &c) const;
    Newton_Cotes_approx_integration_(dim_type nc, short_type k);
  };

  Newton_Cotes_approx_integration_::Newton_Cotes_approx_integration_
  (dim_type nc, short_type k)
    : approx_integration(bgeot::simplex_of_reference(nc)) {
    size_type R = bgeot::alpha(nc,k);

    base_node c(nc);
    if (nc == 0)
      add_point(c, scalar_type(1));
    else {
      c.fill(scalar_type(0.0));
      if (k == 0)
        c.fill(1.0 / scalar_type(nc+1));

      gmm::dense_matrix<long_scalar_type> M(R, R);
      std::vector<long_scalar_type> F(R), U(R);
      std::vector<bgeot::power_index> base(R);
      std::vector<base_node> nodes(R);

      bgeot::power_index pi(nc);

      size_type sum = 0;
      if (k != 0 && nc > 0)
        for (size_type r = 0; r < R; ++r, ++pi) {
          base[r] = pi;
          nodes[r] = c;
          size_type l = 0;
          c[l] += 1.0 / scalar_type(k);
          sum++;
          while (sum > k) {
            sum -= int(floor(0.5+(c[l] * k)));
            c[l++] = 0.0;
            if (l == nc)
              break;
            c[l] += 1.0 / scalar_type(k);
            sum++;
          }
        }
      else // not sure if the following loop is really necessary
        for (size_type r = 0; r < R; ++r, ++pi) {
          base[r] = pi;
          nodes[r] = c;
        }
//       if (nc == 1) {
//         M = bgeot::vsmatrix<long_scalar_type>((R+1)/2, (R+1)/2);
//         U = F = bgeot::vsvector<long_scalar_type>((R+1)/2);
//         gmm::clear(M);
//       }

      for (size_type r = 0; r < R; ++r) {
//         if (nc == 1) {
//           if (r < (R+1)/2) {
//             F[r] = simplex_int_monomial(base[R-1-r], nc);
//             cout << "F[" << r << "] = " << F[r] << endl;
//           }
//         }
//         else {
          F[r] = simplex_int_monomial(base[r], nc);
          //cout << "F[" << r << "] = " << F[r] << endl;
//         }
        for (size_type q = 0; q < R; ++q) {
//           if (nc == 1) {
//             if (r < (R+1)/2) {
//               if (q < (R+1)/2)
//                 M(r, q) += bgeot::eval_monomial(base[R-1-r], nodes[q].begin());
//               else
//                 M(r, R-1-q) += bgeot::eval_monomial(base[R-1-r],
//          nodes[q].begin());
//             }
//           }
//           else
            M(r, q) = bgeot::eval_monomial(base[r], nodes[q].begin());
        }
      }

      gmm::lu_solve(M, U, F);
      for (size_type r = 0; r < R; ++r)
        add_point(nodes[r], bgeot::to_scalar(U[r]));

      std::stringstream name2;
      name2 << "IM_NC(" << int(nc-1) << "," << int(k) << ")";
      for (short_type f = 0; f < structure()->nb_faces(); ++f)
        add_method_on_face(int_method_descriptor(name2.str()), f);
    }
    valid_method();
  }

  static pintegration_method
  Newton_Cotes(im_param_list &params,
               std::vector<dal::pstatic_stored_object> &dependencies) {
    GMM_ASSERT1(params.size() == 2, "Bad number of parameters : "
                << params.size() << " should be 2.");
    GMM_ASSERT1(params[0].type() == 0 && params[1].type() == 0,
                "Bad type of parameters");
    int n = int(::floor(params[0].num() + 0.01));
    int k = int(::floor(params[1].num() + 0.01));
    GMM_ASSERT1(n >= 0 && n < 100 && k >= 0 && k <= 150 &&
                double(n) == params[0].num() && double(k) == params[1].num(),
                "Bad parameters");
    papprox_integration
      pai = std::make_shared<Newton_Cotes_approx_integration_>(dim_type(n),
                                                               short_type(k));
    pintegration_method p = std::make_shared<integration_method>(pai);
    dependencies.push_back(p->approx_method()->ref_convex());
    dependencies.push_back(p->approx_method()->pintegration_points());
    return p;
  }

  /* ********************************************************************* */
  /* integration on direct product of convex structures                    */
  /* ********************************************************************* */

  struct a_int_pro_integration : public approx_integration
  {
    a_int_pro_integration(papprox_integration a, papprox_integration b);
  };


  a_int_pro_integration::a_int_pro_integration(papprox_integration a,
                                               papprox_integration b) {
    cvr = bgeot::convex_ref_product(a->ref_convex(), b->ref_convex());
    size_type n1 = a->nb_points_on_convex();
    size_type n2 = b->nb_points_on_convex();
    std::vector<base_node> int_points;
    int_points.resize(n1 * n2);
    int_coeffs.resize(n1 * n2);
    repartition.resize(cvr->structure()->nb_faces()+1);
    repartition[0] = n1 * n2;
    for (size_type i1 = 0; i1 < n1; ++i1)
      for (size_type i2 = 0; i2 < n2; ++i2) {
        int_coeffs[i1 + i2 * n1] = a->coeff(i1) * b->coeff(i2);
        int_points[i1 + i2 * n1].resize(dim());
        std::copy(a->point(i1).begin(), a->point(i1).end(),
                  int_points[i1 + i2 * n1].begin());
        std::copy(b->point(i2).begin(), b->point(i2).end(),
                  int_points[i1 + i2 * n1].begin() + a->dim());
      }
    short_type f = 0;
    for (short_type f1 = 0; f1 < a->structure()->nb_faces(); ++f1, ++f) {
      n1 = a->nb_points_on_face(f1);
      n2 = b->nb_points_on_convex();
      size_type w = repartition[f];
      repartition[f+1] = w + n1 * n2;
      int_points.resize(repartition[f+1]);
      int_coeffs.resize(repartition[f+1]);
      for (size_type i1 = 0; i1 < n1; ++i1)
        for (size_type i2 = 0; i2 < n2; ++i2) {
          int_coeffs[w + i1 + i2 * n1] = a->coeff_on_face(f1, i1)
            * b->coeff(i2);
          int_points[w + i1 + i2 * n1].resize(dim());
          std::copy(a->point_on_face(f1, i1).begin(),
                    a->point_on_face(f1, i1).end(),
                    int_points[w + i1 + i2 * n1].begin());
          std::copy(b->point(i2).begin(), b->point(i2).end(),
                    int_points[w + i1 + i2 * n1].begin() + a->dim());
        }
    }
    for (short_type f2 = 0; f2 < b->structure()->nb_faces(); ++f2, ++f) {
      n1 = a->nb_points_on_convex();
      n2 = b->nb_points_on_face(f2);
      size_type w = repartition[f];
      repartition[f+1] = w + n1 * n2;
      int_points.resize(repartition[f+1]);
      int_coeffs.resize(repartition[f+1]);
      for (size_type i1 = 0; i1 < n1; ++i1)
        for (size_type i2 = 0; i2 < n2; ++i2) {
          int_coeffs[w + i1 + i2 * n1] = a->coeff(i1)
            * b->coeff_on_face(f2, i2);
          int_points[w + i1 + i2 * n1].resize(dim());
          std::copy(a->point(i1).begin(), a->point(i1).end(),
                    int_points[w + i1 + i2 * n1].begin());
          std::copy(b->point_on_face(f2, i2).begin(),
                    b->point_on_face(f2, i2).end(),
                    int_points[w + i1 + i2 * n1].begin() + a->dim());
        }
    }
    pint_points = bgeot::store_point_tab(int_points);
    valid = true;
  }

  static pintegration_method
  product_approx(im_param_list &params,
                 std::vector<dal::pstatic_stored_object> &dependencies) {
    GMM_ASSERT1(params.size() == 2, "Bad number of parameters : "
                << params.size() << " should be 2.");
    GMM_ASSERT1(params[0].type() == 1 && params[1].type() == 1,
                "Bad type of parameters");
    pintegration_method a = params[0].method();
    pintegration_method b = params[1].method();
    GMM_ASSERT1(a->type() == IM_APPROX && b->type() == IM_APPROX,
                "Bad parameters");
    papprox_integration
      pai = std::make_shared<a_int_pro_integration>(a->approx_method(),
                                                    b->approx_method());
    pintegration_method p = std::make_shared<integration_method>(pai);
    dependencies.push_back(p->approx_method()->ref_convex());
    dependencies.push_back(p->approx_method()->pintegration_points());
    return p;
  }



  /* ********************************************************************* */
  /* integration on parallelepiped with Newton Cotes formulae              */
  /* ********************************************************************* */

  static pintegration_method
  Newton_Cotes_para(im_param_list &params,
                    std::vector<dal::pstatic_stored_object> &) {
    GMM_ASSERT1(params.size() == 2, "Bad number of parameters : "
                << params.size() << " should be 2.");
    GMM_ASSERT1(params[0].type() == 0 && params[1].type() == 0,
                "Bad type of parameters");
    int n = int(::floor(params[0].num() + 0.01));
    int k = int(::floor(params[1].num() + 0.01));
    GMM_ASSERT1(n > 0 && n < 100 && k >= 0 && k <= 150 &&
                double(n) == params[0].num() && double(k) == params[1].num(),
                "Bad parameters");

    std::stringstream name;
    if (n == 1)
      name << "IM_NC(1," << k << ")";
    else
      name << "IM_PRODUCT(IM_NC_PARALLELEPIPED(" << n-1 << "," << k
           << "),IM_NC(1," << k << "))";
    return int_method_descriptor(name.str());
  }

  static pintegration_method
  Newton_Cotes_prism(im_param_list &params,
                     std::vector<dal::pstatic_stored_object> &) {
    GMM_ASSERT1(params.size() == 2, "Bad number of parameters : "
                << params.size() << " should be 2.");
    GMM_ASSERT1(params[0].type() == 0 && params[1].type() == 0,
                "Bad type of parameters");
    int n = int(::floor(params[0].num() + 0.01));
    int k = int(::floor(params[1].num() + 0.01));
    GMM_ASSERT1(n > 1 && n < 100 && k >= 0 && k <= 150 &&
                double(n) == params[0].num() && double(k) == params[1].num(),
                "Bad parameters");

    std::stringstream name;
    name << "IM_PRODUCT(IM_NC(" << n-1 << "," << k << "),IM_NC(1,"
         << k << "))";
    return int_method_descriptor(name.str());
  }

  /* ********************************************************************* */
  /* integration on parallelepiped with Gauss formulae                     */
  /* ********************************************************************* */

  static pintegration_method
  Gauss_paramul(im_param_list &params,
                std::vector<dal::pstatic_stored_object> &) {
    GMM_ASSERT1(params.size() == 2, "Bad number of parameters : "
                << params.size() << " should be 2.");
    GMM_ASSERT1(params[0].type() == 0 && params[1].type() == 0,
                "Bad type of parameters");
    int n = int(::floor(params[0].num() + 0.01));
    int k = int(::floor(params[1].num() + 0.01));
    GMM_ASSERT1(n > 0 && n < 100 && k >= 0 && k <= 150 &&
                double(n) == params[0].num() && double(k) == params[1].num(),
                "Bad parameters");

    std::stringstream name;
    if (n == 1)
      name << "IM_GAUSS1D(" << k << ")";
    else
      name << "IM_PRODUCT(IM_GAUSS_PARALLELEPIPED(" << n-1 << "," << k
           << "),IM_GAUSS1D(" << k << "))";
    return int_method_descriptor(name.str());
  }

  /* ******************************************************************** */
  /*    Quasi-polar integration                                           */
  /* ******************************************************************** */

  struct quasi_polar_integration : public approx_integration {
    quasi_polar_integration(papprox_integration base_im,
                            size_type ip1, size_type ip2=size_type(-1)) :
      approx_integration
      ((base_im->structure() == bgeot::parallelepiped_structure(3)) ?
       bgeot::pyramid_QK_of_reference(1)
       : bgeot::simplex_of_reference(base_im->dim()))  {
      size_type N = base_im->dim();

      enum { SQUARE, PRISM, TETRA_CYL, PRISM2, PYRAMID } what;
      if (N == 2) what = SQUARE;
      else if (base_im->structure() == bgeot::prism_P1_structure(3))
        what = (ip2 == size_type(-1) || ip1 == ip2) ? PRISM2 : PRISM;
      else if (base_im->structure() == bgeot::simplex_structure(3))
        what = TETRA_CYL;
      else if (base_im->structure() == bgeot::parallelepiped_structure(3))
        what = PYRAMID;
      else GMM_ASSERT1(false, "Incoherent integration method");

      // The first geometric transformation collapse a face of
      // a parallelepiped or collapse a parrallelepiped on a pyramid.
      // The second geometric transformation chooses the orientation.
      // The third is used for the TETRA_CYL case only.
      bgeot::pgeometric_trans pgt1 = bgeot::parallelepiped_geotrans(N,1);
      std::vector<base_node> nodes1 = pgt1->convex_ref()->points();
      bgeot::pgeometric_trans pgt2 = bgeot::simplex_geotrans(N, 1);
      std::vector<base_node> nodes2(N+1);
      if (what == PYRAMID) {
        pgt2 = bgeot::pyramid_QK_geotrans(1);
        nodes2.resize(5);
      }
      std::vector<size_type> other_nodes; // for the construction of node2
      bgeot::pgeometric_trans pgt3 = bgeot::simplex_geotrans(N, 1);
      std::vector<base_node> nodes3(N+1);

      switch (what) {
      case SQUARE :
        nodes1[3] = nodes1[1];
        nodes2[ip1] = nodes1[1]; ip2 = ip1;
        other_nodes.push_back(0);
        other_nodes.push_back(2);
        break;
      case PRISM :
        nodes1[4] = nodes1[0]; nodes1[5] = nodes1[1];
        nodes2[ip1] = nodes1[0];
        nodes2[ip2] = nodes1[1];
        other_nodes.push_back(2);
        other_nodes.push_back(6);
        break;
      case TETRA_CYL :
        nodes3[0] = nodes1[0]; nodes3[1] = nodes1[1];
        nodes3[2] = nodes1[2]; nodes3[3] = nodes1[4];
        // nodes1[4] = nodes1[0]; nodes1[7] = base_node(1.0, 1.0, 2.0);
        nodes2[ip1] = nodes1[1]; ip2 = ip1;
        other_nodes.push_back(0);
        other_nodes.push_back(2);
        other_nodes.push_back(4);
        break;
      case PRISM2 :
        nodes2[ip1] = nodes1[4];
        other_nodes.push_back(0);
        other_nodes.push_back(1);
        other_nodes.push_back(2);
        break;
      case PYRAMID :
        ip2 = ip1 = 0;
        nodes1[0] =  base_node(-1.,-1., 0.);
        nodes1[1] =  base_node( 1.,-1., 0.);
        nodes1[2] =  base_node(-1., 1., 0.);
        nodes1[3] =  base_node( 1., 1., 0.);
        nodes1[4] =  base_node( 0., 0., 1.);
        nodes1[5] =  nodes1[6] = nodes1[7] =  nodes1[4];
        nodes2[ip1] = nodes1[0];
        other_nodes.push_back(4);
        other_nodes.push_back(3);
        other_nodes.push_back(2);
        other_nodes.push_back(1);
      }

      for (size_type i = 0; i <= nodes2.size()-1; ++i)
        if (i != ip1 && i != ip2) {
          GMM_ASSERT3(!other_nodes.empty(), "");
          nodes2[i] = nodes1[other_nodes.back()];
          other_nodes.pop_back();
        }

      base_matrix G1, G2, G3;
      base_matrix K(N, N), grad(N, N), K3(N, N), K4(N, N);
      base_node normal1(N), normal2(N);
      bgeot::geotrans_inv_convex gic(nodes2, pgt2);
      scalar_type J1, J2, J3(1), J4(1);

      bgeot::vectors_to_base_matrix(G1, nodes1);
      bgeot::vectors_to_base_matrix(G2, nodes2);

      for (size_type nc = 0; nc < 2; ++nc) {

        if (what == TETRA_CYL) {
          if (nc == 1) nodes3[0] = nodes1[3];
          bgeot::vectors_to_base_matrix(G3, nodes3);
          pgt3->poly_vector_grad(nodes1[0], grad);
          gmm::mult(gmm::transposed(grad), gmm::transposed(G3), K3);
          J3 = gmm::abs(gmm::lu_inverse(K3)); /* = 1 */
        }

        for (size_type i=0; i <  base_im->nb_points(); ++i) {

          gmm::copy(gmm::identity_matrix(), K4); J4 = J1 = scalar_type(1);

          size_type fp = size_type(-1); // Search the face number in the
          if (i >= base_im->nb_points_on_convex()) { // original element
            size_type ii = i - base_im->nb_points_on_convex();
            for (short_type ff=0; ff < base_im->structure()->nb_faces(); ++ff) {
              if (ii < base_im->nb_points_on_face(ff)) { fp = ff; break; }
              else ii -= base_im->nb_points_on_face(ff);
            }
            normal1 =  base_im->ref_convex()->normals()[fp];
          }

          base_node P = base_im->point(i);
          if (what == TETRA_CYL) {
            P = pgt3->transform(P, nodes3);
            scalar_type x = P[0], y = P[1], one_minus_z = 1.0 - P[2];
            K4(0, 1) = - y / one_minus_z;
            K4(1, 1) = 1.0 - x / one_minus_z;
            K4(2, 1) = - x * y / gmm::sqr(one_minus_z);
            J4 = gmm::abs(gmm::lu_det(K4));
            P[1] *= (1.0 - x / one_minus_z);
          }
          if (what == PRISM2) {
             scalar_type x = P[0], y = P[1], one_minus_z = 1.0 - P[2];
             K4(0,0) = one_minus_z; K4(2,0) = -x;
             K4(1,1) = one_minus_z; K4(2,1) = -y;
             J4 = gmm::abs(gmm::lu_det(K4));
             P[0] *= one_minus_z;
             P[1] *= one_minus_z;
          }

          base_node P1 = pgt1->transform(P, nodes1), P2(N);
          pgt1->poly_vector_grad(P, grad);
          gmm::mult(gmm::transposed(grad), gmm::transposed(G1), K);
          J1 = gmm::abs(gmm::lu_det(K)) * J3 * J4;

          if (fp != size_type(-1) && J1 > 1E-10 && J4 > 1E-10) {
            if (what == TETRA_CYL) {
              gmm::mult(K3, normal1, normal2);
              normal1 = normal2;
            }
            gmm::lu_inverse(K4);
            gmm::lu_inverse(K);
            gmm::mult(K4, normal1, normal2);
            gmm::mult(K, normal2, normal1);
            normal2 = normal1;
            J1 *= gmm::vect_norm2(normal2);
            normal2 /= gmm::vect_norm2(normal2);
          }
          gic.invert(P1, P2);
          GMM_ASSERT1(pgt2->convex_ref()->is_in(P2) < 1E-8,
                      "Point not in the convex ref : " << P2);

          pgt2->poly_vector_grad(P2, grad);
          gmm::mult(gmm::transposed(grad), gmm::transposed(G2), K);
          J2 = gmm::abs(gmm::lu_det(K)); /* = 1 */

          if (i <  base_im->nb_points_on_convex())
            add_point(P2, base_im->coeff(i)*J1/J2, short_type(-1));
          else if (J1 > 1E-10) {
            short_type f = short_type(-1);
            for (short_type ff = 0; ff < pgt2->structure()->nb_faces(); ++ff)
              if (gmm::abs(pgt2->convex_ref()->is_in_face(ff, P2)) < 1E-8) {
                GMM_ASSERT1(f == short_type(-1),
                            "An integration point is common to two faces");
                f = ff;
              }
            if (f != short_type(-1)) {
              gmm::mult(K, normal2, normal1);
              add_point(P2,base_im->coeff(i)*J1*gmm::vect_norm2(normal1)/J2,f);
            }
            // else { cout << "Point " << P2 << " eliminated" << endl; }
          }
        }
        if (what != TETRA_CYL) break;
      }
      valid_method();
    }
  };


  static pintegration_method
  quasi_polar(im_param_list &params,
              std::vector<dal::pstatic_stored_object> &dependencies) {
    GMM_ASSERT1(params.size() >= 1 && params[0].type() == 1,
                "Bad parameters for quasi polar integration: the first "
                "parameter should be an integration method");
    pintegration_method a = params[0].method();
    GMM_ASSERT1(a->type()==IM_APPROX,"need an approximate integration method");
    int ip1 = 0, ip2 = 0;
    if (a->approx_method()->structure() == bgeot::parallelepiped_structure(3)) {
      GMM_ASSERT1(params.size() == 1, "Bad number of parameters");
    } else {
      GMM_ASSERT1(params.size() == 2 || params.size() == 3,
                  "Bad number of parameters : " << params.size()
                  << " should be 2 or 3.");
      GMM_ASSERT1(params[1].type() == 0
                  && params.back().type() == 0, "Bad type of parameters");
      ip1 = int(::floor(params[1].num() + 0.01));
      ip2 = int(::floor(params.back().num() + 0.01));
    }
    int N = a->approx_method()->dim();
    GMM_ASSERT1(N >= 2 && N <= 3 && ip1 >= 0 && ip2 >= 0 && ip1 <= N
                && ip2 <= N, "Bad parameters");

    papprox_integration
      pai = std::make_shared<quasi_polar_integration>(a->approx_method(),
                                                      ip1, ip2);
    pintegration_method p = std::make_shared<integration_method>(pai);
    dependencies.push_back(p->approx_method()->ref_convex());
    dependencies.push_back(p->approx_method()->pintegration_points());
    return p;
  }

  static pintegration_method
  pyramid(im_param_list &params,
          std::vector<dal::pstatic_stored_object> &dependencies) {
    GMM_ASSERT1(params.size() == 1 && params[0].type() == 1,
                "Bad parameters for pyramid integration: the first "
                "parameter should be an integration method");
    pintegration_method a = params[0].method();
    GMM_ASSERT1(a->type()==IM_APPROX,"need an approximate integration method");
    int N = a->approx_method()->dim();
    GMM_ASSERT1(N == 3, "Bad parameters");

    papprox_integration
      pai = std::make_shared<quasi_polar_integration>(a->approx_method(), 0, 0);
    pintegration_method p = std::make_shared<integration_method>(pai);
    dependencies.push_back(p->approx_method()->ref_convex());
    dependencies.push_back(p->approx_method()->pintegration_points());
    return p;
  }



  /* ******************************************************************** */
  /*    Naming system                                                     */
  /* ******************************************************************** */

  pintegration_method
  structured_composite_int_method(im_param_list &,
                                  std::vector<dal::pstatic_stored_object> &);
  pintegration_method HCT_composite_int_method(im_param_list &params,
   std::vector<dal::pstatic_stored_object> &dependencies);

  pintegration_method QUADC1_composite_int_method(im_param_list &params,
   std::vector<dal::pstatic_stored_object> &dependencies);

  pintegration_method pyramid_composite_int_method(im_param_list &params,
   std::vector<dal::pstatic_stored_object> &dependencies);

  struct im_naming_system : public dal::naming_system<integration_method> {
    im_naming_system() : dal::naming_system<integration_method>("IM") {
      add_suffix("NONE",im_none);
      add_suffix("PRODUCT", product_approx);
      add_suffix("GAUSS1D", gauss1d);
      add_suffix("NC", Newton_Cotes);
      add_suffix("NC_PARALLELEPIPED", Newton_Cotes_para);
      add_suffix("NC_PRISM", Newton_Cotes_prism);
      add_suffix("GAUSS_PARALLELEPIPED", Gauss_paramul);
      add_suffix("QUASI_POLAR", quasi_polar);
      add_suffix("PYRAMID", pyramid);
      add_suffix("STRUCTURED_COMPOSITE",
                 structured_composite_int_method);
      add_suffix("HCT_COMPOSITE",
                 HCT_composite_int_method);
      add_suffix("QUADC1_COMPOSITE",
                 QUADC1_composite_int_method);
      add_suffix("PYRAMID_COMPOSITE",
                 pyramid_composite_int_method);
      add_generic_function(im_list_integration);
    }
  };

  pintegration_method int_method_descriptor(std::string name,
                                            bool throw_if_not_found) {
    size_type i = 0;
    return dal::singleton<im_naming_system>::instance().method
      (name, i, throw_if_not_found);
  }

  std::string name_of_int_method(pintegration_method p) {
    if (!(p.get())) return "IM_NONE";
    return dal::singleton<im_naming_system>::instance().shorter_name_of_method(p);
  }

  // allows the add of an integration method.
  void add_integration_name(std::string name,
                        dal::naming_system<integration_method>::pfunction f) {
    dal::singleton<im_naming_system>::instance().add_suffix(name, f);
  }


  /* Fonctions pour la ref. directe.                                     */


  static pintegration_method
  classical_approx_im_(bgeot::pconvex_structure cvs, dim_type degree) {
    size_type n = cvs->dim();
    std::stringstream name;

    if(bgeot::is_torus_structure(cvs) && n == 3) n = 2;

    degree = std::max<dim_type>(degree, 1);
    bgeot::pconvex_structure a, b;
    if (bgeot::basic_structure(cvs) == bgeot::simplex_structure(dim_type(n))) {
      /* Identifying P1-simplexes. */
      switch (n) {
      case 0: return int_method_descriptor("IM_NC(0,0)");
      case 1: name << "IM_GAUSS1D"; break;
      case 2: name << "IM_TRIANGLE"; break;
      case 3: name << "IM_TETRAHEDRON"; break;
      case 4: name << "IM_SIMPLEX4D"; break;
      case 5: name << "IM_SIMPLEX5D"; break;
      case 6: name << "IM_SIMPLEX6D"; break;
      default: GMM_ASSERT1(false, "no approximate integration method "
                           "for simplexes of dimension " << n);
      }
      for (size_type k = degree; k < size_type(degree+10); ++k) {
        std::stringstream name2;
        name2 << name.str() << "(" << k << ")";
        pintegration_method im = int_method_descriptor(name2.str(), false);
        if (im) return im;
      }
      GMM_ASSERT1(false, "could not find an " << name.str()
                  << " of degree >= " << int(degree));
    } else if (bgeot::basic_structure(cvs) == bgeot::pyramid_QK_structure(1)) {
      GMM_ASSERT1(n == 3, "Wrong dimension");
      // the map from the cube adds degree 2 (Jacobian (1-z)^2)
      name << "IM_PYRAMID(IM_GAUSS_PARALLELEPIPED(3," << degree + 2 << "))";
    } else if (cvs->is_product(&a,&b) ||
               (bgeot::basic_structure(cvs).get() &&
                bgeot::basic_structure(cvs)->is_product(&a,&b))) {
      name << "IM_PRODUCT("
           << name_of_int_method(classical_approx_im_(a,degree)) << ","
           << name_of_int_method(classical_approx_im_(b,degree)) << ")";
    } else GMM_ASSERT1(false, "unknown convex structure!");
    return int_method_descriptor(name.str());
  }

  pintegration_method classical_approx_im(bgeot::pgeometric_trans pgt,
                                          dim_type degree) {
    THREAD_SAFE_STATIC bgeot::pgeometric_trans pgt_last = nullptr;
    THREAD_SAFE_STATIC dim_type degree_last;
    THREAD_SAFE_STATIC pintegration_method im_last = nullptr;
    if (pgt_last == pgt && degree == degree_last)
      return im_last;
    im_last = classical_approx_im_(pgt->structure(),degree);
    degree_last = degree;
    pgt_last = pgt;
    return im_last;
  }

  const pintegration_method &im_none() {
    THREAD_SAFE_STATIC pintegration_method im_last = nullptr;
     if (!im_last) im_last = int_method_descriptor("IM_NONE");
     return im_last;
  }

  /* try to integrate all monomials up to order 'order' and return the
     max. error */
  scalar_type test_integration_error(papprox_integration pim, dim_type order) {
    short_type dim = pim->dim();
    bgeot::pconvex_structure cvs = bgeot::basic_structure(pim->structure());
    size_type nbp = cvs->nb_points();
    int kind = -1; // 0 : simplex, 1 : parallelepiped, 2 : prism
    if (nbp == size_type(dim+1) && cvs == bgeot::simplex_structure(dim))
      kind = 0;
    else if (nbp == (size_type(1) << dim)
             && cvs == bgeot::parallelepiped_structure(dim))
      kind = 1;
    else if (nbp == size_type(2*dim) && cvs == bgeot::prism_P1_structure(dim))
      kind = 2;
    GMM_ASSERT1(kind >= 0, "This element is not taken into account");
    opt_long_scalar_type error(0);
    for (bgeot::power_index idx(dim); idx.degree() <= order; ++idx) {
      opt_long_scalar_type sum(0), realsum;
      for (size_type i=0; i < pim->nb_points_on_convex(); ++i) {
        opt_long_scalar_type prod = pim->coeff(i);
        for (size_type d=0; d < dim; ++d)
          prod *= pow(opt_long_scalar_type(pim->point(i)[d]), idx[d]);
        sum += prod;
      }
      // exact integral of the monomial on the reference element
      if (kind == 0)
        realsum = simplex_int_monomial(idx, dim_type(dim));
      else {
        size_type ds = (kind == 1) ? 0 : dim-1; // simplex part for prisms
        bgeot::power_index idxs(ds);
        for (size_type d = 0; d < ds; ++d) idxs[d] = idx[d];
        realsum = (ds > 0) ? simplex_int_monomial(idxs, dim_type(ds))
                           : long_scalar_type(1);
        for (size_type d = ds; d < dim; ++d)
          realsum /= long_scalar_type(idx[d] + 1);
      }
      error = std::max(error, gmm::abs(realsum-sum));
    }
    return bgeot::to_scalar(error);
  }

  papprox_integration get_approx_im_or_fail(pintegration_method pim) {
    GMM_ASSERT1(pim->type() == IM_APPROX,  "error estimate work only with "
                "approximate integration methods");
    return pim->approx_method();
  }

}  /* end of namespace getfem.                                           */
