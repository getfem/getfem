/*===========================================================================

 Copyright (C) 1999-2026 Yves Renard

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


#include <array>
#include <functional>
#include "getfem/getfem_regular_meshes.h"

namespace getfem
{
  void parallelepiped_regular_simplex_mesh_
  (mesh &me, dim_type N, const base_node &org,
   const base_small_vector *ivect, const size_type *iref) {
    bgeot::convex<base_node>
      pararef = *(bgeot::parallelepiped_of_reference(N));

    if (N >= 5) GMM_WARNING1("CAUTION : Simplexification in dimension >= 5 "
                             "has not been tested and the resulting mesh "
                             "should be not conformal");

    const bgeot::mesh_structure &sl
      = *(bgeot::parallelepiped_of_reference(N)->simplexified_convex());

    base_node a = org;
    size_type i, nbpt = pararef.nb_points();

    for (i = 0; i < nbpt; ++i) {
      gmm::clear(a);
      for (dim_type n = 0; n < N; ++n)
        gmm::add(gmm::scaled(ivect[n],pararef.points()[i][n]),a);
      pararef.points()[i] = a;
    }

    // bgeot::simplexify(cvt, sl, pararef.points(), N, me.eps());

    size_type nbs = sl.nb_convex();
    std::vector<size_type> tab1(N+1), tab(N), tab3(nbpt);
    size_type total = 0;
    std::fill(tab.begin(), tab.end(), 0);
    while (tab[N-1] != iref[N-1]) {
      for (a = org, i = 0; i < N; i++)
        gmm::add(gmm::scaled(ivect[i],scalar_type(tab[i])),a);
        //a.addmul(scalar_type(tab[i]), ivect[i]);

      for (i = 0; i < nbpt; i++)
        tab3[i] = me.add_point(a + pararef.points()[i]);

      for (i = 0; i < nbs; i++) {
        const mesh::ind_cv_ct &tab2 = sl.ind_points_of_convex(i);
        for (dim_type l = 0; l <= N; l++)
          // tab1[l] = tab3[tab2[l]];
          tab1[l] = tab3[(tab2[l]
                          + (((total & 1) && N != 3) ? (nbpt/2) : 0)) % nbpt];
        me.add_simplex(N, tab1.begin());
      }

      for (dim_type l = 0; l < N; l++) {
        tab[l]++; total++;
        if (l < N-1 && tab[l] >= iref[l]) { total -= tab[l]; tab[l] = 0; }
        else break;
      }
    }
  }


  void parallelepiped_regular_prism_mesh_
  (mesh &me, dim_type N, const base_node &org,
   const base_small_vector *ivect, const size_type *iref) {
    mesh aux;
    parallelepiped_regular_simplex_mesh_(aux, dim_type(N-1), org, ivect, iref);
    std::vector<base_node> ptab(2 * N);

    for (dal::bv_visitor cv(aux.convex_index()); !cv.finished(); ++cv) {
      std::copy(aux.points_of_convex(cv).begin(),
                aux.points_of_convex(cv).end(), ptab.begin());

      for (size_type k = 0; k < iref[N-1]; ++k) {

        for (dim_type j = 0; j < N; ++j) ptab[j+N] = ptab[j] + ivect[N-1];
        me.add_prism_by_points(N, ptab.begin());

        std::copy(ptab.begin()+N, ptab.end(), ptab.begin());
      }
    }
  }

  void parallelepiped_regular_mesh_
  (mesh &me, dim_type N, const base_node &org,
   const base_small_vector *ivect, const size_type *iref, bool linear_gt) {
    bgeot::convex<base_node>
      pararef = *(bgeot::parallelepiped_of_reference(N));
    base_node a = org;
    size_type i, nbpt = pararef.nb_points();

    for (i = 0; i < nbpt; ++i) {
      gmm::clear(a);
      for (dim_type n = 0; n < N; ++n)
        gmm::add(gmm::scaled(ivect[n],pararef.points()[i][n]),a);
      //a.addmul(pararef.points()[i][n], ivect[n]);
      pararef.points()[i] = a;
    }

    std::vector<size_type> tab1(N+1), tab(N), tab3(nbpt);
    size_type total = 0;
    std::fill(tab.begin(), tab.end(), 0);
    while (tab[N-1] != iref[N-1]) {
      for (a = org, i = 0; i < N; i++)
        gmm::add(gmm::scaled(ivect[i], scalar_type(tab[i])),a);
      //a.addmul(scalar_type(tab[i]), ivect[i]);

      for (i = 0; i < nbpt; i++)
        tab3[i] = me.add_point(a + pararef.points()[i]);
      me.add_convex(linear_gt ?
                    bgeot::parallelepiped_linear_geotrans(N) :
                    bgeot::parallelepiped_geotrans(N, 1), tab3.begin());

      for (dim_type l = 0; l < N; l++) {
        tab[l]++; total++;
        if (l < N-1 && tab[l] >= iref[l]) { total -= tab[l]; tab[l] = 0; }
        else break;
      }
    }
  }

  void parallelepiped_regular_pyramid_mesh_
  (mesh &me, const base_node &org,
   const base_small_vector *ivect, const size_type *iref) {
    dim_type N = 3;
    bgeot::convex<base_node>
      pararef = *(bgeot::parallelepiped_of_reference(N));
    base_node a = org, barycenter(N);
    size_type i, nbpt = pararef.nb_points();

    for (i = 0; i < nbpt; ++i) {
      gmm::clear(a);
      for (dim_type n = 0; n < N; ++n)
        gmm::add(gmm::scaled(ivect[n],pararef.points()[i][n]),a);
      //a.addmul(pararef.points()[i][n], ivect[n]);
      pararef.points()[i] = a;
      barycenter += a;
    }
    barycenter /= double(nbpt);

    std::vector<size_type> tab1(N+1), tab(N), tab3(nbpt);
    size_type total = 0;
    std::fill(tab.begin(), tab.end(), 0);
    while (tab[N-1] != iref[N-1]) {
      for (a = org, i = 0; i < N; i++)
        gmm::add(gmm::scaled(ivect[i], scalar_type(tab[i])),a);
      //a.addmul(scalar_type(tab[i]), ivect[i]);

      for (i = 0; i < nbpt; i++)
        tab3[i] = me.add_point(a + pararef.points()[i]);
      size_type ib = me.add_point(a + barycenter);
      me.add_pyramid(tab3[0],tab3[1],tab3[2],tab3[3],ib);
      me.add_pyramid(tab3[4],tab3[6],tab3[5],tab3[7],ib);
      me.add_pyramid(tab3[0],tab3[4],tab3[1],tab3[5],ib);
      me.add_pyramid(tab3[1],tab3[5],tab3[3],tab3[7],ib);
      me.add_pyramid(tab3[3],tab3[7],tab3[2],tab3[6],ib);
      me.add_pyramid(tab3[2],tab3[6],tab3[0],tab3[4],ib);

      for (dim_type l = 0; l < N; l++) {
        tab[l]++; total++;
        if (l < N-1 && tab[l] >= iref[l]) { total -= tab[l]; tab[l] = 0; }
        else break;
      }
    }
  }


  /* deformation inside a unit square  -- ugly */
  static base_node shake_func(const base_node& x) {
    base_node z(x.size());
    scalar_type c1 = 1., c2 = 1.;
    for (size_type i=0; i < x.size(); ++i) {
      c1*=(x[i]*(1.-x[i]));
      c2*=(.5 - gmm::abs(x[i]-.5));
    }
    z[0] = x[0] + c1;  // 1.
    for (size_type i=1; i < x.size(); ++i) {
      z[i] = x[i] + c2/3.; // /10
    }
    return z;
  }

  static base_node radial_deformation(const base_node& x) {
    GMM_ASSERT1(x.size() == 2, "For two-dimensional meshes only. \n");
    base_node z(x.size());
    z[0] = x[0] - 0.5 ;
    z[1] = x[1] - 0.5 ;
    scalar_type r = sqrt( z[0] * z[0] + z[1] * z[1] ) ;
    scalar_type theta = atan2(z[1], z[0]);
    if ( r < 0.5 - 1.e-6)
//        theta += 1000. * gmm::sqrt(r) * (0.5 - r) * (0.5 - r) * (0.5 - r) * (0.5 - r) * gmm::sqrt(gmm::abs(0.1 - r)) * gmm::sqrt(gmm::abs(0.15 - r))  ;
    theta += 10000. * gmm::sqrt(r) * (0.5 - r) * (0.5 - r) * (0.5 - r) * (0.5 - r) * (0.1 - r) * (0.15 - r)  ;
    z[0] = r * cos(theta) + 0.5;
    z[1] = r * sin(theta) + 0.5;
    return z;
  }

  static void noise_unit_mesh(mesh& m, std::vector<size_type> nsubdiv,
                              bgeot::pgeometric_trans pgt) {
    size_type N = nsubdiv.size();
    for (dal::bv_visitor ip(m.points().index()); !ip.finished(); ++ip) {
      bool is_border = false;
      base_node& P = m.points()[ip];
      for (size_type i=0; i < N; ++i) {
        if (gmm::abs(P[i]) < 1e-10 || gmm::abs(P[i]-1.) < 1e-10)
          is_border = true;
      }
      if (!is_border) {
        P = shake_func(P);
        if (N == 2) P = radial_deformation(P) ;
        for (size_type i=0; i < N; ++i)
          P[i] += 0.*(double(1)/double(nsubdiv[i]* pgt->complexity()))
            * gmm::random(double());
      }
    }
  }


  void regular_unit_mesh(mesh& m, std::vector<size_type> nsubdiv,
                         bgeot::pgeometric_trans pgt, bool noised) {
    mesh msh;
    dim_type N = dim_type(nsubdiv.size());
    base_node org(N); gmm::clear(org);
    std::vector<base_small_vector> vtab(N);
    for (dim_type i = 0; i < N; i++) {
      vtab[i] = base_small_vector(N); gmm::clear(vtab[i]);
      (vtab[i])[i] = 1. / scalar_type(nsubdiv[i]) * 1.;
    }
    if (pgt->basic_structure() == bgeot::simplex_structure(N)) {
      getfem::parallelepiped_regular_simplex_mesh
        (msh, N, org, vtab.begin(), nsubdiv.begin());
    } else if (pgt->basic_structure() == bgeot::parallelepiped_structure(N)) {
      getfem::parallelepiped_regular_mesh
        (msh, N, org, vtab.begin(), nsubdiv.begin());
    } else if (pgt->basic_structure() == bgeot::prism_P1_structure(N)) {
      getfem::parallelepiped_regular_prism_mesh
        (msh, N, org, vtab.begin(), nsubdiv.begin());
    } else if (pgt->basic_structure() == bgeot::pyramid_QK_structure(1)) {
      getfem::parallelepiped_regular_pyramid_mesh
        (msh, org, vtab.begin(), nsubdiv.begin());
    } else {
      GMM_ASSERT1(false, "cannot build a regular mesh for "
                  << bgeot::name_of_geometric_trans(pgt));
    }

    m.clear();
    /* build a mesh with a geotrans of degree K */
    for (dal::bv_visitor cv(msh.convex_index()); !cv.finished(); ++cv) {
      if (pgt == msh.trans_of_convex(cv)) {
        m.add_convex_by_points(msh.trans_of_convex(cv),
                               msh.points_of_convex(cv).begin());
      } else {
        std::vector<base_node> pts(pgt->nb_points());
        for (size_type i=0; i < pgt->nb_points(); ++i) {
          pts[i] = msh.trans_of_convex(cv)->transform
            (pgt->convex_ref()->points()[i], msh.points_of_convex(cv));
        }
        m.add_convex_by_points(pgt, pts.begin());
      }
    }

    /* apply a continuous deformation + some noise */
    if (noised) noise_unit_mesh(m, nsubdiv, pgt);

    m.optimize_structure(false);
  }



  void regular_mesh(mesh& m, const std::string &st) {
    std::stringstream s(st);
    bgeot::md_param PARAM;
    PARAM.read_param_file(s);

    std::string GT = PARAM.string_value("GT");
    GMM_ASSERT1(!GT.empty(), "regular mesh : you have at least to "
                "specify the geometric transformation");
    bgeot::pgeometric_trans pgt = bgeot::geometric_trans_descriptor(GT);

    size_type N = pgt->dim();
    base_small_vector org(N); gmm::clear(org);

    const auto &o = PARAM.array_value("ORG");
    if (o.size() > 0) {
      GMM_ASSERT1(o.size() == N,
                  "ORG parameter should be an array of size " << N);
      for (size_type i = 0; i < N; ++i) {
        GMM_ASSERT1(o[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "ORG should be a real array.");
        org[i] = o[i].real();
      }
    }

    bool noised = (PARAM.int_value("NOISED") != 0);

    std::vector<size_type> nsubdiv(N);
    gmm::fill(nsubdiv, 2);
    const auto &ns = PARAM.array_value("NSUBDIV");
    if (ns.size() > 0) {
      GMM_ASSERT1(ns.size() == N,
                  "NSUBDIV parameter should be an array of size " << N);
      for (size_type i = 0; i < N; ++i) {
        GMM_ASSERT1(ns[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "NSUBDIV should be an integer array");
        nsubdiv[i] = size_type(ns[i].real()+0.5);
      }
    }

    base_small_vector sizes(N);
    gmm::fill(sizes, 1.0);

    const auto &si = PARAM.array_value("SIZES");
    if (si.size() > 0) {
      GMM_ASSERT1(si.size() == N,
                  "SIZES parameter should be an array of size " << N);
      for (size_type i = 0; i < N; ++i) {
        GMM_ASSERT1(si[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "SIZES should be a real array");
        sizes[i] = si[i].real();
      }
    }

    regular_unit_mesh(m, nsubdiv, pgt, noised);

    base_matrix M(N,N);
    for (size_type i=0; i < N; ++i) M(i,i) = sizes[i];
    m.transformation(M);
    m.translation(org);

  }


  void regular_ball_mesh(mesh& m, const std::string &st) {
    std::stringstream s(st);
    bgeot::md_param PARAM;
    PARAM.read_param_file(s);

    std::string GT = PARAM.string_value("GT");
    GMM_ASSERT1(!GT.empty(), "regular ball mesh : you have at least to "
                "specify the geometric transformation");
    bgeot::pgeometric_trans pgt = bgeot::geometric_trans_descriptor(GT);

    size_type N = pgt->dim();
    base_small_vector org(N);

    const auto &o = PARAM.array_value("ORG");
    if (o.size() > 0) {
      GMM_ASSERT1(o.size() == N,
                  "ORG parameter should be an array of size " << N);
      for (size_type i = 0; i < N; ++i) {
        GMM_ASSERT1(o[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "ORG should be a real array");
        org[i] = o[i].real();
      }
    }

    // "NOISED" applies only to the interior of all merged sub-meshes
    bool noised = (PARAM.int_value("NOISED") != 0);

    size_type nsubdiv0(2), nsubdiv1(2);
    const auto &ns = PARAM.array_value("NSUBDIV");
    if (ns.size() > 0) {
      GMM_ASSERT1(ns.size() == 2,
                  "NSUBDIV parameter should be an array of size 2");
      for (size_type i = 0; i < 2; ++i)
        GMM_ASSERT1(ns[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "NSUBDIV should be an integer array");
      nsubdiv0 = size_type(ns[0].real()+0.5);
      nsubdiv1 = size_type(ns[1].real()+0.5);
    }

    scalar_type radius(1), core_ratio(M_SQRT1_2);
    const auto &si = PARAM.array_value("SIZES");
    if (si.size() > 0) {
      GMM_ASSERT1(si.size() == 1,
                  "SIZES parameter should be an array of size 1");
      GMM_ASSERT1(si[0].type_of_param() == bgeot::md_param::REAL_VALUE,
                  "SIZES should be a real array");
      radius = si[0].real();
    }
    
    std::vector<size_type> nsubdiv(N);
    gmm::fill(nsubdiv, nsubdiv0);
    regular_unit_mesh(m, nsubdiv, pgt, noised);
    std::vector<mesh> mm(N);
    for (size_type i = 0; i < N; ++i) {
      gmm::fill(nsubdiv, nsubdiv0);
      nsubdiv[i] = nsubdiv1;
      regular_unit_mesh(mm[i], nsubdiv, pgt, noised);
    }

    base_matrix M(N,N);
    for (size_type i=0; i < N; ++i) M(i,i) = core_ratio;
    m.transformation(M);

    scalar_type peel_ratio = scalar_type(1)-core_ratio; 
    for (size_type i = 0; i < N; ++i) {
      base_matrix MM(M);
      MM(i,i) = peel_ratio;
      mm[i].transformation(MM);

      std::vector<base_node> pts(mm[i].points().card(), base_node(N));
      size_type j(0);
      for (dal::bv_visitor pt(mm[i].points().index()); !pt.finished(); ++pt, ++j) {
        pts[j] = mm[i].points()[pt];
        for (unsigned k=0; k < N; ++k)
          if (k != i) pts[j][k] += (pts[j][k]/core_ratio) * pts[j][i];
      }
      j = size_type(0);
      for (dal::bv_visitor pt(mm[i].points().index()); !pt.finished(); ++pt, ++j)
          mm[i].points()[pt] = pts[j];

      base_small_vector trsl(N);
      trsl[i] = core_ratio;
      mm[i].translation(trsl);
      for (dal::bv_visitor cv(mm[i].convex_index()); !cv.finished(); ++cv)
        m.add_convex_by_points(mm[i].trans_of_convex(cv),
                               mm[i].points_of_convex(cv).begin());
    }

    std::vector<base_node> pts(m.points().card(), base_node(N));
    size_type j(0);
    for (dal::bv_visitor pt(m.points().index()); !pt.finished(); ++pt, ++j) {
      pts[j] = m.points()[pt];
      scalar_type maxcoord(0);
      size_type kmax(0);
      for (size_type k=0; k < N; ++k)
        if (gmm::abs(pts[j][k]) > maxcoord) {
          maxcoord = gmm::abs(pts[j][k]);
          kmax = k;
        }
      if (maxcoord > 1e-10) {
        scalar_type l(0), l0(0);
        for (size_type k=0; k < N; ++k) {
          if (k != kmax) {
            scalar_type theta = M_PI_4 * pts[j][k] / maxcoord;
            scalar_type c0 = std::min(scalar_type(1), maxcoord);
            pts[j][k] = c0*tan(theta)* maxcoord + (scalar_type(1)-c0)*pts[j][k];
          }
          l += pts[j][k] * pts[j][k];
        }
        l = sqrt(l);
        l0 = l/maxcoord;
        scalar_type scale(radius);
        scalar_type c(core_ratio);
        c *= std::max(scalar_type(0.3),
                      (scalar_type(1) - sqrt(l0*l0 - scalar_type(1))));
        if (l > c) {
          scale -= (l - c) / (l0 - c) * (radius - radius/(l/maxcoord));
        }
        for (size_type k=0; k < N; ++k)
          pts[j][k] *= scale;
      }
    }
    j = size_type(0);
    for (dal::bv_visitor pt(m.points().index()); !pt.finished(); ++pt, ++j)
      m.points()[pt] = pts[j];
    m.points().resort();

    size_type symmetries(PARAM.int_value("SYMMETRIES"));
    symmetries = std::min(symmetries,N);

    for (size_type sym=0; sym < N-symmetries; ++sym) {
      size_type sym0 = (sym+1) % N;
      if (sym0 != 0) {
        gmm::clear(M);
        M(sym,sym0) = scalar_type(-1);
        M(sym0,sym) = scalar_type(1);
        for (size_type i=0; i < N; ++i)
          if (i != sym && i != sym0) M(i,i) = scalar_type(1);
      } else {
        base_matrix M1(M), M2(M);
        gmm::mult(M1,M2,M);
      }
      mesh m0;
      m0.copy_from(m);
      m0.transformation(M);
      for (dal::bv_visitor cv(m0.convex_index()); !cv.finished(); ++cv)
        m.add_convex_by_points(m0.trans_of_convex(cv),
                               m0.points_of_convex(cv).begin());
    }

    m.translation(org);

  }
  void regular_ball_shell_mesh(mesh &m, const std::string &st) {
    std::stringstream s(st);
    bgeot::md_param PARAM;
    PARAM.read_param_file(s);

    std::string GT = PARAM.string_value("GT");
    GMM_ASSERT1(!GT.empty(), "regular ball mesh : you have at least to "
                "specify the geometric transformation");
    bgeot::pgeometric_trans pgt = bgeot::geometric_trans_descriptor(GT);

    // An ORG of size dim(GT)+1 requests the sphere of the given radius
    // itself (a circle in 2D, a surface in 3D) meshed with elements of
    // dimension dim(GT)
    size_type P = pgt->dim(), N = P;
    const auto &o = PARAM.array_value("ORG");
    bool surface = (o.size() == P+1);
    if (surface) N = P+1;
    base_small_vector org(N);
    if (o.size() > 0) {
      GMM_ASSERT1(o.size() == N, "ORG parameter should be an array of size "
                  << P << " (or " << P+1 << " for the sphere)");
      for (size_type i = 0; i < N; ++i) {
        GMM_ASSERT1(o[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "ORG should be a real array");
        org[i] = o[i].real();
      }
    }

    // "NOISED" applies only to the interior of all merged sub-meshes
    bool noised = (PARAM.int_value("NOISED") != 0);

    size_type nsubdiv0(3), nsubdiv1(2);
    const auto &ns = PARAM.array_value("NSUBDIV");
    if (ns.size() > 0) {
      GMM_ASSERT1(ns.size() == 2 || (surface && ns.size() == 1),
                  "NSUBDIV parameter should be an array of size 2 "
                  "(or 1 for the sphere)");
      for (size_type i = 0; i < ns.size(); ++i)
        GMM_ASSERT1(ns[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "NSUBDIV should be an integer array");
      nsubdiv0 = size_type(ns[0].real()+0.5);
      if (ns.size() > 1) nsubdiv1 = size_type(ns[1].real()+0.5);
    }

    scalar_type radius(1), thickness(0.5);
    const auto &si = PARAM.array_value("SIZES");
    if (si.size() > 0) {
      GMM_ASSERT1(si.size() == 2 || (surface && si.size() == 1),
                  "SIZES parameter should be an array of size 2 "
                  "(or 1 for the sphere)");
      for (size_type i = 0; i < si.size(); ++i)
        GMM_ASSERT1(si[i].type_of_param() == bgeot::md_param::REAL_VALUE,
                    "SIZES should be a real array");
      radius = si[0].real();
      if (si.size() > 1) thickness = si[1].real();
    }

    std::vector<size_type> nsubdiv(P, nsubdiv0);
    if (!surface) nsubdiv[P-1] = nsubdiv1;

    mesh m1;
    regular_unit_mesh(m1, nsubdiv, pgt, noised);

    // onto the shell (or the sphere): the first N-1 coordinates as angles,
    // the last one across the thickness
    std::vector<base_node> pts(m1.points().card(), base_node(N));
    size_type j(0);
    for (dal::bv_visitor pt(m1.points().index()); !pt.finished(); ++pt, ++j) {
      const base_node &x = m1.points()[pt];
      scalar_type l(1);
      for (size_type k=0; k < N-1; ++k) {
        pts[j][k] = tan(x[k]*M_PI_4);
        l += pts[j][k]*pts[j][k];
      }
      l = sqrt(l);
      scalar_type r = surface ? radius
                              : radius-thickness+thickness*x[N-1];
      for (size_type k=0; k < N-1; ++k)
        pts[j][k] *= r/l;
      pts[j][N-1] = r/l;
    }

    mesh m0;
    std::vector<size_type> ind(m1.points().index().last_true()+1);
    j = size_type(0);
    for (dal::bv_visitor pt(m1.points().index()); !pt.finished(); ++pt, ++j)
      ind[pt] = j;
    for (dal::bv_visitor cv(m1.convex_index()); !cv.finished(); ++cv) {
      std::vector<base_node> cvpts;
      for (size_type ip : m1.ind_points_of_convex(cv))
        cvpts.push_back(pts[ind[ip]]);
      m0.add_convex_by_points(m1.trans_of_convex(cv), cvpts.begin());
    }

    base_matrix M(N,N);
    for (size_type i=0; i < N-1; ++i)
      M(i,i+1) = scalar_type(1);
    M(N-1,0) = scalar_type(1);

    for (size_type i = 0; i < N; ++i) {
      m0.transformation(M);
      for (dal::bv_visitor cv(m0.convex_index()); !cv.finished(); ++cv)
	     m.add_convex_by_points(m0.trans_of_convex(cv),
                               m0.points_of_convex(cv).begin());
    }

    size_type symmetries(PARAM.int_value("SYMMETRIES"));
    symmetries = std::min(symmetries,N);

    for (size_type sym=0; sym < N-symmetries; ++sym) {
      size_type sym0 = (sym+1) % N;
      if (sym0 != 0) {
        gmm::clear(M);
        M(sym,sym0) = scalar_type(-1);
        M(sym0,sym) = scalar_type(1);
        for (size_type i=0; i < N; ++i)
          if (i != sym && i != sym0) M(i,i) = scalar_type(1);
      } else {
        base_matrix M1(M), M2(M);
        gmm::mult(M1,M2,M);
      }
      m0.copy_from(m);
      m0.transformation(M);
      for (dal::bv_visitor cv(m0.convex_index()); !cv.finished(); ++cv)
	     m.add_convex_by_points(m0.trans_of_convex(cv),
                               m0.points_of_convex(cv).begin());
    }

    if (surface) { // all the elements with the outward normal
      mesh m2;
      base_matrix G;
      std::vector<base_node> cvpts;
      for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv) {
        bgeot::pgeometric_trans pgtcv = m.trans_of_convex(cv);
        const bgeot::stored_point_tab &refpts = pgtcv->geometric_nodes();
        m.points_of_convex(cv, G);
        bgeot::geotrans_interpolation_context
          ctx(pgtcv, gmm::mean_value(refpts), G);
        base_small_vector un = bgeot::compute_unit_element_normal(ctx);
        cvpts.assign(m.points_of_convex(cv).begin(),
                     m.points_of_convex(cv).end());
        if (gmm::vect_sp(un, ctx.xreal()) < scalar_type(0)) {
          // reversed by a symmetry of the reference element:
          // xi -> 1 - xi for a segment, (xi_1, xi_2) -> (xi_2, xi_1) else
          for (size_type i = 0; i < refpts.size(); ++i) {
            base_node xs = refpts[i];
            if (P == 1) xs[0] = scalar_type(1) - xs[0];
            else std::swap(xs[0], xs[1]);
            size_type k = 0;
            while (k < refpts.size() && gmm::vect_dist2(refpts[k], xs) > 1e-10)
              ++k;
            GMM_ASSERT1(k < refpts.size(), "Unable to reverse an element");
            cvpts[i] = m.points_of_convex(cv)[k];
          }
        }
        m2.add_convex_by_points(pgtcv, cvpts.begin());
      }
      m.clear();
      m.copy_from(m2);
    }

    m.translation(org);

  }


  void split_simplices_into_parallelepipeds(const mesh &m, mesh &out) {
    mesh res;
    std::vector<size_type> first(m.convex_index().last_true() + 1);
    std::vector<base_node> nodes;
    std::vector<std::vector<size_type> > cell_others; // vertex of each axis
    for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv) {
      bgeot::pgeometric_trans pgt = m.trans_of_convex(cv);
      dim_type d = pgt->dim();
      GMM_ASSERT1(pgt->basic_structure() == bgeot::simplex_structure(d),
                  "split into parallelepipeds: simplices only (convex "
                  << cv << ")");
      bgeot::pgeometric_trans pgtq
        = bgeot::parallelepiped_geotrans(d, short_type(pgt->complexity()));
      const bgeot::stored_point_tab &R = pgtq->convex_ref()->points();
      nodes.resize(R.size());
      size_type nbc = size_type(1) << d;
      std::vector<base_node> C(nbc, base_node(d));
      std::vector<base_node> S(d + 1, base_node(d));   // the vertices
      for (size_type k = 0; k < d; ++k) S[k+1][k] = scalar_type(1);
      first[cv] = size_type(-1);
      for (size_type i = 0; i <= d; ++i) {
        std::vector<size_type> others;
        for (size_type j = 0; j <= d; ++j) if (j != i) others.push_back(j);
        // the corner b: center of gravity of the vertex i and of the
        // vertices others[k] for the bits k of b; others[0] and others[1]
        // swapped if needed for a positive orientation (in the space of
        // the mesh, when it is of the dimension of the elements)
        for (size_type pass = 0; pass < 2; ++pass) {
          for (size_type b = 0; b < nbc; ++b) {
            C[b] = S[i];
            size_type nb = 1;
            for (size_type k = 0; k < d; ++k)
              if (b & (size_type(1) << k)) { C[b] += S[others[k]]; ++nb; }
            C[b] /= scalar_type(nb);
          }
          if (pass == 1 || d < 2 || m.dim() != d) break;
          base_node P0 = pgt->transform(C[0], m.points_of_convex(cv));
          base_matrix E(d, d);
          for (size_type k = 0; k < d; ++k) {
            base_node Pk = pgt->transform(C[size_type(1) << k],
                                          m.points_of_convex(cv));
            for (size_type l = 0; l < d; ++l) E(l, k) = Pk[l] - P0[l];
          }
          if (bgeot::lu_det(E) >= scalar_type(0)) break;
          std::swap(others[0], others[1]);
        }
        for (size_type r = 0; r < R.size(); ++r) {   // multilinear map
          base_node X(d);
          for (size_type b = 0; b < nbc; ++b) {
            scalar_type w(1);
            for (size_type k = 0; k < d; ++k)
              w *= (b & (size_type(1) << k)) ? R[r][k] : scalar_type(1) - R[r][k];
            X += w * C[b];
          }
          nodes[r] = pgt->transform(X, m.points_of_convex(cv));
        }
        size_type ic = res.add_convex_by_points(pgtq, nodes.begin());
        if (ic >= cell_others.size()) cell_others.resize(ic + 1);
        cell_others[ic] = others;
        if (i == 0) first[cv] = ic;
      }
    }
    // the regions: a convex gives its d+1 cells, its face f (opposite to
    // the vertex f) the faces x_k = 0 of the cells of the other vertices,
    // k the axis of the vertex f in the cell
    for (dal::bv_visitor r(m.regions_index()); !r.finished(); ++r) {
      for (getfem::mr_visitor it(m.region(r)); !it.finished(); ++it) {
        size_type cv = it.cv();
        dim_type d = m.trans_of_convex(cv)->dim();
        if (!it.is_face()) {
          for (size_type i = 0; i <= d; ++i) res.region(r).add(first[cv] + i);
          continue;
        }
        short_type f = it.f();
        for (size_type i = 0; i <= d; ++i) {
          if (i == f) continue;
          size_type icv = first[cv] + i;
          size_type k = size_type(std::find(cell_others[icv].begin(),
                                            cell_others[icv].end(), f)
                                  - cell_others[icv].begin());
          bgeot::pgeometric_trans pq = bgeot::parallelepiped_geotrans(d, 1);
          bgeot::pconvex_structure cvs = pq->structure();
          for (short_type fq = 0; fq < cvs->nb_faces(); ++fq) {
            bool on = true;
            for (size_type l = 0; l < cvs->nb_points_of_face(fq); ++l)
              if (pq->convex_ref()->points()[cvs->ind_points_of_face(fq)[l]][k]
                  != scalar_type(0)) on = false;
            if (on) { res.region(r).add(icv, fq); break; }
          }
        }
      }
    }
    out.clear();
    out.copy_from(res);
  }

  namespace {
    // the face x_k = 0 of the reference parallelepiped of dimension d
    short_type parallelepiped_face(dim_type d, size_type k) {
      bgeot::pgeometric_trans pq = bgeot::parallelepiped_geotrans(d, 1);
      bgeot::pconvex_structure cvs = pq->structure();
      for (short_type fq = 0; fq < cvs->nb_faces(); ++fq) {
        bool on = true;
        for (size_type l = 0; l < cvs->nb_points_of_face(fq); ++l)
          if (pq->convex_ref()->points()[cvs->ind_points_of_face(fq)[l]][k]
              != scalar_type(0)) on = false;
        if (on) return fq;
      }
      GMM_ASSERT1(false, "internal error");
    }

    // Smoothing of a plane mesh of quadrilaterals (GT_QK(2,K), numbered
    // from 0): its vertices not on its boundary nor on a face of a region
    // are moved to the mean of their neighbors, a move being kept only if
    // the quadrilaterals around stay convex and positively oriented; then
    // the other nodes are computed again: a side on the boundary (or on a
    // face of a region) keeps its nodes, the other sides are straight, the
    // inner nodes are given by the Coons patch of the sides. The result is
    // in out.
    void smooth_quadrilaterals(const mesh &m, mesh &out, size_type iters) {
      size_type nbcv = m.nb_convex();
      if (nbcv == 0) { out.copy_from(m); return; }
      bgeot::pgeometric_trans pgt = m.trans_of_convex(0);
      short_type K = short_type(sqrt(scalar_type(pgt->nb_points())) - 0.5);
      size_type n1 = K + 1;               // nodes on a side
      // the node (i, j) of a cell: i + j (K+1) (lexicographic, x first)
      auto node = [&](size_type cv, size_type i, size_type j) {
        return m.ind_points_of_convex(cv)[i + j * n1];
      };
      // corners of a cell, counterclockwise: (0,0) (K,0) (K,K) (0,K)
      size_type ci[4] = {0, K, K, 0}, cj[4] = {0, 0, K, K};
      std::map<size_type, size_type> vid;   // point -> vertex number
      std::vector<std::array<size_type, 4> > cells(nbcv);
      std::vector<base_node> X;
      for (size_type cv = 0; cv < nbcv; ++cv)
        for (size_type c = 0; c < 4; ++c) {
          size_type ip = node(cv, ci[c], cj[c]);
          auto it = vid.find(ip);
          if (it == vid.end()) {
            it = vid.emplace(ip, X.size()).first;
            X.push_back(m.points()[ip]);
          }
          cells[cv][c] = it->second;
        }
      // the fixed vertices, and the sides kept (on the boundary or on a
      // face of a region): side c from the corner c to the corner c+1
      std::vector<bool> fixed(X.size(), false);
      std::vector<std::array<bool, 4> > kept(nbcv, {false, false, false, false});
      std::map<std::pair<size_type, size_type>, size_type> nb_side;
      for (size_type cv = 0; cv < nbcv; ++cv)
        for (size_type c = 0; c < 4; ++c) {
          size_type a = cells[cv][c], b = cells[cv][(c+1)%4];
          ++nb_side[std::make_pair(std::min(a, b), std::max(a, b))];
        }
      std::set<std::pair<size_type, size_type> > face_sides;
      for (dal::bv_visitor r(m.regions_index()); !r.finished(); ++r)
        for (getfem::mr_visitor it(m.region(r)); !it.finished(); ++it)
          if (it.is_face()) {
            mesh::ind_pt_face_ct fp = m.ind_points_of_face_of_convex(it.cv(),
                                                                     it.f());
            std::vector<size_type> v;
            for (size_type ip : fp) if (vid.count(ip)) v.push_back(vid[ip]);
            if (v.size() == 2)
              face_sides.insert(std::make_pair(std::min(v[0], v[1]),
                                               std::max(v[0], v[1])));
          }
      for (size_type cv = 0; cv < nbcv; ++cv)
        for (size_type c = 0; c < 4; ++c) {
          size_type a = cells[cv][c], b = cells[cv][(c+1)%4];
          auto e = std::make_pair(std::min(a, b), std::max(a, b));
          if (nb_side[e] == 1 || face_sides.count(e)) {
            kept[cv][c] = true; fixed[a] = fixed[b] = true;
          }
        }
      std::vector<std::vector<size_type> > nbrs(X.size()), around(X.size());
      for (size_type cv = 0; cv < nbcv; ++cv)
        for (size_type c = 0; c < 4; ++c) {
          size_type a = cells[cv][c], b = cells[cv][(c+1)%4];
          nbrs[a].push_back(b); nbrs[b].push_back(a);
          around[a].push_back(cv);
        }
      auto valid = [&](size_type cv) {     // convex, counterclockwise
        for (size_type c = 0; c < 4; ++c) {
          const base_node &P = X[cells[cv][c]], &A = X[cells[cv][(c+1)%4]],
            &B = X[cells[cv][(c+3)%4]];
          if ((A[0]-P[0])*(B[1]-P[1]) - (A[1]-P[1])*(B[0]-P[0]) <= 0)
            return false;
        }
        return true;
      };
      for (size_type it = 0; it < iters; ++it)
        for (size_type v = 0; v < X.size(); ++v) {
          if (fixed[v] || nbrs[v].empty()) continue;
          base_node G(2);
          for (size_type w : nbrs[v]) G += X[w];   // (each neighbor twice)
          G /= scalar_type(nbrs[v].size());
          base_node P0 = X[v];
          for (scalar_type lambda = 1; lambda > 0.1; lambda /= 2) {
            X[v] = P0 + lambda * (G - P0);
            bool ok = true;
            for (size_type cv : around[v]) if (!valid(cv)) ok = false;
            if (ok) break;
            X[v] = P0;
          }
        }
      // the nodes again
      mesh res;
      std::vector<base_node> nodes(pgt->nb_points());
      for (size_type cv = 0; cv < nbcv; ++cv) {
        // the side c at t in [0, 1], from its corner c
        auto side = [&](size_type c, scalar_type t) {
          const base_node &A = X[cells[cv][c]], &B = X[cells[cv][(c+1)%4]];
          if (!kept[cv][c] || K == 1) return base_node((1-t)*A + t*B);
          base_node r(A.size());        // Lagrange interpolation of its nodes
          for (size_type k = 0; k <= K; ++k) {
            scalar_type l = 1;
            for (size_type q = 0; q <= K; ++q)
              if (q != k) l *= (t*K - scalar_type(q)) / (scalar_type(k) - scalar_type(q));
            size_type i = 0, j = 0;      // the node k of the side c
            switch (c) {
            case 0: i = k; j = 0; break;
            case 1: i = K; j = k; break;
            case 2: i = K - k; j = K; break;
            default: i = 0; j = K - k;
            }
            r += l * m.points()[node(cv, i, j)];
          }
          return r;
        };
        for (size_type j = 0; j <= K; ++j)
          for (size_type i = 0; i <= K; ++i) {
            scalar_type u = scalar_type(i) / K, v = scalar_type(j) / K;
            base_node P = (1-v) * side(0, u) + v * side(2, 1-u)
              + (1-u) * side(3, 1-v) + u * side(1, v);
            P -= (1-u)*(1-v)*X[cells[cv][0]] + u*(1-v)*X[cells[cv][1]]
              + u*v*X[cells[cv][2]] + (1-u)*v*X[cells[cv][3]];
            nodes[i + j * n1] = P;
          }
        res.add_convex_by_points(m.trans_of_convex(cv), nodes.begin());
      }
      for (dal::bv_visitor r(m.regions_index()); !r.finished(); ++r)
        res.region(r) = m.region(r);
      out.clear();
      out.copy_from(res);
    }
  }

  void quadrangulate_triangle_mesh(const mesh &m, mesh &out,
                                   scalar_type qmin) {
    const scalar_type pi = 4 * atan(scalar_type(1));
    std::vector<size_type> tris;
    for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv) {
      bgeot::pgeometric_trans pgt = m.trans_of_convex(cv);
      GMM_ASSERT1(pgt->dim() == 2 && pgt->basic_structure()
                  == bgeot::simplex_structure(2), "quadrangulation: "
                  "triangles only (convex " << cv << ")");
      tris.push_back(cv);
    }
    size_type nmax = m.convex_index().last_true() + 1;
    auto vertex = [&](size_type cv, size_type i) {      // its point number
      return m.ind_points_of_convex(cv)[m.trans_of_convex(cv)->vertices()[i]];
    };
    // the convex regions of each triangle, the faces in a region
    std::vector<std::vector<size_type> > cv_regions(nmax);
    std::set<std::pair<size_type, short_type> > region_faces;
    for (dal::bv_visitor r(m.regions_index()); !r.finished(); ++r)
      for (getfem::mr_visitor it(m.region(r)); !it.finished(); ++it)
        if (it.is_face()) region_faces.insert(std::make_pair(it.cv(), it.f()));
        else cv_regions[it.cv()].push_back(r);

    // the candidate quadrangles: two triangles sharing an edge, the same
    // convex regions, their common edge in no region, convex
    std::map<std::pair<size_type, size_type>,
             std::vector<std::pair<size_type, short_type> > > edges;
    for (size_type cv : tris)
      for (short_type f = 0; f < 3; ++f) {
        size_type a = vertex(cv, (f+1)%3), b = vertex(cv, (f+2)%3);
        edges[std::make_pair(std::min(a, b), std::max(a, b))]
          .push_back(std::make_pair(cv, f));
      }
    struct candidate { scalar_type q; size_type t1, t2; short_type f1, f2; };
    std::vector<candidate> cands;
    for (const auto &e : edges) {
      if (e.second.size() != 2) continue;
      size_type t1 = e.second[0].first, t2 = e.second[1].first;
      short_type f1 = e.second[0].second, f2 = e.second[1].second;
      if (cv_regions[t1] != cv_regions[t2]
          || region_faces.count(e.second[0]) || region_faces.count(e.second[1]))
        continue;
      // the cycle c, a, d, b (a b: the common edge)
      size_type C[4] = { vertex(t1, f1), vertex(t1, (f1+1)%3),
                         vertex(t2, f2), vertex(t1, (f1+2)%3) };
      scalar_type sum = 0, dev = 0;
      for (size_type j = 0; j < 4; ++j) {
        base_node u = m.points()[C[(j+1)%4]] - m.points()[C[j]];
        base_node v = m.points()[C[(j+3)%4]] - m.points()[C[j]];
        scalar_type c = gmm::vect_sp(u, v)
          / (gmm::vect_norm2(u) * gmm::vect_norm2(v));
        scalar_type th = acos(std::max(scalar_type(-1),
                                       std::min(scalar_type(1), c)));
        sum += th; dev = std::max(dev, gmm::abs(th - pi/2));
      }
      if (sum < 2*pi*(1 - 1e-6)) continue;          // not convex
      scalar_type q = 1 - dev / (pi/2);
      if (q >= qmin) cands.push_back(candidate{q, t1, t2, f1, f2});
    }
    std::sort(cands.begin(), cands.end(),
              [](const candidate &x, const candidate &y) { return x.q > y.q; });
    std::vector<size_type> paired(nmax, size_type(-1));
    std::vector<candidate> quads;
    for (const candidate &c : cands)          // greedy matching, the best first
      if (paired[c.t1] == size_type(-1) && paired[c.t2] == size_type(-1)) {
        paired[c.t1] = c.t2; paired[c.t2] = c.t1;
        quads.push_back(c);
      }

    // the cells: each quadrangle split into four, each triangle left into
    // three (the parallelepipeds of its vertices), their nodes mapped
    mesh res;
    short_type face_k[2] = { parallelepiped_face(2, 0),
                             parallelepiped_face(2, 1) };
    // the faces of the region faces: (triangle, face) -> (cell, face)
    std::map<std::pair<size_type, short_type>,
             std::vector<std::pair<size_type, short_type> > > new_faces;
    std::vector<std::vector<size_type> > cells_of(nmax);
    std::vector<base_node> nodes;
    std::vector<base_node> S(3, base_node(2));          // reference vertices
    S[1][0] = S[2][1] = scalar_type(1);
    auto bilinear = [](const base_node *corner, const base_node &x) {
      return (1-x[0])*(1-x[1])*corner[0] + x[0]*(1-x[1])*corner[1]
        + (1-x[0])*x[1]*corner[2] + x[0]*x[1]*corner[3];
    };
    // adds the parallelepiped of corners Q (Q1 order, in the reference
    // space of the map) of degree K, its nodes mapped by map, positively
    // oriented (the axes swapped otherwise, swapped then true)
    auto add_cell = [&](base_node *Q, short_type K,
                        const std::function<base_node(const base_node&)> &map,
                        bool &swapped) {
      bgeot::pgeometric_trans pgtq = bgeot::parallelepiped_geotrans(2, K);
      const bgeot::stored_point_tab &R = pgtq->convex_ref()->points();
      swapped = false;
      if (m.dim() == 2) {
        base_node P0 = map(Q[0]), P1 = map(Q[1]), P2 = map(Q[2]);
        if ((P1[0]-P0[0])*(P2[1]-P0[1]) - (P1[1]-P0[1])*(P2[0]-P0[0]) < 0)
          { std::swap(Q[1], Q[2]); swapped = true; }
      }
      nodes.resize(R.size());
      for (size_type r = 0; r < R.size(); ++r)
        nodes[r] = map(bilinear(Q, R[r]));
      return res.add_convex_by_points(pgtq, nodes.begin());
    };

    for (const candidate &c : quads) {
      size_type t1 = c.t1, t2 = c.t2;
      short_type K = short_type(m.trans_of_convex(t1)->complexity());
      // the corners c, a, d, b: (triangle, local vertex) of each, the
      // triangle and its face of each side (j, j+1)
      size_type li1[3], li2[3];                 // local vertices
      li1[0] = c.f1; li1[1] = (c.f1+1)%3; li1[2] = (c.f1+2)%3;
      size_type a = vertex(t1, li1[1]), b = vertex(t1, li1[2]);
      li2[0] = c.f2;
      li2[1] = (vertex(t2, (c.f2+1)%3) == a) ? (c.f2+1)%3 : (c.f2+2)%3;
      li2[2] = 3 - li2[0] - li2[1];
      GMM_ASSERT1(vertex(t2, li2[2]) == b, "internal error");
      size_type side_t[4] = { t1, t2, t2, t1 };
      size_type side_p[4] = { li1[0], li2[1], li2[0], li2[2] }; // from
      size_type side_q[4] = { li1[1], li2[0], li2[2], li1[0] }; // to
      // (side 3: from b to c, b local li1[2] in t1)
      side_p[3] = li1[2];
      short_type side_f[4];   // the face of the triangle on the side
      for (size_type j = 0; j < 4; ++j)
        side_f[j] = short_type(3 - side_p[j] - side_q[j]);
      auto edge = [&](size_type j, scalar_type s) {
        size_type t = side_t[j];
        return m.trans_of_convex(t)->transform
          ((1-s) * S[side_p[j]] + s * S[side_q[j]], m.points_of_convex(t));
      };
      // the Coons patch of the four sides: corners 0 c, 1 a, 2 d, 3 b in
      // the order (0,0), (1,0), (1,1), (0,1)
      base_node P00 = edge(0, 0), P10 = edge(1, 0), P11 = edge(2, 0),
        P01 = edge(3, 0);
      std::function<base_node(const base_node&)> coons
        = [&](const base_node &x) {
        scalar_type u = x[0], v = x[1];
        base_node r = (1-v) * edge(0, u) + v * edge(2, 1-u)
          + (1-u) * edge(3, 1-v) + u * edge(1, v);
        r -= (1-u)*(1-v)*P00 + u*(1-v)*P10 + u*v*P11 + (1-u)*v*P01;
        return r;
      };
      base_node Rc[4] = { base_node(2), base_node(2), base_node(2),
                          base_node(2) };
      Rc[1][0] = 1; Rc[2][0] = Rc[2][1] = 1; Rc[3][1] = 1;
      base_node center(2); center[0] = center[1] = 0.5;
      for (size_type j = 0; j < 4; ++j) {
        base_node Q[4] = { Rc[j], 0.5*(Rc[j] + Rc[(j+1)%4]),
                           0.5*(Rc[j] + Rc[(j+3)%4]), center };
        bool swapped;
        size_type ic = add_cell(Q, K, coons, swapped);
        cells_of[t1].push_back(ic); cells_of[t2].push_back(ic);
        // its faces on the sides j (x_1 = 0) and j-1 (x_0 = 0)
        size_type jp = (j+3)%4;
        new_faces[std::make_pair(side_t[j], side_f[j])]
          .push_back(std::make_pair(ic, face_k[swapped ? 0 : 1]));
        new_faces[std::make_pair(side_t[jp], side_f[jp])]
          .push_back(std::make_pair(ic, face_k[swapped ? 1 : 0]));
      }
    }
    for (size_type cv : tris) {
      if (paired[cv] != size_type(-1)) continue;
      bgeot::pgeometric_trans pgt = m.trans_of_convex(cv);
      short_type K = short_type(pgt->complexity());
      std::function<base_node(const base_node&)> map
        = [&](const base_node &x) {
        return pgt->transform(x, m.points_of_convex(cv));
      };
      for (size_type i = 0; i < 3; ++i) {
        size_type o[2] = { (i+1)%3, (i+2)%3 };
        base_node Q[4] = { S[i], 0.5*(S[i] + S[o[0]]), 0.5*(S[i] + S[o[1]]),
                           (S[0] + S[1] + S[2]) / scalar_type(3) };
        bool swapped;
        size_type ic = add_cell(Q, K, map, swapped);
        if (swapped) std::swap(o[0], o[1]);
        cells_of[cv].push_back(ic);
        // its face x_k = 0: on the edge (i, o[1-k]), the face o[k] of the
        // triangle
        for (size_type k = 0; k < 2; ++k)
          new_faces[std::make_pair(cv, short_type(o[k]))]
            .push_back(std::make_pair(ic, face_k[k]));
      }
    }
    // the regions
    for (dal::bv_visitor r(m.regions_index()); !r.finished(); ++r)
      for (getfem::mr_visitor it(m.region(r)); !it.finished(); ++it) {
        if (!it.is_face()) {
          for (size_type ic : cells_of[it.cv()]) res.region(r).add(ic);
          continue;
        }
        auto nf = new_faces.find(std::make_pair(it.cv(), it.f()));
        if (nf != new_faces.end())
          for (const auto &p : nf->second) res.region(r).add(p.first, p.second);
      }
    if (m.dim() == 2) smooth_quadrilaterals(res, out, 20);
    else { out.clear(); out.copy_from(res); }
  }

}  /* end of namespace getfem.                                             */
