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

#include "getfem/getfem_contact_and_friction_common.h"
#include "getfem/getfem_generic_assembly.h"
#ifndef _WIN32
#include <unistd.h>
#endif

namespace getfem {

  void compute_normal(const fem_interpolation_context &ctx,
                      size_type face, bool in_reference_conf,
                      const model_real_plain_vector &coeff,
                      base_node &n0, base_node &n,
                      base_matrix &grad) {
      if (face == size_type(short_type(-1))) {
        // inside an element of a curve in 2D or a surface in 3D (shell):
        // its unit normal, oriented by its parametrization
        n0 = bgeot::compute_unit_element_normal(ctx);
        GMM_ASSERT1(n0.size() == ctx.N(), "Contact boundaries are faces of "
                    "elements, or elements of curves in 2D and surfaces "
                    "in 3D");
      } else
        n0 = bgeot::compute_normal(ctx, face);
      if (in_reference_conf) {
        n = n0;
      } else {
        ctx.pf()->interpolation_grad(ctx, coeff, grad, dim_type(ctx.N()));
        gmm::add(gmm::identity_matrix(), grad);
        scalar_type J = bgeot::lu_inverse(&(*(grad.begin())), ctx.N());
        if (J <= scalar_type(0)) {GMM_WARNING1("Inverted element !" << J);
            gmm::mult(gmm::transposed(grad), n0, n);
            gmm::scale(n, gmm::sgn(J));
            //cout<< "n0 =" <<  n0 << "n =" <<n<< endl;
            //cout<< "x0=" <<  ctx.xref() << "x =" <<ctx.xreal()<< endl;
            }
       else {
        gmm::mult(gmm::transposed(grad), n0, n);
        gmm::scale(n, gmm::sgn(J));} // Test
      }
  }

  struct proj_pt_surf_cost_function_object {
    size_type N;
    scalar_type EPS;
    const base_node &x0, &x;
    fem_interpolation_context &ctx;
    const model_real_plain_vector &coeff;
    const std::vector<base_small_vector> &ti;
    bool ref_conf;
    mutable base_node dxy;
    mutable base_matrix grad, gradtot;

    scalar_type operator()(const base_small_vector& a) const {
      base_node xx = x0;
      for (size_type i= 0; i < N-1; ++i) xx += a[i] * ti[i];
      ctx.set_xref(xx);
      if (!ref_conf) {
        ctx.pf()->interpolation(ctx, coeff, dxy, dim_type(N));
        dxy += ctx.xreal() - x;
      } else
        dxy = ctx.xreal() - x;
      return gmm::vect_norm2(dxy)/scalar_type(2);
    }

    scalar_type operator()(const base_small_vector& a,
                           base_small_vector &grada) const {
      base_node xx = x0;
      for (size_type i = 0; i < N-1; ++i) xx += a[i] * ti[i];
      ctx.set_xref(xx);
      // N x P, with P = N-1 for an element of a curve in 2D or a surface
      // in 3D (a shell)
      gmm::resize(gradtot, N, gmm::mat_ncols(ctx.K()));
      if (!ref_conf) {
        ctx.pf()->interpolation(ctx, coeff, dxy, dim_type(N));
        dxy += ctx.xreal() - x;
        ctx.pf()->interpolation_grad(ctx, coeff, grad, dim_type(N));
        gmm::add(gmm::identity_matrix(), grad);
        gmm::mult(grad, ctx.K(), gradtot);
      } else {
        dxy = ctx.xreal() - x;
        gmm::copy(ctx.K(), gradtot);
      }
      for (size_type i = 0; i < N-1; ++i)
        grada[i] = gmm::vect_sp(gradtot, ti[i], dxy);
      return gmm::vect_norm2(dxy)/scalar_type(2);
    }
    void operator()(const base_small_vector& a,
                    base_matrix &hessa) const {
      base_small_vector b = a;
      base_small_vector grada(N-1), gradb(N-1);
      (*this)(b, grada);
      for (size_type i = 0; i < N-1; ++i) {
        b[i] += EPS;
        (*this)(b, gradb);
        for (size_type j = 0; j < N-1; ++j)
          hessa(j, i) = (gradb[j] - grada[j])/EPS;
        b[i] -= EPS;
      }
    }

    proj_pt_surf_cost_function_object
    (const base_node &x00, const base_node &xx,
     fem_interpolation_context &ctxx,
     const model_real_plain_vector &coefff,
     const std::vector<base_small_vector> &tii,
     scalar_type EPSS, bool rc)
      : N(gmm::vect_size(xx)), EPS(EPSS), x0(x00), x(xx),
        ctx(ctxx), coeff(coefff), ti(tii), ref_conf(rc),
        dxy(N), grad(N,N), gradtot(N,N) {}

  };

  struct raytrace_pt_surf_cost_function_object {
    size_type N;
    const base_node &x0, &x;
    fem_interpolation_context &ctx;
    const model_real_plain_vector &coeff;
    const std::vector<base_small_vector> &ti;
    const std::vector<base_small_vector> &Ti;
    bool ref_conf;
    mutable base_node dxy, xx;
    mutable base_matrix grad, gradtot;

    // xx = x0 + sum_i a[i] ti[i], the point of the face in the reference
    // element
    void set_point(const base_small_vector& a) const {
      size_type P = gmm::vect_size(x0);
      scalar_type *p = xx.begin();
      std::copy(x0.begin(), x0.end(), p);
      for (size_type i = 0; i < N-1; ++i) {
        const scalar_type ai = a[i], *t = ti[i].begin();
        for (size_type k = 0; k < P; ++k) p[k] += ai * t[k];
      }
      ctx.set_xref(xx);
    }

    void operator()(const base_small_vector& a,
                    base_small_vector &res) const {
      set_point(a);
      if (!ref_conf) {
        ctx.pf()->interpolation(ctx, coeff, dxy, dim_type(N));
        dxy += ctx.xreal() - x;
      } else
        dxy = ctx.xreal() - x;
      for (size_type i = 0; i < N-1; ++i)
        res[i] = gmm::vect_sp(dxy, Ti[i]);
    }

    void operator()(const base_small_vector& a,
                    base_matrix &hessa) const {
      set_point(a);
      // N x P, with P = N-1 for an element of a curve in 2D or a surface
      // in 3D (a shell)
      gmm::resize(gradtot, N, gmm::mat_ncols(ctx.K()));
      if (!ref_conf) {
        ctx.pf()->interpolation_grad(ctx, coeff, grad, dim_type(N));
        gmm::add(gmm::identity_matrix(), grad);
        gmm::mult(grad, ctx.K(), gradtot);
      } else {
        gmm::copy(ctx.K(), gradtot);
      }
      for (size_type i = 0; i < N-1; ++i)
        for (size_type j = 0; j < N-1; ++j)
          hessa(j, i) = gmm::vect_sp(gradtot, ti[i], Ti[j]);
    }


    raytrace_pt_surf_cost_function_object
    (const base_node &x00, const base_node &xx,
     fem_interpolation_context &ctxx,
     const model_real_plain_vector &coefff,
     const std::vector<base_small_vector> &tii,
     const std::vector<base_small_vector> &Tii,
     bool rc)
      : N(gmm::vect_size(xx)), x0(x00), x(xx),
        ctx(ctxx), coeff(coefff), ti(tii), Ti(Tii), ref_conf(rc),
        dxy(N), xx(gmm::vect_size(x00)), grad(N,N), gradtot(N,N) {}

  };

  static inline scalar_type vect_sp_(size_type N, const scalar_type *a,
                                     const scalar_type *b) {
    scalar_type r(0);
    for (size_type i = 0; i < N; ++i) r += a[i] * b[i];
    return r;
  }

  // An orthonormal basis t[0..N-2] of the hyperplane orthogonal to the unit
  // vector n: the canonical vectors orthogonalized, the best conditioned
  // first (deterministic: random vectors made the contact detection, and
  // the Newton iterations of a contact problem, differ from run to run)
  static void tangent_basis(const base_small_vector &n,
                            std::vector<base_small_vector> &t) {
    size_type N = gmm::vect_size(n);
    GMM_ASSERT1(N <= 3, "tangent_basis: dimension > 3");
    scalar_type nn[3], tt[2][3], v[3];
    std::copy(n.begin(), n.end(), nn);
    bool used[3] = {false, false, false};
    for (size_type k = 0; k+1 < N; ++k) {
      size_type best = 0;
      scalar_type best_norm(-1);
      for (size_type j = 0; j < N; ++j) {
        if (used[j]) continue;
        for (size_type i = 0; i < N; ++i) v[i] = scalar_type(i == j);
        scalar_type s = vect_sp_(N, v, nn);
        for (size_type i = 0; i < N; ++i) v[i] -= s * nn[i];
        for (size_type l = 0; l < k; ++l) {
          s = vect_sp_(N, v, tt[l]);
          for (size_type i = 0; i < N; ++i) v[i] -= s * tt[l][i];
        }
        scalar_type nv = gmm::sqrt(vect_sp_(N, v, v));
        if (nv > best_norm)
          { best_norm = nv; best = j; std::copy(v, v+N, tt[k]); }
      }
      used[best] = true;
      scalar_type inv = scalar_type(1) / best_norm; // as small_vector /=
      for (size_type i = 0; i < N; ++i) tt[k][i] *= inv;
      gmm::resize(t[k], N);
      std::copy(tt[k], tt[k]+N, t[k].begin());
    }
  }

  //=========================================================================
  //
  //  Raytracing interpolate transformation for generic assembly
  //
  //=========================================================================

  class  raytracing_interpolate_transformation
    : public virtual_interpolate_transformation {
  protected:
    // Structure describing a contact boundary
    struct contact_boundary {
      size_type region;            // Boundary number
      const getfem::mesh_fem *mfu; // F.e.m. for the displacement.
      std::string dispname;        // Variable name for the displacement
      mutable const model_real_plain_vector *U;      // Displacement
      mutable model_real_plain_vector U_unred; // Unreduced displacement
      bool slave;

      contact_boundary()
        : region(-1), mfu(0), dispname(""), U(0), U_unred(0), slave(false) {}
      contact_boundary(size_type r, const mesh_fem *mf, const std::string &dn,
                       bool sl)
        : region(r), mfu(mf), dispname(dn), slave(sl) {}
    };

    struct face_box_info {     // Additional information for a face box
      size_type ind_boundary;  // Boundary number
      size_type ind_element;   // Element number
      short_type ind_face;     // Face number in element
      base_small_vector mean_normal;   // Mean outward normal unit vector
      face_box_info()
        : ind_boundary(-1), ind_element(-1), ind_face(-1), mean_normal(0) {}
      face_box_info(size_type ib, size_type ie,
                    short_type iff, const base_small_vector &n)
        : ind_boundary(ib), ind_element(ie), ind_face(iff), mean_normal(n) {}
    };

    scalar_type release_distance;  // Limit distance beyond which the contact
                                   // will not be considered.

    std::vector<contact_boundary> contact_boundaries;
    typedef std::map<const mesh *, std::vector<size_type> > mesh_boundary_cor;
    mesh_boundary_cor boundary_for_mesh;

    class obstacle {
      const model *md;
      const ga_workspace *parent_workspace;
      std::string expr;

      mutable base_vector X;
      mutable ga_function f, der_f;
      mutable bool compiled;

      void compile() const {
        if (md)
          f = ga_function(*md, expr);
        else if (parent_workspace)
          f = ga_function(*parent_workspace, expr);
        else
          f = ga_function(expr);
        size_type N = gmm::vect_size(X);
        f.workspace().add_fixed_size_variable("X", gmm::sub_interval(0, N), X);
        if (N >= 1) f.workspace().add_macro("x", "X(1)");
        if (N >= 2) f.workspace().add_macro("y", "X(2)");
        if (N >= 3) f.workspace().add_macro("z", "X(3)");
        if (N >= 4) f.workspace().add_macro("w", "X(4)");
        f.compile();
        der_f = f;
        der_f.derivative("X");
        compiled = true;
      }

    public:

      base_vector &point() const { return X; }

      const base_tensor &eval() const {
        if (!compiled) compile();
        return f.eval();
      }
      const base_tensor &eval_derivative() const {
        if (!compiled) compile();
        return der_f.eval();
      }

      obstacle()
        : md(0), parent_workspace(0), expr(""), X(0), f(), der_f() {}
      obstacle(const model &md_, const std::string &expr_, size_type N)
        : md(&md_), parent_workspace(0), expr(expr_), X(N),
          f(), der_f(), compiled(false) {}
      obstacle(const ga_workspace &parent_workspace_,
               const std::string &expr_, size_type N)
        : md(0), parent_workspace(&parent_workspace_), expr(expr_), X(N),
          f(), der_f(), compiled(false) {}
      obstacle(const obstacle &obs)
        : md(obs.md), parent_workspace(obs.parent_workspace), expr(obs.expr),
          X(obs.X), f(), der_f(), compiled(false) {}
      obstacle &operator =(const obstacle& obs) {
        md = obs.md;
        parent_workspace = obs.parent_workspace;
        expr = obs.expr;
        X = obs.X;
        f = ga_function();
        der_f = ga_function();
        compiled = false;
        return *this;
      }
      ~obstacle() {}
    };

    std::vector<obstacle> obstacles;

    mutable bgeot::rtree face_boxes;
    mutable std::vector<face_box_info> face_boxes_info;
    // what the face boxes are computed from: the faces of the master
    // boundaries, their nodes and the displacement on them (the boxes
    // are kept from one assembly to the next while it does not change)
    mutable std::vector<scalar_type> face_boxes_key;

    void face_boxes_data(std::vector<scalar_type> &key) const {
      base_matrix G;
      model_real_plain_vector coeff;
      key.resize(0);
      for (size_type i = 0; i < contact_boundaries.size(); ++i) {
        const contact_boundary &cb = contact_boundaries[i];
        if (cb.slave) continue;
        const mesh &m = cb.mfu->linked_mesh();
        for (getfem::mr_visitor v(m.region(cb.region), m); !v.finished();
             ++v) {
          key.push_back(scalar_type(i));
          key.push_back(scalar_type(v.cv())); key.push_back(v.f());
          m.points_of_convex(v.cv(), G);
          key.insert(key.end(), G.begin(), G.end());
          slice_vector_on_basic_dof_of_element(*(cb.mfu), *(cb.U), v.cv(),
                                               coeff);
          key.insert(key.end(), coeff.begin(), coeff.end());
        }
      }
    }

    void compute_face_boxes() const { // called by init
      std::vector<scalar_type> key;
      face_boxes_data(key);
      if (!face_boxes_info.empty() && key == face_boxes_key) return;
      face_boxes_key.swap(key);

      fem_precomp_pool fppool;
      base_matrix G;
      model_real_plain_vector coeff;
      face_boxes.clear();
      face_boxes_info.resize(0);

      for (size_type i = 0; i < contact_boundaries.size(); ++i) {
        const contact_boundary &cb = contact_boundaries[i];
        if (! cb.slave) {
          size_type bnum = cb.region;
          const mesh_fem &mfu = *(cb.mfu);
          const model_real_plain_vector &U = *(cb.U);
          const mesh &m = mfu.linked_mesh();
          size_type N = m.dim();

          base_node val(N), bmin(N), bmax(N);
          base_small_vector n0_x(N), n_x(N), n0_y(N), n_y(N), n_mean(N);
          base_matrix grad(N,N);
          mesh_region region = m.region(bnum);
          GMM_ASSERT1(mfu.get_qdim() == N, "Wrong mesh_fem qdim");

          dal::bit_vector points_already_interpolated;
          std::vector<base_node> transformed_points(m.nb_max_points());
          for (getfem::mr_visitor v(region,m); !v.finished(); ++v) {
            size_type cv = v.cv();
            bgeot::pgeometric_trans pgt = m.trans_of_convex(cv);
            pfem pf_s = mfu.fem_of_element(cv);
            pfem_precomp pfp = fppool(pf_s, pgt->pgeometric_nodes());
            slice_vector_on_basic_dof_of_element(mfu, U, cv, coeff);
            mfu.linked_mesh().points_of_convex(cv, G);
            fem_interpolation_context ctx(pgt, pfp, size_type(-1), G, cv);

            bgeot::pconvex_structure cvs = pgt->structure();
            // v.f() == -1: an element of a curve in 2D or a surface in 3D
            // (a shell, two-sided)
            bool elt = (v.f() == short_type(-1));
            GMM_ASSERT1(!elt || (size_type(pgt->dim()+1) == N &&
                                 (N == 2 || N == 3)),
                        "Contact boundaries are faces of elements, or "
                        "elements of curves in 2D and surfaces in 3D");
            size_type nb_pt_on_face = elt ? cvs->nb_points()
                                          : cvs->nb_points_of_face(v.f());
            GMM_ASSERT1(nb_pt_on_face >= 2, "This element has less than two "
                        "vertices on considered face !");
            gmm::clear(n_mean);

            for (size_type k = 0; k < nb_pt_on_face; ++k) {
              size_type ip = elt ? k : cvs->ind_points_of_face(v.f())[k];
              size_type ind = m.ind_points_of_convex(cv)[ip];

              // computation of transformed vertex
              ctx.set_ii(ip);
              if (!(points_already_interpolated.is_in(ind))) {
                pf_s->interpolation(ctx, coeff, val, dim_type(N));
                val += ctx.xreal();
                transformed_points[ind] = val;
                points_already_interpolated.add(ind);
              } else {
                val = transformed_points[ind];
              }
              // computation of unit normal vector if the vertex is on the face
              compute_normal(ctx, v.f(), false, coeff, n0_x, n_x, grad);
              n_x /= gmm::vect_norm2(n_x);
              n_mean += n_x;

              if (k == 0) // computation of bounding box
                bmin = bmax = val;
              else {
                for (size_type l = 0; l < N; ++l) {
                  bmin[l] = std::min(bmin[l], val[l]);
                  bmax[l] = std::max(bmax[l], val[l]);
                }
              }
            }

            // Security coefficient of 1.3 (for nonlinear transformations)
            scalar_type h = bmax[0] - bmin[0];
            for (size_type k = 1; k < N; ++k) h = std::max(h, bmax[k]-bmin[k]);
            for (size_type k = 0; k < N; ++k)
              { bmin[k] -= h * 0.15; bmax[k] += h * 0.15; }

            // Store the bounding box and additional information.
            face_boxes.add_box(bmin, bmax, face_boxes_info.size());
            n_mean /= gmm::vect_norm2(n_mean);
            face_boxes_info.push_back(face_box_info(i, cv, v.f(), n_mean));
          }
        }
      }
      face_boxes.build_tree();
    }

  public:

    void add_rigid_obstacle(const model &md, const std::string &expr,
                            size_type N) {
      obstacles.push_back(obstacle(md, expr, N));
    }

    void add_rigid_obstacle(const ga_workspace &parent_workspace,
                            const std::string &expr, size_type N) {
     obstacles.push_back(obstacle(parent_workspace, expr, N));
    }

    void add_contact_boundary(const model &md, const mesh &m,
                              const std::string dispname,
                              size_type region, bool slave) {
      const mesh_fem *mf = 0;
      if (md.variable_group_exists(dispname)) {
        for (const std::string &t : md.variable_group(dispname)) {
          const mesh_fem *mf2 = md.pmesh_fem_of_variable(t);
          if (mf2 && &(mf2->linked_mesh()) == &m)
            { mf = mf2; break; }
        }
      } else
        mf = md.pmesh_fem_of_variable(dispname);

      GMM_ASSERT1(mf, "Displacement should be a fem variable");
      contact_boundary cb(region, mf, dispname, slave);
      boundary_for_mesh[&(mf->linked_mesh())]
        .push_back(contact_boundaries.size());
      contact_boundaries.push_back(cb);
    }

    void add_contact_boundary(const ga_workspace &workspace, const mesh &m,
                              const std::string dispname,
                              size_type region, bool slave) {
      const mesh_fem *mf = 0;
      if (workspace.variable_group_exists(dispname)) {
        for (const std::string &t : workspace.variable_group(dispname)) {
          const mesh_fem *mf2 = workspace.associated_mf(t);
          if (mf2 && &(mf2->linked_mesh()) == &m)
            { mf = mf2; break; }
        }
      } else
        mf = workspace.associated_mf(dispname);

      GMM_ASSERT1(mf, "Displacement should be a fem variable");
      contact_boundary cb(region, mf, dispname, slave);
      boundary_for_mesh[&(mf->linked_mesh())]
        .push_back(contact_boundaries.size());
      contact_boundaries.push_back(cb);
    }

    void extract_variables(const ga_workspace &workspace,
                           std::set<var_trans_pair> &vars,
                           bool ignore_data, const mesh &m_x,
                           const std::string &interpolate_name) const {

      bool expand_groups = !ignore_data;
      // const mesh_fem *mf = workspace.associated_mf(name);
      // GMM_ASSERT1(mf, "Internal error");
      // const mesh &m_x = mf->linked_mesh();

      mesh_boundary_cor::const_iterator it = boundary_for_mesh.find(&m_x);
      GMM_ASSERT1(it != boundary_for_mesh.end(), "Raytracing interpolate "
                  "transformation: Mesh with no declared contact boundary");
      for (const size_type &boundary_ind : it->second) {
        const contact_boundary &cb = contact_boundaries[boundary_ind];
        const std::string &dispname_x
          = workspace.variable_in_group(cb.dispname, m_x);
        if (!ignore_data || !(workspace.is_constant(dispname_x)))
          vars.insert(var_trans_pair(dispname_x, ""));
      }

      for (const contact_boundary &cb : contact_boundaries) {
        if (!(cb.slave)) {
          if (expand_groups && workspace.variable_group_exists(cb.dispname)
              && (!ignore_data || !(workspace.is_constant(cb.dispname)))) {
            for (const std::string &t : workspace.variable_group(cb.dispname))
              vars.insert(var_trans_pair(t, interpolate_name));
          } else {
            if (!ignore_data || !(workspace.is_constant(cb.dispname)))
              vars.insert(var_trans_pair(cb.dispname, interpolate_name));
          }
        }
      }
    }

    void init(const ga_workspace &workspace) const {
      for (const contact_boundary &cb : contact_boundaries) {
        const mesh_fem &mfu = *(cb.mfu);
        const std::string dispname_x
          =  workspace.variable_in_group(cb.dispname, mfu.linked_mesh());

        if (mfu.is_reduced()) {
          gmm::resize(cb.U_unred, mfu.nb_basic_dof());
          mfu.extend_vector(workspace.value(dispname_x), cb.U_unred);
          cb.U = &(cb.U_unred);
        } else {
          cb.U = &(workspace.value(dispname_x));
        }
      }
      compute_face_boxes();
    };

    void finalize() const { // the face boxes are kept (face_boxes_key)
      for (const contact_boundary &cb : contact_boundaries)
        cb.U_unred = model_real_plain_vector();
    }

    int transform(const ga_workspace &workspace, const mesh &m_x,
                  fem_interpolation_context &ctx_x,
                  const base_small_vector &/*Normal*/,
                  const mesh **m_t,
                  size_type &cv, short_type &face_num, base_node &P_ref,
                  base_small_vector &N_y,
                  std::map<var_trans_pair, base_tensor> &derivatives,
                  bool compute_derivatives) const {
      size_type cv_x = ctx_x.convex_num();
      short_type face_x = ctx_x.face_num();
      // face_x == -1: inside an element of a curve in 2D or a surface in 3D
      // (a shell), the ray along its deformed normal (oriented as Normal)

      //
      // Find the right (slave) contact boundary
      //
      mesh_boundary_cor::const_iterator it =  boundary_for_mesh.find(&m_x);
      GMM_ASSERT1(it != boundary_for_mesh.end(),
                  "Mesh with no declared contact boundary");
      size_type ib_x = size_type(-1);
      for (const size_type &boundary_ind : it->second) {
        const contact_boundary &cb = contact_boundaries[boundary_ind];
        if (m_x.region(cb.region).is_in(cv_x, face_x))
          { ib_x = boundary_ind; break; }
      }
      GMM_ASSERT1(ib_x != size_type(-1),
                  "No contact region found for this point");
      const contact_boundary &cb_x = contact_boundaries[ib_x];
      const mesh_fem &mfu_x = *(cb_x.mfu);
      pfem pfu_x = mfu_x.fem_of_element(cv_x);
      size_type N = mfu_x.linked_mesh().dim();
      GMM_ASSERT1(mfu_x.get_qdim() == N,
                  "Displacment field with wrong dimension");

      model_real_plain_vector coeff_x, coeff_y, stored_coeff_y;
      base_small_vector a(N-1), b(N-1), pt_x(N), pt_y(N), n_x(N);
      base_small_vector stored_pt_y(N), stored_n_y(N), stored_pt_y_ref(N);
      base_small_vector n0_x, n_y(N), n0_y, res(N-1), res2(N-1), dir(N-1);
      base_matrix G_x, G_y, grad(N,N), hessa(N-1, N-1);
      // (I + Grad_u)^{-1} at x and at the stored y, from compute_normal
      base_matrix F_x_inv, stored_F_y_inv;
      std::vector<base_small_vector> ti(N-1), Ti(N-1);
      scalar_type stored_signed_distance(0);
      std::string stored_dispname;
      scalar_type d0 = 1E300, d1, d2;
      const mesh *stored_m_y(0);
      size_type stored_cv_y(-1);
      short_type stored_face_y(-1);
      fem_interpolation_context stored_ctx_y;

      //
      // Computation of the deformed point and unit normal vectors
      //
      slice_vector_on_basic_dof_of_element(mfu_x, *(cb_x.U), cv_x, coeff_x);
      m_x.points_of_convex(cv_x, G_x);
      ctx_x.set_pf(pfu_x);
      pfu_x->interpolation(ctx_x, coeff_x, pt_x, dim_type(N));
      pt_x += ctx_x.xreal();
      compute_normal(ctx_x, face_x, false, coeff_x, n0_x, n_x, grad);
      F_x_inv = grad;
      n_x /= gmm::vect_norm2(n_x);

      //
      //  Determine the nearest rigid obstacle, taking into account
      //  the release distance.
      //

      bool first_pair_found = false;
      size_type irigid_obstacle(-1);
      for (size_type i = 0; i < obstacles.size(); ++i) {
        const obstacle &obs = obstacles[i];
        gmm::copy(pt_x, obs.point());
        const base_tensor &t = obs.eval();

        GMM_ASSERT1(t.size() == 1, "Obstacle level set function as to be "
                    "a scalar valued one");
        d1 = t[0];
        // cout << "d1 = " << d1 << endl;
        if (gmm::abs(d1) < release_distance && d1 < d0) {
          const base_tensor &t_der = obs.eval_derivative();
          GMM_ASSERT1(t_der.size() == n_x.size(), "Bad derivative size");
          if (gmm::vect_sp(t_der.as_vector(), n_x) < scalar_type(0)) {
            d0 = d1;
            irigid_obstacle = i;
            gmm::copy(t_der.as_vector(), n_y);
          }
        }
      }

      if (irigid_obstacle != size_type(-1)) {
        // cout << "Testing obstacle " << irigid_obstacle << endl;
        const obstacle &obs = obstacles[irigid_obstacle];
        gmm::copy(pt_x, obs.point());
        gmm::copy(pt_x, pt_y);
        size_type nit = 0, nb_fail = 0;
        scalar_type alpha(0), beta(0);
        d1 = d0;

        while (gmm::abs(d1) > 1E-13 && ++nit < 50 && nb_fail < 3) {
          if (nit != 1) gmm::copy(obs.eval_derivative().as_vector(), n_y);

          for (scalar_type lambda(1); lambda >= 1E-3; lambda/=scalar_type(2)) {
            alpha = beta - lambda * d1 / gmm::vect_sp(n_y, n_x);
            gmm::add(pt_x, gmm::scaled(n_x, alpha), obs.point());
            d2 = obs.eval()[0];
            if (gmm::abs(d2) < gmm::abs(d1)) break;
          }
          if (gmm::abs(beta - d1 / gmm::vect_sp(n_y, n_x)) > scalar_type(500))
            nb_fail++;
          beta = alpha; d1 = d2;
        }
        gmm::copy(obs.point(), pt_y);

        if (gmm::abs(d1) > 1E-8) {
           GMM_WARNING1("Raytrace on rigid obstacle failed");
        } // CRITERION 4 for rigid bodies : Apply the release distance
        else if (gmm::vect_dist2(pt_y, pt_x) <= release_distance) {
          n_y /= gmm::vect_norm2(n_y);
          d0 = gmm::vect_dist2(pt_y, pt_x) * gmm::sgn(d0);
          stored_pt_y = stored_pt_y_ref = pt_y;
          stored_n_y = n_y;
          stored_signed_distance = d0;
          first_pair_found = true;
        } else
          irigid_obstacle = size_type(-1);
      }

      //
      // Determine the potential contact pairs with deformable bodies
      //
      bgeot::rtree::pbox_set bset;
      base_node bmin(pt_x), bmax(pt_x);
      for (size_type i = 0; i < N; ++i)
        { bmin[i] -= release_distance; bmax[i] += release_distance; }

      face_boxes.find_line_intersecting_boxes(pt_x, n_x, bmin, bmax, bset);
      if (!bset.empty()) tangent_basis(n_x, Ti); // the ray's normal plane

      //
      // Iteration on potential contact pairs and application
      // of selection criteria
      //
      for (const auto &pbox : bset) {
        face_box_info &fbox_y = face_boxes_info[pbox->id];
        size_type ib_y = fbox_y.ind_boundary;
        const contact_boundary &cb_y = contact_boundaries[ib_y];
        const mesh_fem &mfu_y = *(cb_y.mfu);
        const mesh &m_y = mfu_y.linked_mesh();
        size_type cv_y = fbox_y.ind_element;
        pfem pfu_y = mfu_y.fem_of_element(cv_y);
        short_type face_y = fbox_y.ind_face;
        bgeot::pgeometric_trans pgt_y= m_y.trans_of_convex(cv_y);
        // An element of a curve in 2D or a surface in 3D: a two-sided shell
        bool two_sided = (face_y == short_type(-1));

        // CRITERION 1 : The unit normal vector are compatible (not for
        //               two-sided shells) and the two points are not in
        //               the same element.
        if ((!two_sided &&
             gmm::vect_sp(fbox_y.mean_normal, n_x) >= scalar_type(0)) ||
            (cv_x == cv_y && &m_x == &m_y))
          continue;

        //
        // Raytrace search for y by Newton's algorithm
        //

        m_y.points_of_convex(cv_y, G_y);
        bgeot::pconvex_ref cvr_y = pfu_y->ref_convex(cv_y);
        // Newton start: the face centre, nearest to any hit inside the face
        // (the element centre for a shell)
        const base_node Y0 = two_sided
          ? gmm::mean_value(cvr_y->points())
          : gmm::mean_value(cvr_y->points_of_face(face_y));
        fem_interpolation_context ctx_y(pgt_y, pfu_y, Y0, G_y, cv_y, face_y);

        if (two_sided) { // the N-1 reference axes of the element
          for (size_type k = 0; k < N-1; ++k) {
            gmm::resize(ti[k], N-1); gmm::clear(ti[k]);
            ti[k][k] = scalar_type(1);
          }
        } else {
          tangent_basis(cvr_y->normals()[face_y], ti); // A basis for the face
        }

        scalar_type h(0); // estimate of element face size
        for (size_type k = 0; k < N-1; ++k) {
          base_small_vector Kti(N);
          gmm::mult(ctx_y.K(), ti[k], Kti);
          h += gmm::vect_norm2_sqr(Kti);
        }
        h = gmm::sqrt(h / scalar_type(N-1));

        gmm::clear(a);

        slice_vector_on_basic_dof_of_element(mfu_y, *(cb_y.U), cv_y, coeff_y);

        raytrace_pt_surf_cost_function_object pps(Y0, pt_x, ctx_y, coeff_y,
                                                  ti, Ti, false);
        pps(a, res);
        scalar_type residual = gmm::vect_norm2(res);
        scalar_type residual2(0), det(0);
        bool exited = false;
        size_type nbfail = 0, niter = 0;
        scalar_type eps_res = 2E-12*h,
                    eps_det = 1E-15*pow(h, scalar_type(N-1));
        for (;residual > eps_res && niter <= 30; ++niter) {

          for (size_type subiter(0); subiter <= 4; ++subiter) {
            pps(a, hessa);
            det = gmm::abs(bgeot::lu_inverse(&(*(hessa.begin())), N-1, false));
            if (det > eps_det) break;
            for (size_type i = 0; i < N-1; ++i)
              a[i] += gmm::random() * 1E-7;
          }
          if (det <= eps_det) break;
          // Computation of the descent direction
          gmm::mult(hessa, gmm::scaled(res, scalar_type(-1)), dir);

          if (gmm::vect_norm2(dir) > scalar_type(10)) nbfail++;
          if (nbfail >= 4) break;

          // Line search
          scalar_type lambda(1);
          for (size_type j = 0; j < 5; ++j) {
            gmm::add(a, gmm::scaled(dir, lambda), b);
            pps(b, res2);
            residual2 = gmm::vect_norm2(res2);
            if (residual2 < residual) break;
            lambda /= ((j < 3) ? scalar_type(2) : scalar_type(5));
          }

          residual = residual2;
          gmm::copy(res2, res);
          gmm::copy(b, a);
          scalar_type dist_ref = gmm::vect_norm2(a);

          if (niter > 1 && dist_ref > 15) break;
          if (niter > 5 && dist_ref > 8) break;
          if (/*(niter > 1 && dist_ref > 7) ||*/ nbfail == 3) exited = true;
        }
        bool converged = (gmm::vect_norm2(res) < 2E-6*h); // relaxed tolerance
        bool is_in = (cvr_y->is_in(ctx_y.xref()) < 1E-6);
        // GMM_ASSERT1(!(exited && converged && is_in),
        //             "A non conformal case !! " << gmm::vect_norm2(res)
        //             << " : " << nbfail << " : " << niter);
        if (is_in) {
          ctx_y.pf()->interpolation(ctx_y, coeff_y, pt_y, dim_type(N));
          pt_y += ctx_y.xreal();
        }

        // CRITERION 2 : The contact pair is eliminated when
        //               raytrace do not converge.
        if (!converged) continue;

        // CRITERION 3 : The raytraced point is inside the element
        if (!is_in) continue;

        // CRITERION 4 : Apply the release distance
        scalar_type signed_dist = gmm::vect_dist2(pt_y, pt_x);
        if (signed_dist > release_distance) continue;

        // compute the unit normal vector at y and the signed distance.
        compute_normal(ctx_y, face_y, false, coeff_y, n0_y, n_y, grad);
        n_y /= gmm::vect_norm2(n_y);
        n0_y /= gmm::vect_norm2(n0_y);
        // a two-sided shell faces the ray
        if (two_sided && gmm::vect_sp(n_y, n_x) > scalar_type(0))
          gmm::scale(n_y, scalar_type(-1));
        signed_dist *= gmm::sgn(gmm::vect_sp(pt_x - pt_y, n_y));

        // CRITERION 5 : comparison with rigid obstacles
        // CRITERION 7 : smallest signed distance on contact pairs
        if (first_pair_found && stored_signed_distance < signed_dist)
          continue;

        // CRITERION 1 : again on found unit normal vector
        if (gmm::vect_sp(n_y, n_x) >= scalar_type(0)) continue;

        // CRITERION 6 : for self-contact only : apply a test on
        //               unit normals in reference configuration.
        if (&m_x == &m_y) {
          base_small_vector diff = ctx_x.xreal() - ctx_y.xreal();
          scalar_type ref_dist = gmm::vect_norm2(diff);
          if ( (ref_dist < scalar_type(4) * release_distance)
               && (gmm::vect_sp(diff, n0_y) < - 0.01 * ref_dist) )
            continue;
        }

        stored_pt_y = pt_y; stored_pt_y_ref = ctx_y.xref();
        stored_m_y = &m_y; stored_cv_y = cv_y; stored_face_y = face_y;
        stored_n_y = n_y;
        stored_ctx_y = ctx_y;
        stored_coeff_y = coeff_y;
        stored_F_y_inv = grad;
        stored_signed_distance = signed_dist;
        stored_dispname = cb_y.dispname;
        first_pair_found = true;
        irigid_obstacle = size_type(-1);
      }

      int ret_type = 0;
      *m_t = 0;
      cv = size_type(-1);
      face_num = short_type(-1);
      if (irigid_obstacle != size_type(-1)) {
        P_ref = stored_pt_y; N_y = stored_n_y;
        ret_type = 2;
      } else if (first_pair_found) {
        *m_t = stored_m_y; cv = stored_cv_y; face_num = stored_face_y;
        P_ref = stored_pt_y_ref; N_y = stored_n_y;
        ret_type = 1;
      }

      // Note on derivatives of the transformation : for efficiency and
      // simplicity reasons, the derivative should be computed with
      // the value of corresponding test functions. This means that
      // for a transformation F(u) the conputed derivative is F'(u).Test_u
      // including the Test_u.
      if (compute_derivatives) {
        if (ret_type >= 1) {
          fem_interpolation_context &ctx_y = stored_ctx_y;
          size_type cv_y = 0;
          if (ret_type == 1) cv_y = ctx_y.convex_num();

          base_matrix I_nxny(N,N); // I - nx@ny/nx.ny
          gmm::copy(gmm::identity_matrix(), I_nxny);
          gmm::rank_one_update(I_nxny, n_x,
                               gmm::scaled(stored_n_y,scalar_type(-1)
                                           / gmm::vect_sp(n_x, stored_n_y)));

          // F_y^{-1} and F_x^{-1}: from compute_normal
          base_matrix F_y_inv(N,N), M1(N, N), M2(N, N);
          pfem pfu_y = 0;
          if (ret_type == 1) {
            pfu_y = ctx_y.pf();
            F_y_inv = stored_F_y_inv;
          } else
            gmm::copy(gmm::identity_matrix(), F_y_inv);


          base_tensor base_ux;
          base_matrix vbase_ux;
          ctx_x.base_value(base_ux);
          size_type qdim_ux = pfu_x->target_dim();
          size_type ndof_ux = pfu_x->nb_dof(cv_x) * N / qdim_ux;
          vectorize_base_tensor(base_ux, vbase_ux, ndof_ux, qdim_ux, N);

          base_tensor base_uy;
          base_matrix vbase_uy;
          size_type ndof_uy = 0;
          if (ret_type == 1) {
            ctx_y.base_value(base_uy);
            size_type qdim_uy = pfu_y->target_dim();
            ndof_uy = pfu_y->nb_dof(cv_y) * N / qdim_uy;
            vectorize_base_tensor(base_uy, vbase_uy, ndof_uy, qdim_uy, N);
          }

          base_tensor grad_base_ux, vgrad_base_ux;
          ctx_x.grad_base_value(grad_base_ux);
          vectorize_grad_base_tensor(grad_base_ux, vgrad_base_ux, ndof_ux,
                                     qdim_ux, N);

          // Derivative : F_y^{-1}*I_nxny*(Test_u(X)-Test_u(Y)+gDn_x[Test_u])
          //         with Dn_x[Test_u] =-(I-nx@nx)*F_x^{-T}*Grad_Test_u^{T}*n_x
          //         and I_nxny*(I - nx@nx) = I_nxny

          // F_y^{-1}*I_nxny*Test_u(X)
          gmm::mult(F_y_inv, I_nxny, M1);
          base_matrix der_x(ndof_ux, N);
          gmm::mult(vbase_ux, gmm::transposed(M1), der_x);

          // -F_y^{-1}*I_nxny*Test_u(Y)
          base_matrix der_y(ndof_uy, N);
          if (ret_type == 1) {
            gmm::mult(vbase_uy, gmm::transposed(M1), der_y);
            gmm::scale(der_y, scalar_type(-1));
          }

          // F_y^{-1}*I_nxny*gDn_x[Test_u]
          gmm::mult(M1, gmm::transposed(F_x_inv), M2);
          for (size_type i = 0; i < ndof_ux; ++i)
            for (size_type j = 0; j < N; ++j)
              for (size_type k = 0; k < N; ++k)
                for (size_type l = 0; l < N; ++l)
                  der_x(i, j) -= M2(j, k) * vgrad_base_ux(i, l, k)
                    * n_x[l] * stored_signed_distance;

          const std::string &dispname_x
            = workspace.variable_in_group(cb_x.dispname, m_x);

          for (auto&& d : derivatives) {
            if (dispname_x.compare(d.first.varname) == 0 &&
                d.first.transname.size() == 0) {
              d.second.adjust_sizes(ndof_ux, N);
              gmm::copy(der_x.as_vector(), d.second.as_vector());
            } else if (ret_type == 1 &&
                       stored_dispname.compare(d.first.varname) == 0 &&
                       d.first.transname.size() != 0) {
              d.second.adjust_sizes(ndof_uy, N);
              gmm::copy(der_y.as_vector(), d.second.as_vector());
            } else
              d.second.adjust_sizes(0, 0);
          }
        } else {
          for (auto&& d : derivatives)
            d.second.adjust_sizes(0, 0);
        }
      }
      return ret_type;
    }

    raytracing_interpolate_transformation(scalar_type d)
      : release_distance(d) {}
  };


  //=========================================================================
  //
  //  Projection interpolate transformation for generic assembly
  //
  //=========================================================================

  class  projection_interpolate_transformation
    : public raytracing_interpolate_transformation {

    scalar_type release_distance;  // Limit distance beyond which the contact
                                   // will not be considered.
  public:
    int transform(const ga_workspace &workspace, const mesh &m_x,
                  fem_interpolation_context &ctx_x,
                  const base_small_vector &/*Normal*/,
                  const mesh **m_t,
                  size_type &cv, short_type &face_num, base_node &P_ref,
                  base_small_vector &N_y,
                  std::map<var_trans_pair, base_tensor> &derivatives,
                  bool compute_derivatives) const {
      size_type cv_x = ctx_x.convex_num();
      short_type face_x = ctx_x.face_num();
      // face_x == -1: inside an element of a curve in 2D or a surface in 3D
      // (a shell), n_x its deformed normal (oriented as Normal)

      //
      // Find the right (slave) contact boundary
      //
      mesh_boundary_cor::const_iterator it =  boundary_for_mesh.find(&m_x);
      GMM_ASSERT1(it != boundary_for_mesh.end(),
                  "Mesh with no declared contact boundary");
      size_type ib_x = size_type(-1);
      for (const auto &boundary_ind : it->second) {
        const contact_boundary &cb = contact_boundaries[boundary_ind];
        if (m_x.region(cb.region).is_in(cv_x, face_x))
          { ib_x = boundary_ind; break; }
      }
      GMM_ASSERT1(ib_x != size_type(-1),
                  "No contact region found for this point");
      const contact_boundary &cb_x = contact_boundaries[ib_x];
      const mesh_fem &mfu_x = *(cb_x.mfu);
      pfem pfu_x = mfu_x.fem_of_element(cv_x);
      size_type N = mfu_x.linked_mesh().dim();
      GMM_ASSERT1(mfu_x.get_qdim() == N,
                  "Displacment field with wrong dimension");

      model_real_plain_vector coeff_x, coeff_y, stored_coeff_y;
      base_small_vector a(N-1), b(N-1), pt_x(N), pt_y(N), n_x(N);
      base_small_vector stored_pt_y(N), stored_n_y(N), stored_pt_y_ref(N);
      base_small_vector n0_x, n_y(N), n0_y, res(N-1), res2(N-1), dir(N-1);
      base_matrix G_x, G_y, grad(N,N), hessa(N-1, N-1);
      std::vector<base_small_vector> ti(N-1);
      scalar_type stored_signed_distance(0);
      std::string stored_dispname;
      scalar_type d0 = 1E300, d1, d2(0);
      const mesh *stored_m_y(0);
      size_type stored_cv_y(-1);
      short_type stored_face_y(-1);
      fem_interpolation_context stored_ctx_y;
      size_type nbwarn(0);


      //
      // Computation of the deformed point and unit normal vectors
      //
      slice_vector_on_basic_dof_of_element(mfu_x, *(cb_x.U), cv_x, coeff_x);
      bgeot::vectors_to_base_matrix(G_x, m_x.points_of_convex(cv_x));
      ctx_x.set_pf(pfu_x);
      pfu_x->interpolation(ctx_x, coeff_x, pt_x, dim_type(N));
      pt_x += ctx_x.xreal();
      compute_normal(ctx_x, face_x, false, coeff_x, n0_x, n_x, grad);
      n_x /= gmm::vect_norm2(n_x);

      //
      //  Determine the nearest rigid obstacle, taking into account
      //  the release distance.
      //

      bool first_pair_found = false;
      size_type irigid_obstacle(-1);
      for (size_type i = 0; i < obstacles.size(); ++i) {
        const obstacle &obs = obstacles[i];
        gmm::copy(pt_x, obs.point());
        const base_tensor &t = obs.eval();

        GMM_ASSERT1(t.size() == 1, "Obstacle level set function as to be "
                    "a scalar valued one");
        d1 = t[0];
        // cout << "d1 = " << d1 << endl;
        if (gmm::abs(d1) < release_distance && d1 < d0) {
          const base_tensor &t_der = obs.eval_derivative();
          GMM_ASSERT1(t_der.size() == n_x.size(), "Bad derivative size");
          if (gmm::vect_sp(t_der.as_vector(), n_x) < scalar_type(0))
            { d0 = d1; irigid_obstacle = i; gmm::copy(t_der.as_vector(),n_y); }
        }
      }

      if (irigid_obstacle != size_type(-1)) {
        // cout << "Testing obstacle " << irigid_obstacle << endl;
        const obstacle &obs = obstacles[irigid_obstacle];
        gmm::copy(pt_x, obs.point());
        gmm::copy(pt_x, pt_y);
        size_type nit = 0;
        d1 = d0;

        while (gmm::abs(d1) > 1E-13 && ++nit < 50) {
          if (nit != 1) gmm::copy(obs.eval_derivative().as_vector(), n_y);

          for (scalar_type lambda(1); lambda >= 1E-3; lambda/=scalar_type(2)) {
            gmm::add(pt_y, gmm::scaled(n_y, -lambda*d1/gmm::vect_norm2_sqr(n_y)),
                     obs.point());
            d2 = obs.eval()[0];
            if (gmm::abs(d2) < gmm::abs(d1)) break;
          }
          gmm::copy(obs.point(), pt_y);
          d1 = d2;
        }

        if (gmm::abs(d1) > 1E-8) {
           GMM_WARNING1("Raytrace on rigid obstacle failed");
        } // CRITERION 4 for rigid bodies : Apply the release distance
        else if (gmm::vect_dist2(pt_y, pt_x) <= release_distance) {
          n_y /= gmm::vect_norm2(n_y);
          d0 = gmm::vect_dist2(pt_y, pt_x) * gmm::sgn(d0);
          stored_pt_y = stored_pt_y_ref = pt_y; stored_n_y = n_y,
          stored_signed_distance = d0;
          first_pair_found = true;
        } else
          irigid_obstacle = size_type(-1);
      }

      //
      // Determine the potential contact pairs with deformable bodies
      //
      bgeot::rtree::pbox_set bset;
      base_node bmin(pt_x), bmax(pt_x);
      for (size_type i = 0; i < N; ++i)
        { bmin[i] -= release_distance; bmax[i] += release_distance; }

      face_boxes.find_line_intersecting_boxes(pt_x, n_x, bmin, bmax, bset);
            //
      // Iteration on potential contact pairs and application
      // of selection criteria
      //
      for (const auto &pbox : bset) {
        face_box_info &fbox_y = face_boxes_info[pbox->id];
        size_type ib_y = fbox_y.ind_boundary;
        const contact_boundary &cb_y =  contact_boundaries[ib_y];
        const mesh_fem &mfu_y = *(cb_y.mfu);
        const mesh &m_y = mfu_y.linked_mesh();
        bool ref_conf=false;
        size_type cv_y = fbox_y.ind_element;
        pfem pfu_y = mfu_y.fem_of_element(cv_y);
        short_type face_y = fbox_y.ind_face;
        bgeot::pgeometric_trans pgt_y= m_y.trans_of_convex(cv_y);
        // An element of a curve in 2D or a surface in 3D: a two-sided shell
        bool two_sided = (face_y == short_type(-1));

        // CRITERION 1 : The unit normal vectors are compatible (not for
        //               two-sided shells) and the two points are not in
        //               the same element.
        if ((!two_sided &&
             gmm::vect_sp(fbox_y.mean_normal, n_x) >= scalar_type(0)) ||
            (cv_x == cv_y && &m_x == &m_y))
          continue;

        //
        // Classical projection for y by quasi Newton algorithm
        //
        bgeot::vectors_to_base_matrix(G_y, m_y.points_of_convex(cv_y));
        bgeot::pconvex_ref cvr_y = pfu_y->ref_convex(cv_y);
        // Newton start: the face centre, nearest to any hit inside the face
        // (the element centre for a shell)
        const base_node Y0 = two_sided
          ? gmm::mean_value(cvr_y->points())
          : gmm::mean_value(cvr_y->points_of_face(face_y));
        fem_interpolation_context ctx_y(pgt_y, pfu_y, Y0, G_y, cv_y, face_y);

        gmm::clear(a);

        if (two_sided) { // the N-1 reference axes of the element
          for (size_type k = 0; k < N-1; ++k) {
            gmm::resize(ti[k], N-1); gmm::clear(ti[k]);
            ti[k][k] = scalar_type(1);
          }
        } else {
          tangent_basis(cvr_y->normals()[face_y], ti); // A basis for the face
        }

        scalar_type h(0); // estimate of element face size
        for (size_type k = 0; k < N-1; ++k) {
          base_small_vector Kti(N);
          gmm::mult(ctx_y.K(), ti[k], Kti);
          h += gmm::vect_norm2_sqr(Kti);
        }
        h = gmm::sqrt(h / scalar_type(N-1));

        slice_vector_on_basic_dof_of_element(mfu_y, *(cb_y.U), cv_y, coeff_y);
        proj_pt_surf_cost_function_object pps(Y0, pt_x, ctx_y, coeff_y, ti,
                                              1E-10, ref_conf);
        base_small_vector grada(N-1);
        scalar_type det(0);
        scalar_type residual = gmm::vect_norm2(res);
        scalar_type dist = pps(a, grada);
        pps(a, res);
        scalar_type eps_grad = 1E-7*h*h,
                    eps_det = 1E-15*pow(h, scalar_type(2*N-2));
        for (size_type niter = 0;
             gmm::vect_norm2(grada) > eps_grad && niter <= 50; ++niter) {

          for (size_type subiter(0);;) {
            pps(a, hessa);
            det = gmm::abs(gmm::lu_inverse(hessa, false));
            if (det > eps_det) break;
            for (size_type i = 0; i < N-1; ++i)
              a[i] += gmm::random() * 1E-7;
            if (++subiter > 4) break;
          }
          if (det <= eps_det) break;
          // Computation of the descent direction
          gmm::mult(hessa, gmm::scaled(grada, scalar_type(-1)), dir);

          // Line search
          for (scalar_type lambda(1);
               lambda >= 1E-3; lambda /= scalar_type(2)) {
            gmm::add(a, gmm::scaled(dir, lambda), b);
            if (pps(b) < dist) break;
            gmm::add(a, gmm::scaled(dir, -lambda), b);
            if (pps(b) < dist) break;
          }
           //cout<< "b =" << b <<endl;
          gmm::copy(b, a);
          dist = pps(a, grada);
        }

        bool converged = (gmm::vect_norm2(grada) < 2E-6*h*h); // relaxed tolerance
        if (!converged) { // Try with BFGS
          gmm::iteration iter(1E-10*h*h, 0 /* noisy*/, 100 /*maxiter*/);
          gmm::clear(a);
          gmm::bfgs(pps, pps, a, 10, iter, 0, 0.5);
          residual = gmm::abs(iter.get_res());
          converged = (residual < 2E-5*h*h); // relaxed tolerance
        }

        bool is_in = (cvr_y->is_in(ctx_y.xref()) < 1E-6);

        // cout<< "y_ref =" << ctx_y.xref() <<endl;
        // cout<< "x_ref =" << ctx_x.xref() <<endl;
        // cout<< "y =" << ctx_y.xreal() <<endl;
        // cout<< "x =" << ctx_x.xreal() <<endl;
        // cout<< "is_in =" << is_in <<endl;

        if (is_in || (!converged )) {
          if (!ref_conf) {
            ctx_y.pf()->interpolation(ctx_y, coeff_y, pt_y, dim_type(N));
            pt_y += ctx_y.xreal();
          } else {
            pt_y = ctx_y.xreal();
          }
        }
        // CRITERION 2 : The contact pair is eliminated when
        //               projection/raytrace do not converge.
        if (!converged) {
          if ( nbwarn < 4) {
            GMM_WARNING3("Projection algorithm did not converge "
                         "for point " << pt_x << " residual " << residual
                         << " projection computed " << pt_y);
            ++nbwarn;
          }
          continue;
        }

        // CRITERION 3 : The projected point is inside the element
        //               The test should be completed: If the point is outside
        //               the element, a rapid reprojection on the face
        //               (on the reference element, with a linear algorithm)
        //               can be applied and a test with a neigbhour element
        //               to decide if the point is in fact ok ...
        //               (to be done only if there is no projection on other
        //               element which coincides and with a test on the
        //               distance ... ?) To be specified (in this case,
        //               change xref).
        if (!is_in) continue;

        // CRITERION 4 : Apply the release distance

        scalar_type signed_dist = gmm::vect_dist2(pt_y, pt_x);
        //cout<< "signd_dist="<< signed_dist << "relaese_dist="<< release_distance <<endl;
        if (signed_dist > release_distance) continue;

        // compute the unit normal vector at y and the signed distance.
        base_small_vector ny0(N);
        compute_normal(ctx_y, face_y, ref_conf, coeff_y, ny0, n_y, grad);
        n_y /= gmm::vect_norm2(n_y);
        ny0 /= gmm::vect_norm2(ny0);
        // a two-sided shell faces the slave point
        if (two_sided && gmm::vect_sp(n_y, n_x) > scalar_type(0))
          gmm::scale(n_y, scalar_type(-1));
        signed_dist *= gmm::sgn(gmm::vect_sp(pt_x - pt_y, n_y));

        // CRITERION 5 : comparison with rigid obstacles
        // CRITERION 7 : smallest signed distance on contact pairs
        if (first_pair_found && stored_signed_distance < signed_dist)
            continue;

        // CRITERION 1 : again on found unit normal vector
        if (gmm::vect_sp(n_y, n_x) >= scalar_type(0)) continue;

        // CRITERION 6 : for self-contact only : apply a test on
        //               unit normals in reference configuration.
        if (&m_x == &m_y) {

          base_small_vector diff = ctx_x.xreal() - ctx_y.xreal();
          scalar_type ref_dist = gmm::vect_norm2(diff);

          if ( (ref_dist < scalar_type(4) * release_distance)
               && (gmm::vect_sp(diff, ny0) < - 0.01 * ref_dist) )
            continue;
        }

        stored_pt_y = pt_y; stored_pt_y_ref = ctx_y.xref();
        stored_m_y = &m_y; stored_cv_y = cv_y; stored_face_y = face_y;
        stored_n_y = n_y;
        stored_ctx_y = ctx_y;
        stored_coeff_y = coeff_y;
        stored_signed_distance = signed_dist;
        stored_dispname = cb_y.dispname;
        first_pair_found = true;
        irigid_obstacle = size_type(-1);

          // Projection could be ameliorated by finding a starting point near
          // x (with respect to the integration method, for instance).

          // A specific (Quasi) Newton algorithm for computing the projection
      }

      int ret_type = 0;
      *m_t = 0; cv = size_type(-1); face_num = short_type(-1);
      if (irigid_obstacle != size_type(-1)) {
        P_ref = stored_pt_y; N_y = stored_n_y;
        ret_type = 2;
      } else if (first_pair_found) {
        *m_t = stored_m_y; cv = stored_cv_y; face_num = stored_face_y;
        P_ref = stored_pt_y_ref;
        ret_type = 1;
      }
      // Note on derivatives of the transformation : for efficiency and
      // simplicity reasons, the derivative should be computed with
      // the value of corresponding test functions. This means that
      // for a transformation F(u) the conputed derivative is F'(u).Test_u
      // including the Test_u.

      if (compute_derivatives) {
        if (ret_type >= 1) {
          fem_interpolation_context &ctx_y = stored_ctx_y;
          size_type cv_y = 0;
          if (ret_type == 1) cv_y = ctx_y.convex_num();


          base_matrix I_nyny(N,N); // I - ny@ny
          gmm::copy(gmm::identity_matrix(), I_nyny);
          gmm::rank_one_update(I_nyny, stored_n_y,
                               gmm::scaled(stored_n_y,scalar_type(-1)));

          // Computation of F_y
          base_matrix F_y(N,N), F_y_inv(N,N), M1(N, N), M2(N, N);
          pfem pfu_y = 0;
          if (ret_type == 1) {
            pfu_y = ctx_y.pf();
            pfu_y->interpolation_grad(ctx_y, stored_coeff_y, F_y, dim_type(N));
            gmm::add(gmm::identity_matrix(), F_y);
            gmm::copy(F_y, F_y_inv);
            gmm::lu_inverse(F_y_inv);
          } else {
            gmm::copy(gmm::identity_matrix(), F_y);
            gmm::copy(gmm::identity_matrix(), F_y_inv);
          }


          base_tensor base_ux;
          base_matrix vbase_ux;
          ctx_x.base_value(base_ux);
          size_type qdim_ux = pfu_x->target_dim();
          size_type ndof_ux = pfu_x->nb_dof(cv_x) * N / qdim_ux;
          vectorize_base_tensor(base_ux, vbase_ux, ndof_ux, qdim_ux, N);

          base_tensor base_uy;
          base_matrix vbase_uy;
          size_type ndof_uy = 0;
          if (ret_type == 1) {
            ctx_y.base_value(base_uy);
            size_type qdim_uy = pfu_y->target_dim();
            ndof_uy = pfu_y->nb_dof(cv_y) * N / qdim_uy;
            vectorize_base_tensor(base_uy, vbase_uy, ndof_uy, qdim_uy, N);
          }

          base_tensor grad_base_ux, vgrad_base_ux;
          ctx_x.grad_base_value(grad_base_ux);
          vectorize_grad_base_tensor(grad_base_ux, vgrad_base_ux, ndof_ux,
                                     qdim_ux, N);

          // Derivative : F_y^{-1}*I_nyny*(Test_u(X)-Test_u(Y))
          //         and I_nyny*(I - ny@ny) = I_nyny

          // F_y^{-1}*I_nyny*Test_u(X)
          gmm::mult(F_y_inv, I_nyny, M1);
          base_matrix der_x(ndof_ux, N);
          gmm::mult(vbase_ux, gmm::transposed(M1), der_x);

          // -F_y^{-1}*I_nyny*Test_u(Y)
          base_matrix der_y(ndof_uy, N);
          if (ret_type == 1) {
            gmm::mult(vbase_uy, gmm::transposed(M1), der_y);
            gmm::scale(der_y, scalar_type(-1));
          }

          const std::string &dispname_x
            = workspace.variable_in_group(cb_x.dispname, m_x);

          for (auto&& d : derivatives) {
            if (dispname_x.compare(d.first.varname) == 0 &&
                d.first.transname.size() == 0) {
              d.second.adjust_sizes(ndof_ux, N);
              gmm::copy(der_x.as_vector(), d.second.as_vector());
            } else if (ret_type == 1 &&
                       stored_dispname.compare(d.first.varname) == 0 &&
                       d.first.transname.size() != 0) {
              d.second.adjust_sizes(ndof_uy, N);
              gmm::copy(der_y.as_vector(), d.second.as_vector());
            } else
              d.second.adjust_sizes(0, 0);
          }
        } else {
          for (auto&& d : derivatives)
            d.second.adjust_sizes(0, 0);
        }
      }
      return ret_type;
    }
    projection_interpolate_transformation(const scalar_type &d)
      :raytracing_interpolate_transformation(d), release_distance(d) {}
  };
  void add_raytracing_transformation
  (model &md, const std::string &transname, scalar_type d) {
    pinterpolate_transformation
      p = std::make_shared<raytracing_interpolate_transformation>(d);
    md.add_interpolate_transformation(transname, p);
  }

  void add_raytracing_transformation
  (ga_workspace &workspace, const std::string &transname, scalar_type d) {
    pinterpolate_transformation
      p = std::make_shared<raytracing_interpolate_transformation>(d);
    workspace.add_interpolate_transformation(transname, p);
  }

  void add_master_contact_boundary_to_raytracing_transformation
  (model &md, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    raytracing_interpolate_transformation *p
      = dynamic_cast<raytracing_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(md.interpolate_transformation(transname)))));
    p->add_contact_boundary(md, m, dispname, region, false);
  }

  void add_slave_contact_boundary_to_raytracing_transformation
  (model &md, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    raytracing_interpolate_transformation *p
      = dynamic_cast<raytracing_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(md.interpolate_transformation(transname)))));
    p->add_contact_boundary(md, m, dispname, region, true);
  }

  void add_master_contact_boundary_to_raytracing_transformation
  (ga_workspace &workspace, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    raytracing_interpolate_transformation *p
      = dynamic_cast<raytracing_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(workspace.interpolate_transformation(transname)))));
    p->add_contact_boundary(workspace, m, dispname, region, false);
  }

  void add_slave_contact_boundary_to_raytracing_transformation
  (ga_workspace &workspace, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    raytracing_interpolate_transformation *p
      = dynamic_cast<raytracing_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(workspace.interpolate_transformation(transname)))));
    p->add_contact_boundary(workspace, m, dispname, region, true);
  }

  void add_rigid_obstacle_to_raytracing_transformation
  (model &md, const std::string &transname,
   const std::string &expr, size_type N) {
    raytracing_interpolate_transformation *p
      = dynamic_cast<raytracing_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(md.interpolate_transformation(transname)))));
    p->add_rigid_obstacle(md, expr, N);
  }

  void add_rigid_obstacle_to_raytracing_transformation
  (ga_workspace &workspace, const std::string &transname,
   const std::string &expr, size_type N) {
    raytracing_interpolate_transformation *p
      = dynamic_cast<raytracing_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(workspace.interpolate_transformation(transname)))));
    p->add_rigid_obstacle(workspace, expr, N);
  }

 void add_projection_transformation
  (model &md, const std::string &transname, scalar_type d) {
    pinterpolate_transformation
      p = std::make_shared<projection_interpolate_transformation>(d);
    md.add_interpolate_transformation(transname, p);
  }

  void add_projection_transformation
  (ga_workspace &workspace, const std::string &transname, scalar_type d) {
    pinterpolate_transformation
      p = std::make_shared<projection_interpolate_transformation>(d);
    workspace.add_interpolate_transformation(transname, p);
  }

  void add_master_contact_boundary_to_projection_transformation
  (model &md, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    projection_interpolate_transformation *p
      = dynamic_cast<projection_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(md.interpolate_transformation(transname)))));
    p->add_contact_boundary(md, m, dispname, region, false);
  }

  void add_slave_contact_boundary_to_projection_transformation
  (model &md, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    projection_interpolate_transformation *p
      = dynamic_cast<projection_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(md.interpolate_transformation(transname)))));
    p->add_contact_boundary(md, m, dispname, region, true);
  }

  void add_master_contact_boundary_to_projection_transformation
  (ga_workspace &workspace, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    projection_interpolate_transformation *p
      = dynamic_cast<projection_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(workspace.interpolate_transformation(transname)))));
    p->add_contact_boundary(workspace, m, dispname, region, false);
  }

  void add_slave_contact_boundary_to_projection_transformation
  (ga_workspace &workspace, const std::string &transname, const mesh &m,
   const std::string &dispname, size_type region) {
    projection_interpolate_transformation *p
      = dynamic_cast<projection_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(workspace.interpolate_transformation(transname)))));
    p->add_contact_boundary(workspace, m, dispname, region, true);
  }

  void add_rigid_obstacle_to_projection_transformation
  (model &md, const std::string &transname,
   const std::string &expr, size_type N) {
    projection_interpolate_transformation *p
      = dynamic_cast<projection_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(md.interpolate_transformation(transname)))));
    p->add_rigid_obstacle(md, expr, N);
  }

  void add_rigid_obstacle_to_projection_transformation
  (ga_workspace &workspace, const std::string &transname,
   const std::string &expr, size_type N) {
    projection_interpolate_transformation *p
      = dynamic_cast<projection_interpolate_transformation *>
      (const_cast<virtual_interpolate_transformation *>
       (&(*(workspace.interpolate_transformation(transname)))));
    p->add_rigid_obstacle(workspace, expr, N);
  }



  //=========================================================================
  //
  //  Specific nonlinear operator of the high-level generic assembly language
  //  dedicated to contact/friction
  //
  //=========================================================================

  // static void ga_init_scalar(bgeot::multi_index &mi) { mi.resize(0); }
  static void ga_init_vector(bgeot::multi_index &mi, size_type N)
  { mi.resize(1); mi[0] = N; }
  // static void ga_init_square_matrix(bgeot::multi_index &mi, size_type N)
  // { mi.resize(2); mi[0] = mi[1] = N; }


  // Transformed_unit_vector(Grad_u, n)  = (I+Grad_u)^{-T}n / ||(I+Grad_u)^{-T}n||
  struct Transformed_unit_vector : public ga_nonlinear_operator {
    bool result_size(const arg_list &args, bgeot::multi_index &sizes) const {
      if (args.size() != 2 || args[0]->sizes().size() != 2
          || args[1]->size() != args[0]->sizes()[0]
          || args[0]->sizes()[0] != args[0]->sizes()[1]) return false;
      ga_init_vector(sizes, args[0]->sizes()[0]);
      return true;
    }

    // Value : (I+Grad_u)^{-T}n / ||(I+Grad_u)^{-T}n||
    void value(const arg_list &args, base_tensor &result) const {
      size_type N = args[0]->sizes()[0];
      base_matrix F(N, N);
      gmm::copy(args[0]->as_vector(), F.as_vector());
      gmm::add(gmm::identity_matrix(), F);
      bgeot::lu_inverse(&(*(F.begin())), N);
      gmm::mult(gmm::transposed(F), args[1]->as_vector(), result.as_vector());
      gmm::scale(result.as_vector(),
                 scalar_type(1)/gmm::vect_norm2(result.as_vector()));
    }

    // Derivative / Grad_u: -(I - ndef@ndef)(I+Grad_u)^{-T}Test_Grad_u^T ndef
    // Implementation: A{ijk} = -G{ik}ndef{j}
    //                 with G = (I - ndef@ndef)(I+Grad_u)^{-T}
    //                 and ndef the transformed normal
    // Derivative / n: (I - ndef@ndef)(I+Grad_u)^{-T}Test_n
    //                 / ||(I+Grad_u)^{-T}n||
    // Implementation: A{ij} = G{ij}/norm_ndef
    //                 with norm_ndef = ||(I+Grad_u)^{-T}n||
    void derivative(const arg_list &args, size_type nder,
                    base_tensor &result) const {
      size_type N = args[0]->sizes()[0];
      base_matrix F(N, N), G(N, N);
      base_small_vector ndef(N), aux(N);
      gmm::copy(args[0]->as_vector(), F.as_vector());
      gmm::add(gmm::identity_matrix(), F);
      bgeot::lu_inverse(&(*(F.begin())), N);
      gmm::mult(gmm::transposed(F), args[1]->as_vector(), ndef);
      scalar_type norm_ndef = gmm::vect_norm2(ndef);
      gmm::scale(ndef, scalar_type(1)/norm_ndef);
      gmm::copy(gmm::transposed(F), G);
      gmm::mult(F, ndef, aux);
      gmm::rank_one_update(G, gmm::scaled(ndef, scalar_type(-1)), aux);
      base_tensor::iterator it = result.begin();
      switch (nder) {
      case 1:
        for (size_type k = 0; k < N; ++k)
          for (size_type j = 0; j < N; ++j)
            for (size_type i = 0; i < N; ++i, ++it)
              *it = -G(i, k) * ndef[j];
        break;
      case 2:
        for (size_type j = 0; j < N; ++j)
          for (size_type i = 0; i < N; ++i, ++it)
            *it = G(i, j)/norm_ndef;
        break;
      default: GMM_ASSERT1(false, "Internal error");
      }
      GMM_ASSERT1(it == result.end(), "Internal error");
    }

    // Second derivative : not implemented
    void second_derivative(const arg_list &, size_type, size_type,
                           base_tensor &) const {
      GMM_ASSERT1(false, "Sorry, second derivative not implemented");
    }
  };


  // Coulomb_friction_coupled_projection(lambda, n, Vs, g, f, r)
  struct Coulomb_friction_coupled_projection : public ga_nonlinear_operator {
    bool result_size(const arg_list &args, bgeot::multi_index &sizes) const {
      if (args.size() != 6) return false;
      size_type N =  args[0]->size();
      if (N == 0 || args[1]->size() != N || args[2]->size() != N
          || args[3]->size() != 1 || args[4]->size() > 3
          || args[4]->size() == 0 || args[5]->size() != 1 ) return false;
      ga_init_vector(sizes, N);
      return true;
    }

    // Value : (lambda.n+rg)_- n - P_B(n, f(lambda.n+rg)_-)(lambda-r Vs)
    void value(const arg_list &args, base_tensor &result) const {
      const base_vector &lambda = *(args[0]);
      const base_vector &n = *(args[1]);
      const base_vector &Vs = *(args[2]);
      base_vector &F = result;
      scalar_type g = (*(args[3]))[0];
      const base_vector &f = *(args[4]);
      scalar_type r = (*(args[5]))[0];


      scalar_type nn = gmm::vect_norm2(n);
      scalar_type lambdan = gmm::vect_sp(lambda, n)/nn;
      scalar_type lambdan_aug = gmm::neg(lambdan + r * g);
      size_type s_f = gmm::vect_size(f);
      scalar_type tau = ((s_f >= 3) ? f[2] : scalar_type(0)) + f[0]*lambdan_aug;
      if (s_f >= 2) tau = std::min(tau, f[1]);

      if (tau > scalar_type(0)) {
        gmm::add(lambda, gmm::scaled(Vs, -r), F);
        scalar_type mu = gmm::vect_sp(F, n)/nn;
        gmm::add(gmm::scaled(n, -mu/nn), F);
        scalar_type norm = gmm::vect_norm2(F);
        if (norm > tau) gmm::scale(F, tau / norm);
      } else { gmm::clear(F); }

      gmm::add(gmm::scaled(n, -lambdan_aug/nn), F);
    }

    // Derivative / Grad_u: -(I - n@n)(I+Grad_u)^{-T}Test_Grad_u n
    // Implementation: A{ijk} = -G{kj}ndef{i}
    //                 with G = (I - n@n)(I+Grad_u)^{-T}
    //                 and ndef the transformed normal
    // Derivative / n: ((I+Grad_u)^{-T}Test_n
    //                 - ndef(ndef.Test_n))/||(I+Grad_u)^{-T}n||
    // Implementation: A{ij} = (F{ij} - ndef{i}ndef{j})/norm_ndef
    //                 with F = (I+Grad_u)^{-1}
    void derivative(const arg_list &args, size_type nder,
                    base_tensor &result) const { // Can be optimized ?
      size_type N = args[0]->size();
      const base_vector &lambda = *(args[0]);
      const base_vector &n = *(args[1]);
      const base_vector &Vs = *(args[2]);
      base_vector F(N), dg(N);
      base_matrix dVs(N,N), dn(N,N);
      scalar_type g = (*(args[3]))[0];
      const base_vector &f = *(args[4]);
      scalar_type r = (*(args[5]))[0];

      scalar_type nn = gmm::vect_norm2(n);
      scalar_type lambdan = gmm::vect_sp(lambda, n)/nn;
      scalar_type lambdan_aug = gmm::neg(lambdan + r * g);
      size_type s_f = gmm::vect_size(f);
      scalar_type tau = ((s_f >= 3) ? f[2] : scalar_type(0))+f[0]*lambdan_aug;
      if (s_f >= 2) tau = std::min(tau, f[1]);
      scalar_type norm(0);

      if (tau > scalar_type(0)) {
        gmm::add(lambda, gmm::scaled(Vs, -r), F); // F <-- lambda -r*Vs
        scalar_type mu = gmm::vect_sp(F, n)/nn;   // mu <-- (lambda -r*Vs).n/|n|
        gmm::add(gmm::scaled(n, -mu/nn), F);      // F <-- (lambda -r*Vs)*(I-n x n / |n|²)
        norm = gmm::vect_norm2(F);
        gmm::copy(gmm::identity_matrix(), dn);                          // dn <-- I
        gmm::scale(dn, -mu/nn);                                         // dn <-- -(lambda -r*Vs).n/|n|² I
        gmm::rank_one_update(dn, gmm::scaled(n, mu/(nn*nn*nn)), n);     // dn <-- -(lambda -r*Vs).n/|n|² (I - n x n/|n|²)
        gmm::rank_one_update(dn, gmm::scaled(n, scalar_type(-1)/(nn*nn)), F);  // dn <-- -(lambda -r*Vs).n/|n|² (I - n x n/|n|²) + n x ((lambda -r*Vs)*(I-n x n / |n|²)) /|n|²
        gmm::copy(gmm::identity_matrix(), dVs);                                // dVs <-- I
        gmm::rank_one_update(dVs, n, gmm::scaled(n, scalar_type(-1)/(nn*nn))); // dVs <-- I - n x n/|n|²

        if (norm > tau) { // slip
          gmm::rank_one_update(dVs, F,
                               gmm::scaled(F, scalar_type(-1)/(norm*norm)));
          gmm::scale(dVs, tau / norm);
          gmm::copy(gmm::scaled(F, scalar_type(1)/norm), dg);                  // dg <-- Normalized((lambda -r*Vs)*(I-n x n / |n|²))
          gmm::rank_one_update(dn, gmm::scaled(F, mu/(norm*norm*nn)), F);
          gmm::scale(dn, tau / norm);
          gmm::scale(F, tau / norm);
        } // else gmm::clear(dg);

      } // else { gmm::clear(dg); gmm::clear(dVs); gmm::clear(F); gmm::clear(dn); }
      // At this stage, F = P_{B_T}, dVs = d_q P_{B_T}, dn = d_n P_{B_T}
      // and dg = d_tau P_{B_T}.


      base_tensor::iterator it = result.begin();
      switch (nder) {
      case 1: // Derivative with respect to lambda
        if (norm > tau && ((s_f <= 1) || tau < f[1]) &&
            ((s_f <= 2) || tau > f[2]))
          gmm::rank_one_update(dVs, dg, gmm::scaled(n, -f[0]/nn));
        if (lambdan_aug > scalar_type(0))
          gmm::rank_one_update(dVs, n, gmm::scaled(n, scalar_type(1)/(nn*nn)));
        for (size_type j = 0; j < N; ++j)
          for (size_type i = 0; i < N; ++i, ++it)
            *it = dVs(i, j);
        break;
      case 2: // Derivative with respect to n
        if (norm > tau && ((s_f <= 1) || tau < f[1])
            && ((s_f <= 2) || tau > f[2])) {
          gmm::rank_one_update(dn, dg, gmm::scaled(lambda, -f[0]/nn));
          gmm::rank_one_update(dn, dg, gmm::scaled(n, f[0]*lambdan/(nn*nn)));
        }
        if (lambdan_aug > scalar_type(0)) {
          gmm::rank_one_update(dn, gmm::scaled(n, scalar_type(1)/(nn*nn)),
                               lambda);
          gmm::rank_one_update(dn,
                          gmm::scaled(n,(lambdan_aug-lambdan)/(nn*nn*nn)), n);
          for (size_type j = 0; j < N; ++j) dn(j,j) -= lambdan_aug/nn;
        }
        for (size_type j = 0; j < N; ++j)
          for (size_type i = 0; i < N; ++i, ++it)
            *it = dn(i, j);
        break;
      case 3:
        gmm::scale(dVs, -r);
        for (size_type j = 0; j < N; ++j)
          for (size_type i = 0; i < N; ++i, ++it)
            *it = dVs(i, j);
        break;
      case 4:
         if (norm > tau && ((s_f <= 1) || tau < f[1])
             && ((s_f <= 2) || tau > f[2]))
           gmm::scale(dg, -f[0]*r);
         else
           gmm::clear(dg);
         if (lambdan_aug > scalar_type(0))
           gmm::add(gmm::scaled(n, r/nn), dg);
         for (size_type i = 0; i < N; ++i, ++it)
           *it = dg[i];
        break;
      case 5:
        if (norm > tau && ((s_f <= 1) || tau < f[1])
            && ((s_f <= 2) || tau > f[2]))
          gmm::scale(dg, -f[0]*g);
        else
          gmm::clear(dg);
        gmm::mult_add(dVs, gmm::scaled(Vs, scalar_type(-1)), dg);
        if (lambdan_aug > scalar_type(0))
          gmm::add(gmm::scaled(n, g/nn), dg);
        for (size_type i = 0; i < N; ++i, ++it)
          *it = dg[i];
        it = result.end();
        break;
      case 6:
        base_small_vector dtau_df(s_f);
        if ((s_f <= 1) || tau < f[1]) dtau_df[0] = lambdan_aug;
        if (s_f >= 2 && tau == f[1]) dtau_df[1] = 1;
        if (s_f >= 3 && tau < f[1]) dtau_df[2] = 1;
        for (size_type j = 0; j < s_f; ++j)
          for (size_type i = 0; i < N; ++i, ++it)
            *it = dg[i] * dtau_df[j];
        break;
      }
      GMM_ASSERT1(it == result.end(), "Internal error");
    }

    // Second derivative : not implemented
    void second_derivative(const arg_list &, size_type, size_type,
                           base_tensor &) const {
      GMM_ASSERT1(false, "Sorry, second derivative not implemented");
    }
  };

  static bool init_predef_operators() {

    ga_predef_operator_tab &PREDEF_OPERATORS
      = dal::singleton<ga_predef_operator_tab>::instance();

    PREDEF_OPERATORS.add_method("Transformed_unit_vector",
                                std::make_shared<Transformed_unit_vector>());
    PREDEF_OPERATORS.add_method("Coulomb_friction_coupled_projection",
                    std::make_shared<Coulomb_friction_coupled_projection>());

    return true;
   }

  // declared in getfem_generic_assembly.cc
  bool predef_operators_contact_initialized
    = init_predef_operators();

}  /* end of namespace getfem.                                             */
