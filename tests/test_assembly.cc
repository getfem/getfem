/*===========================================================================

 Copyright (C) 2007-2026 Yves Renard, Julien Pommier.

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
#include "getfem/getfem_assembling.h"
#include "getfem/getfem_generic_assembly.h"
#include "getfem/getfem_export.h"
#include "getfem/getfem_regular_meshes.h"
#include "getfem/getfem_partial_mesh_fem.h"
#include "getfem/getfem_models.h"
#include "gmm/gmm.h"
#include <functional>
#ifdef GETFEM_HAVE_SYS_TIMES
# include <sys/times.h>
#endif
#ifndef _MSC_VER
#include <unistd.h>
#endif
using std::endl; using std::cout; using std::cerr;
using std::ends; using std::cin;
template <typename T> std::ostream &operator <<
  (std::ostream &o, const std::vector<T>& m) { gmm::write(o,m); return o; }

using bgeot::base_vector;
using bgeot::base_matrix;
using bgeot::base_small_vector;
using bgeot::base_node;
using bgeot::scalar_type;
using bgeot::size_type;
using bgeot::short_type;
using bgeot::dim_type;

typedef gmm::wsvector<scalar_type> sparse_vector_type;
typedef gmm::row_matrix<sparse_vector_type> sparse_matrix_type;
typedef std::vector<scalar_type> linalg_vector;


using std::flush;
#define flushy flush

int fail_cnt = 0;

// static void classical_mesh_fem(getfem::mesh_fem& mf, getfem::short_type K) {
//   for (dal::bv_visitor cv(mf.linked_mesh().convex_index()); !cv.finished();
//        ++cv) {
//     bgeot::pgeometric_trans pgt = mf.linked_mesh().trans_of_convex(cv);
//     mf.set_finite_element(cv, getfem::classical_fem(pgt,K));
//   }
//   //mf.set_classical_finite_element(K,2*K);
// }

// Reference results are computed with the assembly functions of
// getfem_assembling.h (the low-level generic assembly which was used
// before as a reference has been removed in GetFEM 6.0).

typedef enum {
  DO_SCAL_VOLUMIC_SOURCE,
  DO_VEC_VOLUMIC_SOURCE,
  DO_SCAL_MASS_MATRIX,
  DO_VEC_MASS_MATRIX,
  DO_LIN_ELAST, 
  NB_TESTS} t_do_what;

#ifdef HAVE_SYS_TIMES
struct chrono {
  struct ::tms t;
  ::clock_t t_elapsed;
  float cpu_, elapsed_, system_;
  float nbclocktk;
public:
  chrono() { nbclocktk = ::sysconf(_SC_CLK_TCK); }
  void init() { elapsed_=0; cpu_=0; system_ =0; }
  void tic() { t_elapsed = ::times(&t); }
  void toc() { 
    struct tms t2; ::clock_t t2_elapsed = ::times(&t2); 
    elapsed_ += (t2_elapsed - t_elapsed) / nbclocktk;
    cpu_     += (t2.tms_utime - t.tms_utime) / nbclocktk;
    system_  += (t2.tms_stime - t.tms_stime) / nbclocktk;
    memcpy(&t, &t2, sizeof(struct tms));
  }
  float cpu() const { return cpu_; }
  float elapsed() const { return elapsed_; }
  float system() const { return system_; }
};
#else
struct chrono {
  float t,cpu_;
public:
  chrono() { }
  void init() { cpu_=0; }
  void tic() { t = float(gmm::uclock_sec()); }
  void toc() {
    float t2 = float(gmm::uclock_sec());
    cpu_ += t2 - t; t = t2;
  }
  float cpu() const { return cpu_; }
  float elapsed() const { return cpu_; }
  float system() const { return 0.; }
};
#endif

std::ostream& operator<<(std::ostream& o, const chrono& c) {
  o << "[elapsed=" << int(c.elapsed()*1000) << "ms, cpu="
    << int(c.cpu()*1000) << "ms, system=" << int(c.system()*1000) << "ms]";
  return o;
}

struct g_params {
  bgeot::md_param PARAM;

  size_type NX,Ndim;
  int mesh_type;
  int K, K2, Kdata;
  bool do_new, do_old;
  int do_what;
  void init(int argc, char *argv[]);
};

g_params param;

void g_params::init(int argc, char *argv[]) {
  PARAM.add_int_param("NX", 25);
  PARAM.add_int_param("NDIM", 2);
  PARAM.add_int_param("MESH_TYPE", 0);
  PARAM.add_int_param("K", 3);
  PARAM.add_int_param("K2", 3);
  PARAM.add_int_param("KDATA", 1);
  PARAM.add_int_param("BENCH_NEW", 1);
  PARAM.add_int_param("BENCH_OLD", 1);
  PARAM.add_int_param("BENCH_WHAT", -1);

  PARAM.read_command_line(argc, argv);
  NX = PARAM.int_value("NX", "Domaine dimension");
  Ndim = PARAM.int_value("NDIM", "Number of dimensions");
  mesh_type = int(PARAM.int_value("MESH_TYPE", "Mesh type "));
  K = int(PARAM.int_value("K", "Finite element degree"));
  K2 = int(PARAM.int_value("K", "Finite element degree"));
  Kdata = int(PARAM.int_value("KDATA",
                              "Finite element degree for data meshfem"));
  do_new = PARAM.int_value("BENCH_NEW", "bench new assembly routines");
  do_old = PARAM.int_value("BENCH_OLD", "bench old assembly routines");
  do_what = int(PARAM.int_value("BENCH_WHAT",
                                "which test do you want to run?"));
}


#define SCAL_TEST_0(title, expr, mim_, val)                             \
  cout << "\n" << title << endl;                                        \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_);                                 \
  ch.init(); ch.tic(); workspace.assembly(0); ch.toc();                 \
  cout << "Elapsed time for new assembly " << ch.elapsed() << endl;     \
  { scalar_type E1 = workspace.assembled_potential();                   \
    cout << "Result=" << E1 << endl;                                    \
    scalar_type error = gmm::abs(E1-val);                               \
    cout << "Error : " << error << endl;                                \
    GMM_ASSERT1(error < 1E-8,						\
                "Error in generic assembly");         \
  }

#define SCAL_TEST_1(title, expr, mim_, ref_asm)                         \
  cout << "\n" << title << endl;                                        \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_);                                 \
  ch.init(); ch.tic(); workspace.assembly(0); ch.toc();                 \
  cout << "Elapsed time for new assembly " << ch.elapsed() << endl;     \
  scalar_type E1 = workspace.assembled_potential();                     \
  ch.init(); ch.tic(); scalar_type E2 = ref_asm; ch.toc();              \
  cout << "Elapsed time for reference assembly " << ch.elapsed() << endl;     \
  scalar_type error = gmm::abs(E1-E2);                                  \
  cout << "Error : " << error << endl;                                  \
  GMM_ASSERT1(error < 1E-7,                                             \
              "Error in generic assembly");

#define SCAL_TEST_2(expr, mim_)                                         \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_);                                 \
  ch.init(); ch.tic(); workspace.assembly(0); ch.toc();                 \
  cout << "Elapsed time for new assembly, alternative expression "      \
       << ch.elapsed() << endl;                                         \
  E1 = workspace.assembled_potential();                                 \
  error = gmm::abs(E1-E2) / (E1+E2);                                    \
  cout << "Error : " << error << endl;                                  \
  GMM_ASSERT1(error < 1E-7,                                             \
              "Error in generic assembly");

#define VEC_TEST_1(title, ndof, expr, mim_, region, I_, ref_asm)        \
  cout << "\n" << title << endl;                                        \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_, region);                         \
  ch.init(); ch.tic(); workspace.assembly(1); ch.toc();                 \
  cout << "Elapsed time for new assembly " << ch.elapsed() << endl;     \
  getfem::base_vector V(ndof), V2(ndof);                                \
  ch.init(); ch.tic(); ref_asm; ch.toc();                               \
  gmm::copy(V, V2);                                                     \
  cout << "Elapsed time for reference assembly " << ch.elapsed() << endl;     \
  gmm::add(gmm::scaled(gmm::sub_vector(workspace.assembled_vector(),    \
                                       I_), scalar_type(-1)), V);       \
  scalar_type norm_error = gmm::vect_norminf(V);                        \
  cout << "Error : " << norm_error << endl;                             \
  GMM_ASSERT1(norm_error < 1E-10,                                       \
              "Error in generic assembly");

#define VEC_TEST_2(ndof, expr, mim_, region, I_)                        \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_, region);                         \
  ch.init(); ch.tic(); workspace.assembly(1); ch.toc();                 \
  cout << "Elapsed time for new assembly, alternative expression "      \
          << ch.elapsed() << endl;                                      \
  gmm::copy(V2, V);                                                     \
  gmm::add(gmm::scaled(gmm::sub_vector(workspace.assembled_vector(),    \
                                       I_), scalar_type(-1)), V);       \
  scalar_type norm_error = gmm::vect_norminf(V);                        \
  cout << "Error : " << norm_error << endl;                             \
  GMM_ASSERT1(norm_error < 1E-10,                                       \
              "Error in generic assembly");


#define MAT_TEST_1(title, ndof1, ndof2, expr, mim_, I1_, I2_, ref_asm)  \
  cout << "\n" << title << endl;                                        \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_);                                 \
  ch.init(); ch.tic(); workspace.assembly(2); ch.toc();                 \
  cout << "Elapsed time for new assembly " << ch.elapsed() << endl;     \
  getfem::model_real_sparse_matrix K(ndof1, ndof2), K2(ndof1, ndof2);   \
  ch.init(); ch.tic(); ref_asm; ch.toc();                               \
  gmm::copy(K, K2);                                                     \
  cout << "Elapsed time for reference assembly " << ch.elapsed() << endl;     \
  gmm::add(gmm::scaled(gmm::sub_matrix(workspace.assembled_matrix(),    \
                                       I1_, I2_), scalar_type(-1)), K); \
  scalar_type norm_error = gmm::mat_norminf(K);                         \
  cout << "Error : " << norm_error << endl;                             \
  GMM_ASSERT1(norm_error < 1E-10,                                       \
              "Error in generic assembly");


#define MAT_TEST_2(nbdof1, nbdof2, expr, mim_, I1_, I2_)                \
  workspace.clear_expressions();                                        \
  workspace.add_expression(expr, mim_);                                 \
  ch.init(); ch.tic(); workspace.assembly(2);   ch.toc();               \
  cout << "Elapsed time for new assembly, alternative expression "      \
          << ch.elapsed() << endl;                                      \
  gmm::copy(K2, K);                                                     \
  gmm::add(gmm::scaled(gmm::sub_matrix(workspace.assembled_matrix(),    \
                                       I1_, I1_), scalar_type(-1)), K); \
  norm_error = gmm::mat_norminf(K);                                     \
  cout << "Error : " << norm_error << endl;                             \
  GMM_ASSERT1(norm_error < 1E-10,                                       \
              "Error in generic assembly");



static void test_new_assembly(int N, int NX, int pK) {

    // std::string expr="([1,2;3,4]@[1,2;1,2])(:,2,1,1)(1)+ [1,2;3,4](1,:)(2)"; // should give 4
    // std::string expr="[1,2;3,4]@[1,2;1,2]*[2,3;2,1]/4 + [1,2;3,1]*[1;1](1)"; // should give [4, 8; 12, 13]
    // std::string expr="[1,2;3,a](2,:) + b(:)"; // should give [6, 9]
    // std::string expr="[1,1;1,2,,1,1;1,2;;1,1;1,2,,1,1;1,3](:,:,:,2)";
    // std::string expr="[sin(pi);-2] + Derivative_Norm(Grad_u) + Derivative_Norm(b) + Derivative_sin(pi)*[0;2]";
    // std::string expr = "([1,2;3,4]@[1,2;1,2]).[1;2]";
    // std::string expr = "[u.u; u(1); (u./u)(1); a*Norm(u); c]";
    // std::string expr = "(3*(1*Grad_u)).Grad_Test_u*2 + 0*[1;2].Grad_Test_u + c*Grad_Test_u(1) + [u;1](1)*Test_u";
    // std::string expr = "-(4+(2*3)+2*(1+2))/-(-3+5)"; // should give 8
    // std::string expr="[1,2;3,4]@[1,2;1,2]*(Grad_u@Grad_u)/4 + [1,2;3,1]*[1;1](1)";
    // std::string expr = "Test_u.Test2_u";

    getfem::ga_workspace workspace;

    base_vector a(1); a[0] = 3.0;
    workspace.add_fixed_size_constant("a", a);
    base_vector b(2); b[0] = 3.0; b[1] = 6.0;
    workspace.add_fixed_size_constant("b", b);
    // base_vector c(1); c[0] = 1.0;
    // workspace.add_fixed_size_variable("c", gmm::sub_interval(0, 1), c);
    
    getfem::mesh m;

    char Ns[5]; snprintf(Ns, 5, "%d", N);
    char Ks[5]; snprintf(Ks, 5, "%d", pK);
    bgeot::pgeometric_trans pgt =
      bgeot::geometric_trans_descriptor
      ((std::string("GT_PK(") + Ns + ",1)").c_str());
    std::vector<size_type> nsubdiv(N, NX);
    getfem::regular_unit_mesh(m, nsubdiv, pgt);
    m.optimize_structure();

    const size_type NEUMANN_BOUNDARY_NUM = 1;
    const size_type DIRICHLET_BOUNDARY_NUM = 2;

    base_small_vector Dir(N); Dir[N-1] = 1.0;
    getfem::mesh_region border_faces = getfem::outer_faces_of_mesh(m);
    getfem::mesh_region Neumann_faces
      = getfem::select_faces_of_normal(m, border_faces, Dir, 0.1);
    m.region(NEUMANN_BOUNDARY_NUM) = Neumann_faces;
    m.region(DIRICHLET_BOUNDARY_NUM)
      = getfem::mesh_region::subtract(border_faces, Neumann_faces);


    getfem::mesh_fem mf_u(m);
    getfem::pfem pf_u = getfem::fem_descriptor
      ((std::string("FEM_PK(") + Ns + "," + Ks + ")").c_str());
    mf_u.set_finite_element(m.convex_index(), pf_u);
    mf_u.set_qdim(dim_type(N));

    getfem::mesh_fem mf_p(m);
    getfem::pfem pf_p = getfem::fem_descriptor
      ((std::string("FEM_PK(") + Ns + "," + Ks + ")").c_str());
    mf_p.set_finite_element(m.convex_index(), pf_p);
    // mf_p.set_qdim(dim_type(N));

    getfem::mesh_im mim(m);
    mim.set_integration_method(m.convex_index(), 4);
    
    getfem::mesh_im mim2(m);
    mim2.set_integration_method(m.convex_index(), 2);

    std::vector<scalar_type> U(mf_u.nb_dof());
    gmm::fill_random(U);
    std::vector<scalar_type> A(mf_u.nb_dof()*N);
    gmm::fill_random(A);
    std::vector<scalar_type> P(mf_p.nb_dof());
    gmm::fill_random(P);
    size_type ndofu = mf_u.nb_dof(), ndofp = mf_p.nb_dof();
    cout << "ndofu = " << ndofu << " ndofp = " << ndofp << endl;
    
    gmm::sub_interval Iu(0, ndofu);
    gmm::sub_interval Ip(ndofu, ndofp);
    
    workspace.add_fem_variable("u", mf_u, Iu, U);
    workspace.add_fem_constant("A", mf_u, A);
    workspace.add_fem_variable("p", mf_p, Ip, P);

    getfem::partial_mesh_fem mf_chi(mf_p);
    dal::bit_vector kept_dof
      = mf_p.basic_dof_on_region(DIRICHLET_BOUNDARY_NUM);
    mf_chi.adapt(kept_dof);

    size_type ndofchi = mf_chi.nb_dof();
    cout << "ndofchi = " << ndofchi << endl;
    std::vector<scalar_type> chi(ndofchi);
    gmm::fill_random(chi);
    gmm::sub_interval Ichi(ndofu+ndofp, ndofchi);
    workspace.add_fem_variable("chi", mf_chi, Ichi, chi);
    

    
    chrono ch;

    cout << "\n\nTests in dimension " << N << endl << endl;

    bool all = true;


    if (all) {
      SCAL_TEST_0("Test on function integration 1",
                  "1", mim, 1);
      SCAL_TEST_0("Test on function integration 1",
                  "cos(pi*X(1))", mim, 0);
      cout << "N = " << N << endl;
      SCAL_TEST_0("Test on function integration 2",
                  "cos(pi*X).exp(X*0)", mim, 0);
      SCAL_TEST_0("Test on function integration 2",
                  "-Derivative_sin(pi*X).exp(X*0)", mim, 0);
      auto value = 2.0*double(N) / M_PI;
      SCAL_TEST_0("Test on function integration 2",
                  "sin(pi*X).exp(X*0)", mim, value);
      auto min_value = -value;
      SCAL_TEST_0("Test on function integration 2",
                  "Derivative_cos(pi*X).exp(X*0)", mim, min_value);
      SCAL_TEST_0("Test on function integration 3",
                  "cos(pi*X).Id(meshdim)(:,1)", mim,0);
      SCAL_TEST_0("Test on function derivative",
                  "Derivative_reg_pos_part(0.2, 0.5)", mim, 0.4);
      SCAL_TEST_0("Test on constant dot product",
                  "([1,2;3,4].[1;0])(2)", mim, 3);
    }

    if (all) {
      if (N == 2) {
        getfem::ga_define_function("dummyfunc", 1,
                                   "sin(pi*t/2)+2*sqr(t)-[t;t].[t;t]");
        SCAL_TEST_0("Test on user defined functions",
                    "dummyfunc(5)", mim, 1);
        getfem::ga_define_function("dummyfunc2", 1, "cos(pi*t)");
        SCAL_TEST_0("Test on user defined functions",
                    "dummyfunc2(X(1))", mim, 0);
      }
    }



    if (all) {
      SCAL_TEST_1("Test on L2 norm", "u.u", mim,
                  gmm::sqr(getfem::asm_L2_norm(mim, mf_u, U)));
      SCAL_TEST_2("Norm_sqr(u)", mim);

      if (N == 2) {
        SCAL_TEST_2("sqr(u(1)) + sqr(u(2))", mim);
        SCAL_TEST_2("u(1)*u(1) + u(2)*u(2)", mim);
        SCAL_TEST_2("[u(2);u(1)].[u(2);u(1)]", mim);
      }
      if (N == 3) {
        SCAL_TEST_2("u(1)*u(1) + u(2)*u(2) + u(3)*u(3)", mim);
        SCAL_TEST_2("[u(2);u(1);u(3)].[u(2);u(1);u(3)]", mim);
      }
    }

    if (all) {
      SCAL_TEST_1("Test on H1 semi-norm", "Grad_u:Grad_u", mim2,
                  gmm::sqr(getfem::asm_H1_semi_norm(mim2, mf_u, U)));

      SCAL_TEST_2("Id(meshdim)*Grad_u:Grad_u", mim2);

      if (N == 2) {
        SCAL_TEST_2("Grad_u(1,:).Grad_u(1,:) + Grad_u(2,:).Grad_u(2,:)", mim2);
        SCAL_TEST_2("Grad_u(:,1).Grad_u(:,1) + Grad_u(:,2).Grad_u(:,2)", mim2);
        SCAL_TEST_2("Grad_u(1,1)*Grad_u(1,1) + Grad_u(1,2)*Grad_u(1,2)"
                    "+ Grad_u(2,1)*Grad_u(2,1) + Grad_u(2,2)*Grad_u(2,2)",
                    mim2);
      }
      
      if (N == 3) {
        SCAL_TEST_2("Grad_u(1,:).Grad_u(1,:) + Grad_u(2,:).Grad_u(2,:) +"
                    "Grad_u(3,:).Grad_u(3,:)", mim2);
        SCAL_TEST_2("Grad_u(:,1).Grad_u(:,1) + Grad_u(:,2).Grad_u(:,2) +"
                    "Grad_u(:,3).Grad_u(:,3)", mim2);
      }
    }


    if (all) {
      getfem::add_interpolate_transformation_from_expression
        (workspace, "identity", m, m, "X");
      SCAL_TEST_0("Test on gradient of divergence",
                  "Norm_sqr(Grad(Div_u)-Grad(Trace(Grad_u)))", mim, 0);
      SCAL_TEST_0("Test on gradient of interpolated divergence",
                  "Norm_sqr(Grad(Interpolate(Div_u,identity))"
                  "-Grad(Trace(Grad_u)))", mim, 0);

      cout << "\nTest on gradient of divergence of test functions" << endl;
      std::string D = (N == 2) ? "[1;2]" : "[1;2;3]";
      getfem::base_vector V(ndofu), V2(ndofu);
      workspace.clear_expressions();
      workspace.add_expression("Grad(Div_Test_u)." + D, mim);
      workspace.assembly(1);
      gmm::copy(gmm::sub_vector(workspace.assembled_vector(), Iu), V);
      workspace.clear_expressions();
      workspace.add_expression("Grad(Trace(Grad_Test_u))." + D, mim);
      workspace.assembly(1);
      gmm::copy(gmm::sub_vector(workspace.assembled_vector(), Iu), V2);
      gmm::add(gmm::scaled(V2, scalar_type(-1)), V);
      scalar_type norm_error = gmm::vect_norminf(V) / gmm::vect_norminf(V2);
      cout << "Error : " << norm_error << endl;
      GMM_ASSERT1(norm_error < 1E-10,
                  "Error in generic assembly");
    }

    if (all) {
      VEC_TEST_1("Test for source term", ndofu, "u.Test_u", mim, size_type(-1),
                 Iu, getfem::asm_source_term(V, mim, mf_u, mf_u, U));

    }

    if (all) {

      {VEC_TEST_1("Test for Neumann term", ndofu, "u.Test_u",
                  mim, NEUMANN_BOUNDARY_NUM,
                  Iu, getfem::asm_source_term(V, mim, mf_u, mf_u,
                                              U, NEUMANN_BOUNDARY_NUM));}

      {VEC_TEST_1("Test for Neumann term", ndofu,
                  "(((Reshape(A,meshdim,meshdim))')*Normal).Test_u",
                  mim, NEUMANN_BOUNDARY_NUM,
                  Iu, gmm::copy(gmm::sub_vector(workspace.assembled_vector(), Iu), V));}
      
      if (N == 2)
      {VEC_TEST_1("Test for Neumann term", ndofu,
                  "(A'*Normal).Test_u", mim,
                  NEUMANN_BOUNDARY_NUM,
                  Iu, gmm::copy(gmm::sub_vector(workspace.assembled_vector(), Iu), V));}
      if (N == 3)
      {VEC_TEST_1("Test for Neumann term", ndofu,
                  "(A'*Normal).Test_u", mim, NEUMANN_BOUNDARY_NUM,
                  Iu, gmm::copy(gmm::sub_vector(workspace.assembled_vector(), Iu), V));}
    }

    if (all) {
      {VEC_TEST_1("Test for Neumann term with reduced fem", ndofchi,
                  "p*Test_chi", mim, DIRICHLET_BOUNDARY_NUM,
                  Ichi, getfem::asm_source_term(V, mim, mf_chi, mf_p,
                                                P, DIRICHLET_BOUNDARY_NUM));}
    }





    if (all) {
      MAT_TEST_1("Test for Mass matrix", ndofu, ndofu, "Test_u.Test2_u", mim,
                 Iu, Iu,  getfem::asm_mass_matrix(K, mim, mf_u));
    }

    if (all) {
      cout << "\nTest for a sum of terms with and without transformation"
           << endl;
      getfem::add_interpolate_transformation_from_expression
        (workspace, "mirror", m, m,
         (N == 2) ? "[1-X(1);X(2)]" : "[1-X(1);X(2);X(3)]");
      getfem::model_real_sparse_matrix K(ndofu, ndofu), K2(ndofu, ndofu);
      workspace.clear_expressions();
      workspace.add_expression("Test_u.Test2_u"
                               "+Test_u.Interpolate(Test2_u,mirror)", mim);
      workspace.assembly(2);
      gmm::copy(gmm::sub_matrix(workspace.assembled_matrix(), Iu, Iu), K);
      workspace.clear_expressions();
      workspace.add_expression("Test_u.Test2_u", mim);
      workspace.add_expression("Test_u.Interpolate(Test2_u,mirror)", mim);
      workspace.assembly(2);
      gmm::copy(gmm::sub_matrix(workspace.assembled_matrix(), Iu, Iu), K2);
      gmm::add(gmm::scaled(K2, scalar_type(-1)), K);
      scalar_type norm_error = gmm::mat_norminf(K) / gmm::mat_norminf(K2);
      cout << "Error : " << norm_error << endl;
      GMM_ASSERT1(norm_error < 1E-10,
                  "Error in generic assembly");
    }

    if (all) {
      MAT_TEST_1("Test for Laplacian stiffness matrix", ndofp, ndofp,
                 "Grad_Test_p:Grad_Test2_p", mim2, Ip, Ip,
                 getfem::asm_stiffness_matrix_for_homogeneous_laplacian
                 (K, mim2, mf_p));
      MAT_TEST_2(ndofp, ndofp, "(Grad_p:Grad_p)/2", mim2, Ip, Ip);
      MAT_TEST_2(ndofp, ndofp, "sqr(Norm(Grad_p))/2", mim2, Ip, Ip);
      MAT_TEST_2(ndofp, ndofp, "Norm_sqr(Grad_p)/2", mim2, Ip, Ip);
      if (N == 2) {
        MAT_TEST_2(ndofp, ndofp,
                   "(sqr(Grad_p(1)) + sqr(Grad_p(2)))/2", mim2, Ip, Ip);
        MAT_TEST_2(ndofp, ndofp,
                   "(Grad_p(1)*Grad_p(1) + Grad_p(2)*Grad_p(2))/2",
                   mim2, Ip, Ip);
        MAT_TEST_2(ndofp, ndofp,
                   "([Grad_p(2); Grad_p(1)].[Grad_p(2); Grad_p(1)])/2",
                   mim2, Ip, Ip);
        MAT_TEST_2(ndofp, ndofp, "sqr(Norm([Grad_p(2); Grad_p(1)]))/2",
                   mim2, Ip, Ip);
      }
      if (N == 3) {
        MAT_TEST_2(ndofp, ndofp,
                   "(sqr(Grad_p(1)) + sqr(Grad_p(2)) + sqr(Grad_p(3)))/2",
                   mim2, Ip, Ip);
        MAT_TEST_2(ndofp, ndofp,
                   "(Grad_p(1)*Grad_p(1) + Grad_p(2)*Grad_p(2)"
                   "+ Grad_p(3)*Grad_p(3))/2", mim2, Ip, Ip);
        MAT_TEST_2(ndofp, ndofp,
                   "([Grad_p(1); Grad_p(3); Grad_p(2)]."
                   "[Grad_p(1); Grad_p(3); Grad_p(2)])/2",
                   mim2, Ip, Ip);
      }
    }

    if (all) {
      base_vector lambda(1); lambda[0] = 3.0;
      workspace.add_fixed_size_constant("lambda", lambda);
      base_vector mu(1); mu[0] = 2.0;
      workspace.add_fixed_size_constant("mu", mu);
      
      MAT_TEST_1("Test for linear homogeneous elasticity stiffness matrix",
                 ndofu, ndofu, "(lambda*Trace(Grad_Test_u)*Id(qdim(u)) "
                 "+ mu*(Grad_Test_u'+Grad_Test_u)):Grad_Test2_u", mim2,
                 Iu, Iu,
                 getfem::asm_stiffness_matrix_for_homogeneous_linear_elasticity
                 (K, mim2, mf_u, lambda, mu));
      MAT_TEST_2(ndofu, ndofu, "lambda*Div_Test_u*Div_Test2_u "
                 "+ mu*(Grad_Test_u'+Grad_Test_u):Grad_Test2_u", mim2, Iu, Iu);
      
      MAT_TEST_2(ndofu, ndofu,
                 "lambda*((Grad_Test2_u@Grad_Test_u):Id(meshdim))"
                 ":Id(meshdim) + mu*(Grad_Test_u'+Grad_Test_u):Grad_Test2_u",
                 mim2, Iu, Iu);
      
      MAT_TEST_2(ndofu, ndofu,
                 "lambda*Id(meshdim)@Id(meshdim)*Grad_Test_u"
                 ":Grad_Test2_u + mu*(Grad_Test_u'+Grad_Test_u):Grad_Test2_u",
                 mim2, Iu, Iu);
      
      MAT_TEST_2(ndofu, ndofu,
                 "lambda*(Id(meshdim)*Id(meshdim))@Id(meshdim)"
                 "*Grad_Test_u:Grad_Test2_u"
                 "+ mu*(Grad_Test_u'+Grad_Test_u):Grad_Test2_u",
                 mim2, Iu, Iu);

      if (N == 2) {
        MAT_TEST_2(ndofu,ndofu,"lambda*Trace(Grad_Test_u)*Trace(Grad_Test2_u) "
                   "+mu*(Grad_Test_u'(:,1)"
                   "+Grad_Test_u(:,1)):Grad_Test2_u(:,1)"
                   "+mu*(Grad_Test_u'(:,2)"
                   "+Grad_Test_u(:,2)):Grad_Test2_u(:,2) ", mim2, Iu, Iu);
        
        MAT_TEST_2(ndofu,ndofu,"lambda*Trace(Grad_Test_u)*Trace(Grad_Test2_u) "
                   "+mu*(Grad_Test_u'(1,:)"
                   "+Grad_Test_u(1,:)):Grad_Test2_u(1,:)"
                   "+mu*(Grad_Test_u'(2,:)"
                   "+Grad_Test_u(2,:)):Grad_Test2_u(2,:) ", mim2, Iu, Iu);
      }
      if (N == 3) {
        MAT_TEST_2(ndofu,ndofu,"lambda*Trace(Grad_Test_u)*Trace(Grad_Test2_u) "
                   "+mu*(Grad_Test_u'(:,1)"
                   "+Grad_Test_u(:,1)):Grad_Test2_u(:,1)"
                   "+mu*(Grad_Test_u'(:,2)"
                   "+Grad_Test_u(:,2)):Grad_Test2_u(:,2)"
                   "+mu*(Grad_Test_u'(:,3)"
                   "+Grad_Test_u(:,3)):Grad_Test2_u(:,3) ", mim2, Iu, Iu);
        
        MAT_TEST_2(ndofu,ndofu,"lambda*Trace(Grad_Test_u)*Trace(Grad_Test2_u) "
                   "+ mu*(Grad_Test_u'(1,:)"
                   "+Grad_Test_u(1,:)):Grad_Test2_u(1,:)"
                   "+ mu*(Grad_Test_u'(2,:)"
                   "+Grad_Test_u(2,:)):Grad_Test2_u(2,:)"
                   "+mu*(Grad_Test_u'(3,:)"
                   "+Grad_Test_u(3,:)):Grad_Test2_u(3,:) ", mim2, Iu, Iu);
      }
      
    }

    if (all) {
      base_vector lambda2(ndofp, 3.0);
      workspace.add_fem_constant("lambda2", mf_p, lambda2);
      base_vector mu2(ndofp, 2.0);
      workspace.add_fem_constant("mu2", mf_p, mu2);

      MAT_TEST_1("Test for linear non homogeneous elasticity stiffness matrix",
                 ndofu, ndofu, "(lambda2*Trace(Grad_Test_u)*Id(meshdim) "
                 "+ mu2*(Grad_Test_u'+Grad_Test_u)):Grad_Test2_u",
                 mim2, Iu, Iu,
                 getfem::asm_stiffness_matrix_for_linear_elasticity
                 (K, mim2, mf_u, mf_p, lambda2, mu2));
    }

}




// Checks the instructions exploiting the structure of the tensors (sparsity
// of the vectorized gradients, masks and symmetry of their combinations).
// Each expression is compared to itself written with the dense tensors
// Grad_Test_u*Id(meshdim), to which no structure is attached. The expressions
// marked as traps look like symmetric ones but are not.
static void test_tensor_structure(size_type N, size_type Q, size_type NX,
                                  size_type pK, int mode) {

  getfem::mesh m;
  std::vector<size_type> nsubdiv(N, NX);
  getfem::regular_unit_mesh(m, nsubdiv, bgeot::simplex_geotrans(N, 1));
  for (dal::bv_visitor ip(m.points_index()); !ip.finished(); ++ip)
    for (size_type d = 0; d < N; ++d)
      m.points()[ip][d] += 0.03/scalar_type(NX) * sin(7.*scalar_type(ip+d));

  auto pk = [N](size_type k) {
    return getfem::fem_descriptor("FEM_PK(" + std::to_string(N) + ","
                                  + std::to_string(k) + ")");
  };
  getfem::mesh_fem mf_u(m, bgeot::dim_type(Q)), mf_s(m);
  mf_u.set_finite_element(m.convex_index(), pk(pK));
  mf_s.set_finite_element(m.convex_index(), pk(1));
  if (mode == 1) { // non uniform mesh_fem
    size_type i = 0;
    for (dal::bv_visitor cv(m.convex_index()); !cv.finished(); ++cv, ++i)
      if (i % 2) mf_u.set_finite_element(cv, pk(pK-1));
  } else if (mode == 2) { // reduced mesh_fem
    dal::bit_vector kept;
    for (size_type i = 0; i < mf_u.nb_basic_dof(); ++i)
      if (i % (5*Q)) kept.add(i);
    mf_u.reduce_to_basic_dof(kept);
  }
  getfem::mesh_im mim(m);
  mim.set_integration_method(m.convex_index(), bgeot::dim_type(2*pK+1));

  size_type nbd = mf_u.nb_dof();
  base_vector U(nbd), F(mf_s.nb_dof());
  for (size_type i = 0; i < F.size(); ++i) F[i] = 1. + 0.5*sin(0.37*double(i));

  auto assemble = [&](const std::string &expr) {
    getfem::model_real_sparse_matrix K(nbd, nbd);
    getfem::ga_workspace workspace;
    workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nbd), U);
    workspace.add_fem_constant("f", mf_s, F);
    workspace.add_expression(expr, mim);
    workspace.set_assembled_matrix(K);
    workspace.assembly(2);
    return K;
  };

  typedef std::string str;
  typedef std::function<str(const str &, const str &)> form;
  std::vector<form> forms = {
    [](const str &a, const str &b) { return a+":"+b; },
    [](const str &a, const str &b) { return "Test_u.Test2_u+"+a+":"+b; },
    [](const str &a, const str &b) { return "f*"+a+":"+b; },
    [](const str &a, const str &b) { return a+":"+b+"+"+a+":"+b+"*f"; }
  };
  if (Q == N) {
    std::vector<form> sq = {
      [](const str &a, const str &b) { return a+"':"+b+"'"; },
      [](const str &a, const str &b) { return a+":"+b+"'"; },
      [](const str &a, const str &b) { return "Sym("+a+"):Sym("+b+")"; },
      [](const str &a, const str &b) { return "Sym("+a+"):"+b; },
      [](const str &a, const str &b) { return "Sym("+a+"):"+b+"'"; },
      [](const str &a, const str &b) { return a+"':Sym("+b+")"; },
      [](const str &a, const str &b) { return a+"':("+b+"+"+b+"')"; },
      [](const str &a, const str &b)
      { return "("+a+"+"+a+"'):("+b+"+"+b+"')"; },
      [](const str &a, const str &b)
      { return "("+a+"'+"+a+"):("+b+"'+"+b+")"; },
      [](const str &a, const str &b)
      { return "("+a+"'+"+a+"):Sym("+b+")"; },
      [](const str &a, const str &b)
      { return "f*("+a+"+"+a+"'):("+b+"+"+b+"')"; },
      [](const str &a, const str &b)
      { return "(Sym("+a+")+("+a+"+"+a+"')):("+b+"+"+b+"')"; },
      [](const str &a, const str &b)
      { return "(("+a+"+"+a+"')-Sym("+a+")):("+b+"+"+b+"')"; },
      [](const str &a, const str &b) { return "2*Sym("+a+"):Sym("+b
          +")+3*Trace("+a+")*Trace("+b+")"; },
      // Traps
      [](const str &a, const str &b)
      { return "("+a+"+2*"+a+"'):("+b+"'+"+b+")"; },
      [](const str &a, const str &b)
      { return "("+a+"+"+a+"'):("+b+"+2*"+b+"')"; },
      [](const str &a, const str &b)
      { return "("+a+"+"+a+"'*2):("+b+"+"+b+"'*3)"; },
      [](const str &a, const str &b)
      { return "("+a+"+"+a+"):("+b+"+"+b+"')"; },
      [](const str &a, const str &b)
      { return "(Sym("+a+")+"+a+"'):("+b+"+"+b+"')"; },
      [](const str &a, const str &b)
      { return "("+a+"-"+a+"'):("+b+"-"+b+"')"; },
      [](const str &a, const str &b)
      { return "("+a+"-"+a+"'):("+b+"-2*"+b+"')"; }
    };
    forms.insert(forms.end(), sq.begin(), sq.end());
  }

  const str a = "Grad_Test_u", b = "Grad_Test2_u";
  const str a_dense = "(Grad_Test_u*Id(meshdim))";
  const str b_dense = "(Grad_Test2_u*Id(meshdim))";
  for (const form &f : forms) {
    const str expr = f(a, b);
    getfem::model_real_sparse_matrix K = assemble(expr);
    getfem::model_real_sparse_matrix K2 = assemble(f(a_dense, b_dense));
    scalar_type norm = gmm::mat_norminf(K2);
    gmm::add(gmm::scaled(K, scalar_type(-1)), K2);
    scalar_type error = gmm::mat_norminf(K2);
    cout << "Structure test (N=" << N << ", Q=" << Q << ", mode=" << mode
         << ") " << expr << ", error : " << error << endl;
    GMM_ASSERT1(norm > 0., "Wrong test for " << expr);
    GMM_ASSERT1(error < 1E-12 * norm, "Error in the assembly of " << expr
                << " : " << error << " for a norm of " << norm);
  }
}



// Checks the matrix assembly fused over the integration points against the
// standard one, obtained with an identity reduction of the mesh_fems (which
// excludes the fusion). The hexahedra with 216 integration points check the
// operands stored for the gemm by chunks of points.
static void test_fused_assembly(size_type N, bool simplex,
                                const std::string &im) {
  getfem::mesh m;
  std::vector<size_type> nsubdiv(N, 2);
  getfem::regular_unit_mesh(m, nsubdiv, simplex
                            ? bgeot::simplex_geotrans(N, 1)
                            : bgeot::parallelepiped_geotrans(N, 1));
  getfem::mesh_fem mf_u(m, bgeot::dim_type(N)), mf_p(m);
  getfem::mesh_fem mf_ur(m, bgeot::dim_type(N)), mf_pr(m);
  mf_u.set_classical_finite_element(2); mf_ur.set_classical_finite_element(2);
  mf_p.set_classical_finite_element(1); mf_pr.set_classical_finite_element(1);
  for (getfem::mesh_fem *mf : {&mf_ur, &mf_pr}) {
    getfem::model_real_sparse_matrix Id(mf->nb_basic_dof(), mf->nb_basic_dof());
    for (size_type i = 0; i < mf->nb_basic_dof(); ++i) Id(i, i) = 1.;
    mf->set_reduction_matrices(Id, Id);
  }
  getfem::mesh_im mim(m);
  mim.set_integration_method(getfem::int_method_descriptor(im));

  size_type nu = mf_u.nb_dof(), np = mf_p.nb_dof(), nd = nu + np;
  base_vector U(nu), P(np), V(N), A(1, 1.7);
  for (size_type i = 0; i < nu; ++i) U[i] = 0.01*sin(1.+double(i));
  for (size_type i = 0; i < np; ++i) P[i] = cos(2.+double(i));
  for (size_type i = 0; i < N; ++i) V[i] = 0.3+double(i);

  auto assemble = [&](const std::string &expr, bool reduced) {
    getfem::model_real_sparse_matrix K(nd, nd);
    getfem::ga_workspace workspace;
    workspace.add_fem_variable("u", reduced ? mf_ur : mf_u,
                               gmm::sub_interval(0, nu), U);
    workspace.add_fem_variable("p", reduced ? mf_pr : mf_p,
                               gmm::sub_interval(nu, np), P);
    workspace.add_fixed_size_constant("V", V);
    workspace.add_fixed_size_constant("a", A);
    workspace.add_expression(expr, mim);
    workspace.set_assembled_matrix(K);
    workspace.assembly(2);
    return K;
  };

  const char *exprs[] = { // the last ones of order 1: their tangent matrices
    "(a*Trace(Grad_Test_u)*Id(meshdim) + (Grad_Test_u'+Grad_Test_u)/a)"
    ":Grad_Test2_u",
    "Grad_Test_p.Grad_Test2_p - a*Test_p*Test2_p",
    "-(Grad_Test_u:Grad_Test2_u) + Grad_Test_u':Grad_Test2_u",
    "Div_Test_u*Test2_p + p*Test_p*Div_Test2_u",
    "Grad_Test2_u:(Grad_u*Grad_Test_u) - (Test_u.V)*(Test2_u.V)",
    "(Grad_u'*Grad_Test_u):(Grad_Test2_u*Grad_u)/(1+p*p)",
    "(Grad_Test_u*V).(Grad_Test2_u*V) + Test_u.Test2_u",
    "Sym(Grad_Test_u):Sym(Grad_Test2_u) + a*Div_Test_u*Div_Test2_u",
    "a*Test_u.Test2_u + Grad_Test_u:Grad_Test2_u/a",
    "-(Grad_Test_u:Grad_Test2_u)*p - Test_u.Test2_u",
    "(Grad_Test_u+Grad_Test_u'):(Grad_Test2_u'*a)",
    "a*(Grad_Test_u:Grad_Test2_u) + p*(Grad_Test_u:Grad_Test2_u)"
    " - (Grad_Test_u:Grad_Test2_u)/a",
    "Grad_Test_u:Grad_Test2_u + a*Div_Test_u*Div_Test2_u + p*Test_u.Test2_u",
    "a*(Grad_Test_p.Grad_Test2_p) + p*(Grad_Test_p.Grad_Test2_p)"
    " + Test_p*Test2_p",
    "Skew(Grad_Test_u):Skew(Grad_Test2_u)*a - Test_u.Test2_u"
    " + Div_Test_u*Div_Test2_u",
    "((Id(meshdim)+Grad_u)*Grad_Test_u):((Id(meshdim)+Grad_u)*Grad_Test2_u)"
    " + Trace(Grad_u*Grad_Test_u)*Trace(Grad_u*Grad_Test2_u)",
    "Grad_Test_u:(Grad_Test2_u*Grad_u')*a + Test_u.Test2_u",
    "(Grad_Test_u*Grad_u):((Grad_u+Id(meshdim))*Grad_Test2_u)",
    "((a*log(Det(Id(meshdim)+Grad_u)))*Inv(Id(meshdim)+Grad_u)'"
    " + (Grad_u+Grad_u')):Grad_Test_u",
    "Norm_sqr(Grad_p)*Grad_p.Grad_Test_p + p*Div_u*Test_p"
  };
  for (const char *expr : exprs) {
    getfem::model_real_sparse_matrix K = assemble(expr, false);
    getfem::model_real_sparse_matrix K2 = assemble(expr, true);
    scalar_type norm = gmm::mat_norminf(K2);
    gmm::add(gmm::scaled(K, scalar_type(-1)), K2);
    scalar_type error = gmm::mat_norminf(K2);
    cout << "Fused assembly test (N=" << N << ", " << im << ") " << expr
         << ", error : " << error << endl;
    GMM_ASSERT1(norm > 0., "Wrong test for " << expr);
    GMM_ASSERT1(error < 1E-12 * norm, "Error in the fused assembly of "
                << expr << " : " << error << " for a norm of " << norm);
  }

  // Vector assembly: against the one of the same expression with test
  // functions which cannot be fused
  auto assemble_vec = [&](const std::string &expr) {
    base_vector R(nd);
    getfem::ga_workspace workspace;
    workspace.add_fem_variable("u", mf_u, gmm::sub_interval(0, nu), U);
    workspace.add_fem_variable("p", mf_p, gmm::sub_interval(nu, np), P);
    workspace.add_fixed_size_constant("V", V);
    workspace.add_fixed_size_constant("a", A);
    workspace.add_expression(expr, mim);
    workspace.set_assembled_vector(R);
    workspace.assembly(1);
    return R;
  };
  const char *vexprs[] = {
    "u.Test_u", "-Test_u.V",
    "a*(V.Test_u) - (Grad_u*V).Test_u/a + p*Div_u*(u.Test_u)",
    "((a*log(Det(Id(meshdim)+Grad_u)))*Inv(Id(meshdim)+Grad_u)'"
    " + (Grad_u+Grad_u')):Grad_Test_u - u.Test_u",
    "Test_p", "p*Test_p + Grad_p.Grad_Test_p*Norm_sqr(Grad_p) - a*Test_p",
    "p*Div_Test_u + Grad_u:Grad_Test_u - a*Div_Test_u"
  };
  auto replace_all = [](std::string &str, const std::string &a,
                        const std::string &b) {
    for (size_type i = str.find(a); i != std::string::npos;
         i = str.find(a, i + b.size()))
      str.replace(i, a.size(), b);
  };
  for (const char *expr : vexprs) {
    std::string unfused(expr);
    replace_all(unfused, "Div_Test_u", "Trace(GTU)");
    replace_all(unfused, "Grad_Test_u", "GTU");
    replace_all(unfused, "Grad_Test_p", "GTP");
    replace_all(unfused, "Test_u", "(Id(meshdim)*TU)");
    replace_all(unfused, "Test_p", "((TP*V).V/(V.V))");
    replace_all(unfused, "GTU", "(Grad_Test_u*Id(meshdim))");
    replace_all(unfused, "GTP", "(Id(meshdim)*Grad_Test_p)");
    replace_all(unfused, "TU", "Test_u");
    replace_all(unfused, "TP", "Test_p");
    base_vector R = assemble_vec(expr), R2 = assemble_vec(unfused);
    scalar_type norm = gmm::vect_norminf(R2);
    gmm::add(gmm::scaled(R, scalar_type(-1)), R2);
    scalar_type error = gmm::vect_norminf(R2);
    cout << "Fused vector assembly test (N=" << N << ", " << im << ") "
         << expr << ", error : " << error << endl;
    GMM_ASSERT1(norm > 0., "Wrong test for " << expr);
    GMM_ASSERT1(error < 1E-12 * norm, "Error in the fused assembly of "
                << expr << " : " << error << " for a norm of " << norm);
  }

  // Slices of tensors (component access with ':') against the full tensors
  std::string sl1, sl2;
  for (size_type i = 1; i <= N; ++i) {
    std::string si = std::to_string(i);
    sl1 += (i > 1 ? "+" : "") + std::string("Grad_u(")+si+",:).Grad_u("+si+",:)";
    sl2 += (i > 1 ? "+" : "") + std::string("Grad_Test_u(")+si+",:).Grad_u("+si+",:)";
  }
  const std::string slices[][2] = {
    {sl2, "Grad_Test_u:Grad_u"}, {"Grad_Test_u(:,:):Grad_u", "Grad_Test_u:Grad_u"},
    {"(" + sl1 + ")*Test_p", "(Grad_u:Grad_u)*Test_p"}
  };
  for (const auto &sl : slices) {
    base_vector R = assemble_vec(sl[0]), R2 = assemble_vec(sl[1]);
    scalar_type norm = gmm::vect_norminf(R2);
    gmm::add(gmm::scaled(R, scalar_type(-1)), R2);
    scalar_type error = gmm::vect_norminf(R2);
    cout << "Tensor slice test (N=" << N << ") " << sl[0] << ", error : "
         << error << endl;
    GMM_ASSERT1(norm > 0. && error < 1E-12 * norm, "Error in the slices "
                << sl[0] << " : " << error << " for a norm of " << norm);
  }
}



// Checks the tangent matrix of a model, whose structure is kept from an
// assembly to the next one (with the positions of the entries cached),
// against the one of a new model: after several assemblies, a change of the
// variables (with a dof constraint) and the disabling of a brick.
static void test_kept_tangent_structure(size_type N) {
  getfem::mesh m;
  std::vector<size_type> nsubdiv(N, 3);
  getfem::regular_unit_mesh(m, nsubdiv, bgeot::simplex_geotrans(N, 1));
  getfem::mesh_region border;
  getfem::outer_faces_of_mesh(m, border);
  m.region(1) = border;
  getfem::mesh_fem mf_u(m, bgeot::dim_type(N)), mf_p(m);
  mf_u.set_classical_finite_element(2);
  mf_p.set_classical_finite_element(1);
  getfem::mesh_im mim(m);
  mim.set_integration_method(4);

  auto build = [&](getfem::model &md, bool disabled) {
    md.add_fem_variable("u", mf_u);
    md.add_fem_variable("p", mf_p);
    md.add_initialized_scalar_data("lambda", 2.);
    md.add_initialized_scalar_data("mu", 1.);
    getfem::add_nonlinear_term(md, mim, "(mu*(Grad_u+Grad_u')"
                               "+ lambda*Trace(Grad_u)*Id(meshdim)"
                               "+ Grad_u*Grad_u'):Grad_Test_u");
    getfem::add_nonlinear_term(md, mim, "p*Div_u*Test_p + Test_p*p"
                               "+ Norm_sqr(Grad_p)*Grad_p.Grad_Test_p");
    getfem::add_Dirichlet_condition_with_simplification(md, "u", 1);
    size_type ib = getfem::add_linear_term(md, mim, "u.Test_u");
    if (disabled) md.disable_brick(ib);
    return ib;
  };
  auto set_variables = [&](getfem::model &md, scalar_type a) {
    base_vector &U = md.set_real_variable("u");
    for (size_type i = 0; i < U.size(); ++i) U[i] = a*sin(1.+double(i));
    base_vector &P = md.set_real_variable("p");
    for (size_type i = 0; i < P.size(); ++i) P[i] = a*cos(2.+double(i));
  };
  auto check = [&](getfem::model &md, scalar_type a, bool disabled) {
    getfem::model md2;
    build(md2, disabled);
    set_variables(md2, a);
    md2.assembly(getfem::model::BUILD_ALL);
    getfem::model_real_sparse_matrix K(md.real_tangent_matrix());
    scalar_type norm = gmm::mat_norminf(K);
    gmm::add(gmm::scaled(md2.real_tangent_matrix(), scalar_type(-1)), K);
    scalar_type error = gmm::mat_norminf(K);
    base_vector R(md.real_rhs());
    gmm::add(gmm::scaled(md2.real_rhs(), scalar_type(-1)), R);
    cout << "Kept tangent structure test (N=" << N << ", a=" << a
         << ", disabled=" << disabled << "), error : " << error
         << ", rhs error : " << gmm::vect_norminf(R) << endl;
    GMM_ASSERT1(error < 1E-12 * norm && gmm::vect_norminf(R) < 1E-12 * norm,
                "Error in the tangent matrix with kept structure");
  };

  getfem::model md;
  size_type ib = build(md, false);
  for (scalar_type a : {0.01, 0.01, 0.01, 0.02, 0.05}) {
    set_variables(md, a);
    md.assembly(getfem::model::BUILD_ALL);
    check(md, a, false);
  }
  md.disable_brick(ib);
  for (int i = 0; i < 3; ++i) {
    md.assembly(getfem::model::BUILD_ALL);
    check(md, 0.05, true);
  }
}



int main(int argc, char *argv[]) {

  GETFEM_MPI_INIT(argc, argv);
  GMM_SET_EXCEPTION_DEBUG; // Exceptions make a memory fault, to debug.
  FE_ENABLE_EXCEPT;        // Enable floating point exception for Nan.
  
  test_new_assembly(2, 25, 2);
  test_new_assembly(3, 7, 2);

  for (int mode = 0; mode < 3; ++mode) {
    test_tensor_structure(2, 2, 4, 2, mode);
    test_tensor_structure(3, 3, 2, 2, mode);
    test_tensor_structure(2, 3, 4, 2, mode);
    test_tensor_structure(3, 2, 2, 2, mode);
  }

  test_fused_assembly(2, true, "IM_TRIANGLE(4)");
  test_fused_assembly(3, true, "IM_TETRAHEDRON(5)");
  test_fused_assembly(3, false, "IM_GAUSS_PARALLELEPIPED(3,10)");

  test_kept_tangent_structure(2);
  test_kept_tangent_structure(3);


  // testbug();
  
  param.init(argc,argv);
  std::vector<bool> tests(NB_TESTS, true);
  if (param.do_what >=0 && param.do_what < NB_TESTS) {
    std::fill(tests.begin(),tests.end(),false);
    tests[param.do_what]=true;
  }
  
  
  cerr << "\n\n-----------------------------PERFORMANCE TESTS------------"
       << "---------\n\n";   
  
  cout << "failures: " << fail_cnt << endl;

  GETFEM_MPI_FINALIZE;

  return fail_cnt; 
}
