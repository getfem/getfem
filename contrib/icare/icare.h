/* -*- c++ -*- (enables emacs c++ mode) */
/*===========================================================================

 Copyright (C) 2002-2026 Michel Fournié, Julien Pommier,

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

 As a special exception, you  may use  this file  as it is a part of a free
 software  library  without  restriction.  Specifically,  if   other  files
 instantiate  templates  or  use macros or inline functions from this file,
 or  you compile this  file  and  link  it  with other files  to produce an
 executable, this file  does  not  by itself cause the resulting executable
 to be covered  by the GNU Lesser General Public License.  This   exception
 does not  however  invalidate  any  other  reasons why the executable file
 might be covered by the GNU Lesser General Public License.

===========================================================================*/
#ifndef NAVIER_STOKES_H_
#define NAVIER_STOKES_H_

#include "getfem/getfem_assembling.h"
#include "getfem/getfem_generic_assembly.h"
#include "getfem/getfem_derivatives.h"
#include "getfem/getfem_export.h"
#include "getfem/getfem_regular_meshes.h"
#include "gmm/gmm.h"

using std::endl; using std::cout; using std::cerr;
using std::ends; using std::cin;

namespace getfem {

/* Small GWFL helpers (the low-level generic assembly was removed in
   GetFEM 6.0) */
template<typename MAT>
void icare_asm_matrix(const MAT &M_, const mesh_im &mim, const mesh_fem &mf_r,
                      const mesh_fem &mf_c, const std::string &expr,
                      const mesh_region &rg,
                      const mesh_fem *mf_w = 0, const base_vector *W = 0) {
  MAT &M = const_cast<MAT &>(M_);
  size_type nr = mf_r.nb_dof(), nc = mf_c.nb_dof();
  ga_workspace workspace;
  gmm::sub_interval Ir(0, nr), Ic(nr, nc);
  base_vector r(nr), c(nc);
  workspace.add_fem_variable("r", mf_r, Ir, r);
  workspace.add_fem_variable("c", mf_c, Ic, c);
  if (mf_w) workspace.add_fem_constant("w", *mf_w, *W);
  workspace.add_expression(expr, mim, rg);
  model_real_sparse_matrix K(nr+nc, nr+nc);
  workspace.set_assembled_matrix(K);
  workspace.assembly(2);
  gmm::add(gmm::sub_matrix(K, Ir, Ic), M);
}

template<typename VEC>
void icare_asm_vector(const VEC &V_, const mesh_im &mim, const mesh_fem &mf_r,
                      const std::string &expr, const mesh_region &rg,
                      const mesh_fem *mf_w = 0, const base_vector *W = 0) {
  VEC &V = const_cast<VEC &>(V_);
  ga_workspace workspace;
  base_vector r(mf_r.nb_dof()), R(mf_r.nb_dof());
  workspace.add_fem_variable("r", mf_r, gmm::sub_interval(0, r.size()), r);
  if (mf_w) workspace.add_fem_constant("w", *mf_w, *W);
  workspace.add_expression(expr, mim, rg);
  workspace.set_assembled_vector(R);
  workspace.assembly(1);
  gmm::add(R, V);
}

template<typename VECTOR>
scalar_type icare_asm_scalar(const mesh_im &mim, const mesh_fem &mfu,
                             const mesh_fem &mfp, const VECTOR &U0,
                             const VECTOR &P0, const std::string &expr,
                             const mesh_region &rg) {
  ga_workspace workspace;
  base_vector U(gmm::vect_size(U0)), P(gmm::vect_size(P0));
  gmm::copy(U0, U); gmm::copy(P0, P);
  workspace.add_fem_constant("u", mfu, U);
  workspace.add_fem_constant("p", mfp, P);
  workspace.add_expression(expr, mim, rg);
  workspace.assembly(0);
  return workspace.assembled_potential();
}



	/*
	 * Adams-Bashfort - For explict treatment
	 */
	
		template<typename VEC1, typename VEC>
	void asm_NS_uuT_Explicite(const VEC1 &V, const mesh_im &mim,
					const mesh_fem &mf, const VEC &U0,
					const mesh_region &rg = mesh_region::all_convexes()) {
	  base_vector W(gmm::vect_size(U0)); gmm::copy(U0, W);
	  icare_asm_vector(V, mim, mf, "(Grad_w*w).Test_r", rg, &mf, &W);
	}	
	
	
  /*
   * div(uuT) term. 
   */
  
    template<typename MAT, typename VEC>
  void asm_NS_uuT(const MAT &M, const mesh_im &mim,
		  const mesh_fem &mf, const VEC &U0,
		  const mesh_region &rg = mesh_region::all_convexes()) {
    base_vector W(gmm::vect_size(U0)); gmm::copy(U0, W);
    icare_asm_matrix(M, mim, mf, mf, "Test_r.(Grad_Test2_c*w)", rg, &mf, &W);
  }
  /*
   * Boundary term for the pressure 
   */
  
    template<typename MAT>
  void asm_B_boundary(const MAT &M, const mesh_im &mim,
		      const mesh_fem &mfu, const mesh_fem &mfp,
		      const mesh_region &rg) {
    icare_asm_matrix(M, mim, mfp, mfu, "-Test_r*(Test2_c.Normal)", rg);
  }


 //template<typename VEC, typename VECTOR>
// void traineePortance2D(VEC &Cd, VEC &Cl, const mesh_im &mim,
//			const mesh_fem &mf, const VECTOR &lambda,
//			const mesh_region &rg) {
//
//   generic_assembly assem;
//   assem.set("l=data$1(#1); V$1()+=comp(vBase(#1).Normal())(i,1,1).l(i);V$2()+=comp(vBase(#1).Normal())(i,1,2).l(i);");
//   
//   assem.push_mi(mim);
//   
//   assem.push_mf(mf);
//   assem.push_data(lambda);
//
//   assem.push_vec(Cd);
//   assem.push_vec(Cl);
//
//   assem.assembly(rg); //region = bord du cylindre
//						 
// }

	
	
		template<typename VEC, typename VECTOR>
	void ClCd2D(VEC &Cxn, VEC &Cxp,VEC &Cyn, VEC &Cyp, const mesh_im &mim,
						   const mesh_fem &mf1,const mesh_fem &mf2, const VECTOR &U0,const VECTOR &P0, const mesh_region &rg) {
	  Cxn[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0,
	    "2*Grad_u(1,1)*Normal(1)+Grad_u(1,2)*Normal(2)+Grad_u(2,1)*Normal(2)", rg);
	  Cxp[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0, "-p*Normal(1)", rg);
	  Cyn[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0,
	    "2*Grad_u(2,2)*Normal(2)+Grad_u(1,2)*Normal(1)+Grad_u(2,1)*Normal(1)", rg);
	  Cyp[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0, "-p*Normal(2)", rg);
	}		

  template<typename VEC, typename VECTOR>
 void ClCd3D(VEC &Cxn, VEC &Cxp,VEC &Cyn, VEC &Cyp, const mesh_im &mim,
			const mesh_fem &mf1, const mesh_fem &mf2,const VECTOR &U0, 
			const VECTOR &P0, const mesh_region &rg) {
   Cxn[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0,
     "2*Grad_u(1,1)*Normal(1)+Grad_u(1,2)*Normal(2)+Grad_u(2,1)*Normal(2)"
     "+Grad_u(3,1)*Normal(3)+Grad_u(1,3)*Normal(3)", rg);
   Cxp[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0, "-p*Normal(1)", rg);
   Cyn[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0,
     "2*Grad_u(2,2)*Normal(2)+Grad_u(1,2)*Normal(1)+Grad_u(2,1)*Normal(1)"
     "+Grad_u(3,2)*Normal(3)+Grad_u(2,3)*Normal(3)", rg);
   Cyp[0] += icare_asm_scalar(mim, mf1, mf2, U0, P0, "-p*Normal(2)", rg);
 }




  /* ******************************************************************** */
  /*		A non-reflective condition.                               */
  /* ******************************************************************** */
  // idée: construire la condition non-réflective comme une condition de dirichlet en explicitant tous les termes: Unp1= Un+dt*Un.N*lamda




// initialisation des CL
// résolution du pb -> nouveau lambda<--| 
//mise à jour de CL de sortie        -->|  


 
  /* non reflective boundary conditions */


  // construction du terme de droite dans [M]*Unp1=F
  // mise en place de Un + Un.N*(dUn/dn).N
    template <typename VEC1, typename VEC2>
  void asm_basic_non_reflective_bc(VEC1 &VV, 
				   const getfem::mesh_im &mim, 
				   const getfem::mesh_fem &mf_u, 
				   const VEC2 &Un0, 
				   const getfem::mesh_fem &mf_mult,
				   scalar_type dt,
				   const getfem::mesh_region &rg) {
    base_vector W(gmm::vect_size(Un0)); gmm::copy(Un0, W);
    std::stringstream ss;
    ss << "(w-(" << dt << ")*(w.Normal)*(Grad_w*Normal)).Test_r";
    icare_asm_vector(VV, mim, mf_mult, ss.str(), rg, &mf_u, &W);
  }
  

    template <typename VEC1, typename VEC2>
  void asm_improved_non_reflective_bc(VEC1 &VV, 
				      const getfem::mesh_im &mim, 
				      const getfem::mesh_fem &mf_u, 
				      const VEC2 &Un0, 
				      const getfem::mesh_fem &mf_mult,
				      scalar_type dt, scalar_type nu,
				      const getfem::mesh_region &rg) {
    size_type N = mf_u.get_qdim();
    GMM_ASSERT1(N == 2 || N == 3, "Wrong dimension");
    base_vector W(gmm::vect_size(Un0)); gmm::copy(Un0, W);
    std::stringstream nudt, dts, t1, ss;
    nudt << "(" << nu*dt << ")"; dts << "(" << dt << ")";
    t1 << "((w(1)+" << nudt.str() << "*Hess_w(1,2,2))/(1+Grad_w(1,1)*"
       << dts.str() << "))";
    ss << "[" << t1.str();
    for (size_type i = 2; i <= N; ++i)
      ss << "; w(" << i << ")+" << nudt.str() << "*Hess_w(" << i << ",2,2)-"
         << dts.str() << "*" << t1.str() << "*Grad_w(" << i << ",1)";
    ss << "].Test_r";
    icare_asm_vector(VV, mim, mf_mult, ss.str(), rg, &mf_u, &W);
  }


}
#endif
