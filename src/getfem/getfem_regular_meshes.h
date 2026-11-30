/* -*- c++ -*- (enables emacs c++ mode) */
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

 As a special exception, you  may use  this file  as it is a part of a free
 software  library  without  restriction.  Specifically,  if   other  files
 instantiate  templates  or  use macros or inline functions from this file,
 or  you compile this  file  and  link  it  with other files  to produce an
 executable, this file  does  not  by itself cause the resulting executable
 to be covered  by the GNU Lesser General Public License.  This   exception
 does not  however  invalidate  any  other  reasons why the executable file
 might be covered by the GNU Lesser General Public License.

===========================================================================*/

/**@file getfem_regular_meshes.h
   @author  Yves Renard <Yves.Renard@insa-lyon.fr>
   @date December 20, 1999.
   @brief Build regular meshes.
*/
#ifndef GETFEM_REGULAR_MESHES_H__
#define GETFEM_REGULAR_MESHES_H__

#include "getfem_mesh.h"

namespace getfem
{
  /* ******************************************************************** */
  /*	    Generation de maillages reguliers de simplexes.               */
  /* ******************************************************************** */

  /* ******************************************************************** */
  /* ajoute au maillage "me" un maillage regulier de dimension "N"        */
  /* a partir du point "org" defini par les parallelepipedes engendres    */
  /* par la liste des vecteurs "vect". La liste iref est une liste        */
  /* d'entiers correspondant au nombre de parallelepidedes sur chaque     */
  /* dimension. Chaque parallelepidede est simplexifie.                   */
  /* ******************************************************************** */

  void parallelepiped_regular_simplex_mesh_(mesh &me, dim_type N,
    const base_node &org, const base_small_vector *ivect, const size_type *iref);

  template<class ITER1, class ITER2>
    void parallelepiped_regular_simplex_mesh(mesh &me,
					     dim_type N,
	     const base_node &org, ITER1 ivect, ITER2 iref)
  { 
    std::vector<base_small_vector> vect(N);
    std::copy(ivect, ivect+N, vect.begin());
    std::vector<size_type> ref(N);
    std::copy(iref, iref+N, ref.begin());
    parallelepiped_regular_simplex_mesh_(me, N, org, &(vect[0]),
					 &(ref[0]));
  } 

  void parallelepiped_regular_prism_mesh_(mesh &me, dim_type N,
      const base_node &org, const base_small_vector *ivect, const size_type *iref);

  template<class ITER1, class ITER2>
    void parallelepiped_regular_prism_mesh(mesh &me,
					     dim_type N,
	     const base_node &org, ITER1 ivect, ITER2 iref)
  { 
    std::vector<base_small_vector> vect(N);
    std::copy(ivect, ivect+N, vect.begin());
    std::vector<size_type> ref(N);
    std::copy(iref, iref+N, ref.begin());
    parallelepiped_regular_prism_mesh_(me, N, org, &(vect[0]),
					 &(ref[0]));
  } 

  void parallelepiped_regular_mesh_(mesh &me, dim_type N,
    const base_node &org, const base_small_vector *ivect, const size_type *iref, bool linear_gt);

  template<class ITER1, class ITER2>
    void parallelepiped_regular_mesh(mesh &me,
					     dim_type N,
                                     const base_node &org, ITER1 ivect, ITER2 iref, bool linear_gt=false)
  { 
    std::vector<base_small_vector> vect(N);
    std::copy(ivect, ivect+N, vect.begin());
    std::vector<size_type> ref(N);
    std::copy(iref, iref+N, ref.begin());
    parallelepiped_regular_mesh_(me, N, org, &(vect[0]), &(ref[0]), linear_gt);
  } 

  void parallelepiped_regular_pyramid_mesh_(mesh &me, const base_node &org,
   const base_small_vector *ivect, const size_type *iref);

  template<class ITER1, class ITER2>
    void parallelepiped_regular_pyramid_mesh(mesh &me,
                                     const base_node &org, ITER1 ivect, ITER2 iref)
  { 
    int N=3;
    std::vector<base_small_vector> vect(N);
    std::copy(ivect, ivect+N, vect.begin());
    std::vector<size_type> ref(N);
    std::copy(iref, iref+N, ref.begin());
    parallelepiped_regular_pyramid_mesh_(me, org, &(vect[0]), &(ref[0]));
  } 


  /**
     Build a regular mesh of the unit square/cube/, etc.
     @param m the output mesh.

     @param pgt the geometric transformation to use. For example, use 
     @code
     pgt = geometric_trans_descriptor("GT_PK(2,1"); // to build a mesh of triangles
     pgt = geometric_trans_descriptor("QK(3,2)"); // to build a mesh of order 2 parallelepiped
     @endcode

     @param nsubdiv is the number of cells in each direction.  

     @param noised if set, will cause the interior nodes to be randomly "shaken".
   */
  void regular_unit_mesh(mesh& m, std::vector<size_type> nsubdiv, 
			 bgeot::pgeometric_trans pgt, bool noised = false);

  /**
     Build a regular mesh parametrized by the string st.
     The format of st is the following
     std::string st("GT='GT_PK(2,1)'; NSUBDIV=[5,5]; ORG=[0,0]; SIZES=[1,1]; NOISED=0");
     where GT is the geometric transformation, NSUBDIV a vector of the number
     of subdivisions in each coordinate (default value 2), ORG is the origin
     of the mesh (default value [0,0,...]), SIZES is a vector of the sizes
     in each direction (default value [1, 1, ...] and if NOISED=1 the nodes
     of the interior of the mesh are randomly "shaken" (default value NOISED=0).
     All the parameters are optional but GT.

     @param m the output mesh.    
  */
  void regular_mesh(mesh& m, const std::string &st);

  /**
     Build a regular mesh on a ball, parametrized by the string st.
     The format of st is similar to getfem::regular_mesh.
     @see getfem::import_mesh.
     All parameters except the geometric transformation GT are optional.
     Here, parameter NSUBDIV has to be a vector of size 2 that holds the
     number of subdivisions in the core and the peel sub-regions of the mesh.
     SIZES is an one element vector that provides the ball radius
     (default radius is equal to 1).
     If NOISED=1 the nodes in the interior of the individual sub-regions
     of the mesh are randomly "shaken" (default value NOISED=0).
     An additional integer paramater called SYMMETRIES receiving the
     values 1, 2 or 3 (in three dimensions) permits to respectively request
     one half, one quarter or one eighth of the ball to be meshed
     (default value SYMMETRIES=0).

     @param m the output mesh.    
  */
  void regular_ball_mesh(mesh& m, const std::string &st);

  /**
     Build a regular mesh on a ball shell, parametrized by the string st.
     The format of st is similar to getfem::regular_mesh.
     @see getfem::import_mesh.
     All parameters except the geometric transformation GT are optional.
     Here, parameter NSUBDIV has to be a vector of size 2 that holds the
     number of subdivisions in the circumferential and radial direction
     of the mesh.
     SIZES is a two element vector that provides the ball radius and shell
     thickness (default radius is equal to 1 and default thickness is
     ewual to 0.5).
     If NOISED=1 the nodes in the interior of the individual sub-regions
     of the mesh are randomly "shaken" (default value NOISED=0).
     An additional integer paramater called SYMMETRIES receiving the
     values 1, 2 or 3 (in three dimensions) permits to respectively request
     one half, one quarter or one eighth of the ball to be meshed
     (default value SYMMETRIES=0).
     If ORG is given as a vector of size dim(GT)+1, the sphere of radius
     SIZES[0] itself is meshed (a circle in 2D or a sphere surface in 3D,
     with elements of dimension dim(GT), for shells for instance); then
     NSUBDIV and SIZES can be of size 1 (only the circumferential
     subdivisions and the radius are used).

     @param m the output mesh.
  */
  void regular_ball_shell_mesh(mesh& m, const std::string &st);

  /**
     Split each simplex of the mesh m (geometric transformation GT_PK(d,k))
     into d+1 parallelepipeds (GT_QK(d,k)): quadrilaterals for the
     triangles, hexahedra for the tetrahedra. The cell of a vertex has for
     vertices the centers of gravity of the faces (of all dimensions) of the
     simplex containing it; the nodes of a curved simplex (k > 1) are
     mapped by its geometric transformation, so that a curved boundary is
     followed. The regions of m (of convexes and of faces) are transferred.

     @param m the mesh of simplices.
     @param out the mesh of parallelepipeds (may be m).
  */
  void split_simplices_into_parallelepipeds(const mesh &m, mesh &out);

  /**
     A mesh of quadrilaterals from a mesh of triangles (GT_PK(2,k)): the
     pairs of adjacent triangles making a convex quadrilateral of quality
     at least qmin (1 - the largest deviation of its angles from the right
     angle, relative to it) are recombined, the best first (greedy
     matching), then each quadrilateral is split into four and each
     remaining triangle into three (as split_simplices_into_parallelepipeds
     does): quadrilaterals only (GT_QK(2,k)), about half the size of the
     triangles. The nodes are mapped by the geometric transformations of
     the triangles (a Coons patch of the four sides of a recombined pair),
     so that a curved boundary is followed. Two triangles are recombined
     only if they are in the same regions and their common edge is in no
     region; the regions are transferred.

     @param m the mesh of triangles.
     @param out the mesh of quadrilaterals (may be m).
     @param qmin the smallest quality of a recombined pair.
  */
  void quadrangulate_triangle_mesh(const mesh &m, mesh &out,
                                   scalar_type qmin = 0.4);

}  /* end of namespace getfem.                                             */


#endif /* GETFEM_REGULAR_MESHES_H__  */
