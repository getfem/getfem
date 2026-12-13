/* -*- c++ -*- (enables emacs c++ mode) */
/*===========================================================================

 Copyright (C) 2002-2026 Amandine Cottaz, Yves Renard
 Copyright (C) 2014-2020 Konstantinos Poulios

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

/**@file getfem_plasticity.h
   @author  Yves Renard <Yves.Renard@insa-lyon.fr>,
   @author  Julien Pommier <Julien.Pommier@insa-toulouse.fr>
   @author  Amandine Cottaz
   @date June 2, 2010.
   @brief Plasticty bricks.
*/
#ifndef GETFEM_PLASTICITY_H__
#define GETFEM_PLASTICITY_H__

#include "getfem_models.h"
#include "getfem_derivatives.h"
#include "getfem_interpolation.h"
#include "gmm/gmm_dense_qr.h"

namespace getfem {

  enum plasticity_unknowns_type {
    DISPLACEMENT_ONLY = 0,
    DISPLACEMENT_AND_PLASTIC_MULTIPLIER = 1,
    DISPLACEMENT_AND_PRESSURE = 2,
    DISPLACEMENT_AND_PLASTIC_MULTIPLIER_AND_PRESSURE = 3
  };

  //=================================================================
  //  Small strain Elastoplasticity Brick
  //=================================================================

  /**
     Adds a small strain plasticity term to the model `md`. This is the
     main GetFEM brick for small strain plasticity. `lawname` is the name
     of an implemented plastic law, `unknowns_type` indicates the choice
     between a discretization where the plastic multiplier is an unknown of
     the problem or (return mapping approach) just a data of the model
     stored for the next iteration. Remember that in both cases, a multiplier
     is stored anyway. `varnames` is a set of variable and data names with
     length which may depend on the plastic law (at least the displacement,
     the plastic multiplier and the plastic strain). `params` is a list of
     expressions for the parameters (at least elastic coefficients and the
     yield stress). These expressions can be some data names (or even
     variable names) of the model but can also be any scalar valid expression
     of the high level assembly language (such as "1/2", "2+sin(X[0])",
     "1+Norm(v)" ...). The last two parameters optionally provided in
     `params` are the `theta` parameter of the `theta`-scheme (generalized 
     trapezoidal rule) used for the plastic strain integration and the
     time-step`dt`. The default value for `theta` if omitted is 1, which
     corresponds to the classical Backward Euler scheme which is first order
     consistent. `theta=1/2` corresponds to the Crank-Nicolson scheme
     (trapezoidal rule) which is second order consistent. Any value
     between 1/2 and 1 should be a valid value. The default value of `dt` is
     'timestep' which simply indicates the time step defined in the model
     (by md.set_time_step(dt)). Alternatively it can be any expression
     (data name, constant value ...). The time step can be altered from one
     iteration to the next one. `region` is a mesh region.

     The available plasticity laws are:

     - "Prandtl Reuss" (or "isotropic perfect plasticity").
       Isotropic elasto-plasticity with no hardening. The variables are the
       displacement, the plastic multiplier and the plastic strain.
       The displacement should be a variable and have a corresponding data
       having the same name preceded by "Previous_" corresponding to the
       displacement at the previous time step (typically "u" and "Previous_u").
       The plastic multiplier should also have two versions (typically "xi"
       and "Previous_xi") the first one being defined as data if
       `unknowns_type = DISPLACEMENT_ONLY` or as a variable if
       `unknowns_type = DISPLACEMENT_AND_PLASTIC_MULTIPLIER`.
       The plastic strain should represent a n x n data tensor field stored
       on mesh_fem or (preferably) on an im_data (corresponding to `mim`).
       The data are the first Lame coefficient, the second one (shear modulus)
       and the uniaxial yield stress. IMPORTANT: Note that this law implements
       the 3D expressions. If it is used in 2D, the expressions are just
       transposed to the 2D. For the plane strain approximation, see below.
     - "plane strain Prandtl Reuss"
       (or "plane strain isotropic perfect plasticity")
       The same law as the previous one but adapted to the plane strain
       approximation. Can only be used in 2D.
     - "Prandtl Reuss linear hardening"
       (or "isotropic plasticity linear hardening").
       Isotropic elasto-plasticity with linear isotropic and kinematic
       hardening. An additional variable compared to "Prandtl Reuss" law:
       the accumulated plastic strain. Similarly to the plastic strain, it
       is only stored at the end of the time step, so a simple data is
       required (preferably on an im_data).
       Two additional parameters: the kinematic hardening modulus and the
       isotropic one. 3D expressions only.
     - "plane strain Prandtl Reuss linear hardening"
       (or "plane strain isotropic plasticity linear hardening").
       The same law as the previous one but adapted to the plane strain
       approximation. Can only be used in 2D.

     See GetFEM user documentation for further explanations on the
     discretization of the plastic flow and on the implemented plastic laws.
     See also GetFEM user documentation on time integration strategy
     (integration of transient problems).

     IMPORTANT : remember that `small_strain_elastoplasticity_next_iter` has
     to be called at the end of each time step, before the next one
     (and before any post-treatment : this sets the value of the plastic
     strain and plastic multiplier).
   */
  size_type add_small_strain_elastoplasticity_brick
  (model &md, const mesh_im &mim,
   std::string lawname, plasticity_unknowns_type unknowns_type,
   const std::vector<std::string> &varnames,
   const std::vector<std::string> &params,
   size_type region = size_type(-1));
  
  /** Function that allows to pass from a time step to another for the
      small strain plastic brick. The parameters have to be exactly the
      same as the ones of the `add_small_strain_elastoplasticity_brick`,
      so see the documentation of this function for any explanations.
      Basically, this brick computes the plastic strain and the plastic
      multiplier and stores them for the next step. Additionaly, it copies
      the computed displacement to the data that stores the displacement
      of the previous time step (typically "u" to "Previous_u").
      It has to be called before any use of
      `compute_small_strain_elastoplasticity_Von_Mises`.
   */
  void small_strain_elastoplasticity_next_iter
  (model &md, const mesh_im &mim,
   std::string lawname, plasticity_unknowns_type unknowns_type,
   const std::vector<std::string> &varnames,
   const std::vector<std::string> &params,
   size_type region = size_type(-1)) ;

  /** This function computes the Von Mises stress field with respect to
      a small strain elastoplasticity term, approximated on `mf_vm`,
      and stores the result into `VM`.  All other parameters have to be
      exactly the same as for `add_small_strain_elastoplasticity_brick`.
      Remember that `small_strain_elastoplasticity_next_iter` has to be called
      before any call of this function.
   */
  void compute_small_strain_elastoplasticity_Von_Mises
  (model &md, const mesh_im &mim,
   std::string lawname, plasticity_unknowns_type unknowns_type,
   const std::vector<std::string> &varnames,
   const std::vector<std::string> &params,
   const mesh_fem &mf_vm, model_real_plain_vector &VM,
   size_type region = size_type(-1));


  // Finite strain elastoplasticity

  /** Add a linear function with the name specified by `name` to represent
      linear isotropoc hardening in plasticity with initial yield limit
      `sigma_y0` and hardening modulus `H`.
      A true value of the `frobenius` argument will express the hardening
      function in terms of Frobenius norms both for the strain input and
      the stress output, instead of the corresponding Von-Mises quantities.
  */
  void ga_define_linear_hardening_function
  (const std::string &name, scalar_type sigma_y0, scalar_type H, bool frobenius=true);

  /** Add a Ramberg-Osgood hardening function with the name specified by
     `name`, for reference stress and strain given by `sigma_ref` and
      `eps_ref` respectively and for a hardening exponent `n`.
      A true value of the `frobenius` argument will express the hardening
      function in terms of Frobenius norms both for the strain input and
      the stress output, instead of the corresponding Von-Mises quantities.
  */
  void ga_define_Ramberg_Osgood_hardening_function
  (const std::string &name,
   scalar_type sigma_ref, scalar_type eps_ref, scalar_type n,
   bool frobenius=false);

  /** Add a Ramberg-Osgood hardening function with the name specified by
     `name`, for reference stress `sigma_ref`, Young's modulus `E`,
      offset parameter `alpha` and hardening parameter `n`.
      A true value of the `frobenius` argument will express the hardening
      function in terms of Frobenius norms both for the strain input and
      the stress output, instead of the corresponding Von-Mises quantities.
  */
  inline void ga_define_Ramberg_Osgood_hardening_function
  (const std::string &name, scalar_type sigma_ref, scalar_type E, 
   scalar_type alpha, scalar_type n, bool frobenius=false) {
    ga_define_Ramberg_Osgood_hardening_function
      (name, sigma_ref, alpha*sigma_ref/E, n, frobenius);
  }

  /** Add a finite strain elastoplasticity brick to the model.
      For the moment there is only one supported law defined through 
      `lawname` as "Simo_Miehe".
      This law supports to possibilities of unknown variables to solve for
      defined by means of `unknowns_type` set to either
      `DISPLACEMENT_AND_PLASTIC_MULTIPLIER` or
      `DISPLACEMENT_AND_PLASTIC_MULTIPLIER_AND_PRESSURE`
      The  "Simo_Miehe" law expects as `varnames` a vector of
      the following names that have to be defined as variables in the
      model:
      - the displacement variable which has to be defined as an unknown,
      - the plastic multiplier which has also defined as an unknown,
      - optionally the pressure variable for a mixed displacement-pressure
        formulation for `DISPLACEMENT_AND_PLASTIC_MULTIPLIER_AND_PRESSURE`
        as `unknowns_type`,
      - the name of a (scalar) fem_data or im_data field that holds the
        plastic strain at the previous time step, and
      - the name of a fem_data or im_data field that holds all
        non-repeated components of the inverse of the plastic right
        Cauchy-Green tensor at the previous time step
        (it has to be a 4 element vector for plane strain 2D problems
        and a 6 element vector for 3D problems).
      The  "Simo_Miehe" law also expects as `params` a vector of
      the following three parameters:
      - an expression for the initial bulk modulus K,
      - an expression for the initial shear modulus G,
      - the name of a user predefined function that decribes
        the yield limit as a function of the hardening variable
        (both the yield limit and the hardening variable values are
         assumed to be Frobenius norms of appropriate stress and strain
         tensors, respectively),
      It also adds two admissibility bricks (det F > 0 and 1-2 ksi > 0
      for the plastic multiplier ksi, see add_admissibility_brick): the
      returned index is the one of the elastoplasticity brick, the next two
      are the limits.
  */
  size_type add_finite_strain_elastoplasticity_brick
  (model &md, const mesh_im &mim,
   std::string lawname, plasticity_unknowns_type unknowns_type,
   const std::vector<std::string> &varnames,
   const std::vector<std::string> &params,
   size_type region = size_type(-1));

  /** This function permits to update the state variables for a finite
      strain elastoplasticity brick, based on the current displacements
      and plastic multiplier fields (optionally also the pressure field
      in the case of a mixed displacement-pressure formulation).
      The parameters have to be exactly the same as the ones of the
     `add_finite_strain_elastoplasticity_brick`, so see the documentation
      of this function for any explanations.
      Basically, `varnames` contains both the names of the input fields as
      well as the names of the fields to be updated.
  */
  void finite_strain_elastoplasticity_next_iter
  (model &md, const mesh_im &mim,
   std::string lawname, plasticity_unknowns_type unknowns_type,
   const std::vector<std::string> &varnames,
   const std::vector<std::string> &params,
   size_type region = size_type(-1));

  /** This function computes the Von Mises stress field with respect to
      a finite strain elastoplasticity term, approximated on `mf_vm`,
      and stores the result into `VM`.  All other parameters have to be
      exactly the same as for `add_finite_strain_elastoplasticity_brick`.
   */
  void compute_finite_strain_elastoplasticity_Von_Mises
  (model &md, const mesh_im &mim,
   std::string lawname, plasticity_unknowns_type unknowns_type,
   const std::vector<std::string> &varnames,
   const std::vector<std::string> &params,
   const mesh_fem &mf_vm, model_real_plain_vector &VM,
   size_type region = size_type(-1));




} /* namespace getfem */

#endif
