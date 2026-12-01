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
