.. $Id: model.rst 3655 2010-07-17 20:42:08Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: models, model bricks

.. _ud-model-object:


The model object
----------------

The aim of the |mo| object, defined in file :file:`getfem/getfem_models.h`, is to
globally describe a PDE model. It mainly contains two lists: a list of variables
(related or not to |mf| objects) and data (also related or not to |mf|
objects), and a list of bricks. The role of the |mo| object is to coordinate the
bricks and make them produce a linear system of equations. If the model is
linear, this is simply the linear system of equations on the corresponding
dofs. If the model is nonlinear, this is the tangent linear system. There are two versions of the |mo| object: a real one and a complex one.

The declaration of a model object is done by::

  getfem::model md(complex_version = false);

The parameter of the constructor is a boolean which determines whether the model deals with
complex numbers or real numbers. The default is false for a model dealing with real
numbers.

.. _ud-fig-syslin:
.. figure:: images/getfemuserlinearsys.png
   :align: center

   The (tangent) linear system

There are different kinds of variables/data in the model. The variables are the
unknowns of the model. They are (generally) computed by solving the (tangent)
linear system built by the model. Generally, the model has several
variables. Each variable has a certain size (number of degrees of freedom), and the
different variables are sorted in alphanumeric order to form the global unknown
(:math:`U` in Fig. :ref:`ud-fig-syslin`). Each variable is associated with an
interval :math:`I = [n_1, n_2]`, which represents the indices of the degrees of freedom
corresponding to this variable in the global system. The model also stores
some data (in the same format as the variables). The difference between data
and variables is that data are not unknowns of the model. The value of the
data has to be provided. In some cases (nonlinear models), some variables can be
considered as data for some terms. Variables and data are of two kinds:
they can have a fixed size, or they can depend on a finite element method (be the
dofs of a finite element method).

For instance, in the situation described in Fig. :ref:`ud-fig-syslin`, there are four variables in the model, namely :math:`X, Y, V` and :math:`W`. The role of
the model object is to assemble the linear system, i.e. to fill the sub-matrices
corresponding to each variable (:math:`R_{X,X}, R_{Y,Y}, R_{V,V}`, and
:math:`R_{W,W}`) and the coupling terms between two variables (:math:`R_{X,Y},
R_{X,V}, R_{W,V}, \cdots`). These contributions are given by the
different bricks added to the model.

The main methods of a |mo| object are:

.. cpp:function:: getfem::model::is_complex()

   A boolean which says if the model deals with real or complex unknowns and data.

.. cpp:function:: getfem::model::add_fixed_size_variable(name, size)

   Add a variable of fixed size. ``name`` is a string which designates the
   variable.

.. cpp:function:: getfem::model::add_fixed_size_variable(name, sizes)

   Add a variable of fixed size. ``name`` is a string which designates the
   variable. ``sizes`` is the vector of dimensions for matrix or tensor fixed
   size variables.

.. cpp:function:: getfem::model::add_fixed_size_data(name, size)

   Add a data of fixed size. ``name`` is a string which designates the data.

.. cpp:function:: getfem::model::add_fixed_size_data(name, sizes)

   Add a data of fixed size. ``name`` is a string which designates the data.
   ``sizes`` is the vector of dimensions for matrix or tensor fixed
   size variables.

.. cpp:function:: getfem::model::add_initialized_fixed_size_data(name, V)

   Add a data of fixed size initialized with the given vector ``V``. ``name`` is a
   string which designates the data.

.. cpp:function:: getfem::model::add_initialized_scalar_data(name, e)

   Add a data of size 1 initialized with the given scalar value ``e``. ``name`` is
   a string which designates the data.

.. cpp:function:: getfem::model::add_fem_variable(name, mf)

   Add a variable being the dofs of a finite element method ``mf``. ``name`` is a
   string which designates the variable.

.. cpp:function:: getfem::model::add_filtered_fem_variable(name, mf, region)

   Add a variable being the dofs of a finite element method ``mf`` only
   specific to a given region.
   (The standard way in |gf| is to define ``mf`` on the whole domain.)
   ``name`` is a string which designates the variable. ``region`` is the region
   number. This function selects the degrees of freedom whose shape
   functions are nonzero on the given region. Internally, a ``partial_mesh_fem``
   object is used. The method ``mesh_fem_of_variable('name')`` gives
   access to the ``partial_mesh_fem`` built. 

.. cpp:function:: getfem::model::add_fem_data(name, mf, qdim=1)

   Add a data being the dofs of a finite element method ``mf``. ``name`` is a
   string which designates the data.

.. cpp:function:: getfem::model::add_initialized_fem_data(name, mf, V)

   Add a data being the dofs of a finite element method ``mf`` initialized with
   the given vector ``V``. ``name`` is a string which designates the data.

.. cpp:function:: getfem::model::add_multiplier(name, mf, primal_name)

   Add a special variable linked to the finite element method ``mf`` and being a
   multiplier for certain constraints (Dirichlet condition for instance) on a
   primal variable ``primal_name``. The most important point is that the degrees of
   freedom are filtered with a ``partial_mesh_fem`` object, to
   retain only a set of linearly independent constraints. To ensure this, the
   bricks having a term linking the multiplier and the primal variable are called,
   and a special algorithm extracts independent constraints. This
   algorithm is optimized for boundary multipliers (see gmm::range_basis). Use it
   with care for volume multipliers. Note that for complex terms, only
   the real part is considered to filter the multiplier.

.. cpp:function:: getfem::model::add_im_variable(name, imd)

   Add a variable defined on the integration points of the ``im_data`` object imd.
   The variable can be scalar-valued, vector-valued or tensor-valued depending on
   the dimension of imd.
   It increases the number of degrees of freedom of the model by the number of integration points
   times the size of the variable at one integration point.

.. cpp:function:: getfem::model::add_internal_im_variable(name, imd)

   Add a variable defined on the integration points of the ``im_data`` object
   ``imd`` that will be statically condensed out during the linearization of the
   problem. The variable can be scalar-valued, vector-valued or tensor-valued
   depending on the dimension of imd.
   It does not add degrees of freedom to the model.

.. cpp:function:: getfem::model::add_im_data(name, imd)

   Add a data object designated with the string ``name``, defined at all
   integration points of the ``im_data`` object ``imd``.
   The data can be scalar-valued, vector-valued or tensor-valued depending on
   the dimension of imd.

.. cpp:function:: getfem::model::real_variable(name)

   Gives access to the vector value of a variable or data. Real version.

.. cpp:function:: getfem::model::complex_variable(name)

   Gives access to the vector value of a variable or data. Complex version.

.. cpp:function:: getfem::model::mesh_fem_of_variable(name)

   Gives a reference to the |mf| on which the variable is defined. Throws an
   exception if this is not a fem variable.

.. cpp:function:: getfem::model::real_tangent_matrix()

   Gives access to the tangent matrix. Real version. The tangent
   system has to be computed first.

.. cpp:function:: getfem::model::complex_tangent_matrix()

   Gives access to the tangent matrix. Complex version. The
   tangent system has to be computed first.

.. cpp:function:: getfem::model::real_rhs()

   Gives access to the right hand side vector of the linear system. Real version.
   The tangent system has to be computed first.

.. cpp:function:: getfem::model::complex_rhs()

   Gives access to the right hand side vector of the linear system. Complex
   version. The tangent system has to be computed first.


The |br| object
---------------

A model brick is an object which represents a part of a model. It
represents some integral terms of the weak formulation of a PDE model. The
model object contains a list of bricks. All the terms described by the bricks
are finally assembled to build the linear system to be solved (the tangent
linear system for a nonlinear problem). For instance, if a term :math:`\Delta u` is
present in the PDE model (Laplacian of :math:`u`), then the weak formulation
contains the term :math:`\int_{\Omega}\nabla u\cdot\nabla v\ dx`, where :math:`v`
is the test function corresponding to :math:`u`. Then the role of the
corresponding brick is to assemble the term :math:`\int_{\Omega}\nabla\varphi_i
\cdot\nabla\varphi_j\ dx`, where :math:`\varphi_i` and :math:`\varphi_j` are the
shape functions of the finite element method describing :math:`u`. This term is
added by the model object to the global linear system on a diagonal block
corresponding to the variable :math:`u`. The only role of the brick is thus to
call the corresponding assembly procedure when the model object asks for it. The
construction of a brick for such a linear term is thus very simple.

Basically, the brick object derives from the object ``virtual_brick`` defined
in :file:`getfem/getfem_models.h` and should redefine the method
``asm_real_tangent_terms`` or ``asm_complex_tangent_terms`` depending on whether
it is a real term or an intrinsic complex term.


How to build a new brick
------------------------

Note first that the design of a new brick is only necessary for special terms
not covered by the existing bricks nor by the wide range of
terms (including complex coupling terms) of the generic assembly brick
(see :ref:`ud-model-generic-assembly`).

In the spirit in which bricks have been designed, a brick should avoid
storing additional data as much as possible. The parameters of a brick should be
contained in the variables and data of the model. For instance, the parameters of a
linear elasticity brick are the elasticity coefficients. These coefficients have to
be data of the model. When the brick is called by the model object, a list of
variables and data is given to the brick. The great majority of the predefined
bricks do not store any data. This allows such bricks to be instantiated only once.

An example of a brick corresponding to the Laplacian term is the following (other
examples can be found in the file :file:`getfem_models.cc`, which contains the
very standard bricks)::

  struct my_Laplacian_brick: public getfem::virtual_brick {

    void asm_real_tangent_terms(const getfem::model &md, size_type ib,
                                const getfem::model::varnamelist &varl,
                                const getfem::model::varnamelist &datal,
                                const getfem::model::mimlist &mims,
                                getfem::model::real_matlist &matl,
                                getfem::model::real_veclist &vecl,
                                getfem::model::real_veclist &vecl_sym,
                                size_type region, build_version nl) const {
      GMM_ASSERT1(matl.size() == 1,
                  "My Laplacian brick has one and only one term");
      GMM_ASSERT1(mims.size() == 1,
                  "My Laplacian brick need one and only one mesh_im");
      GMM_ASSERT1(varl.size() == 1 && datal.size() == 0,
                  "Wrong number of variables for my Laplacian brick");

      const getfem::mesh_fem &mf_u = md.mesh_fem_of_variable(varl[0]);
      const getfem::mesh_im &mim = *mims[0];

      gmm::clear(matl[0]);
      getfem::asm_stiffness_matrix_for_homogeneous_laplacian
      (matl[0], mim, mf_u, region);
    }

    my_Laplacian_brick(void)
    { set_flags("My Laplacian brick", true /* linear */,
                                      true /* symmetric */,
                                      true /* coercivity */,
                                      true /* real version defined */,
                                      false /* no complex version*/);
    }
  };

The constructor of a brick should call the method ``set_flags``. The first
parameter of this method is a name for the brick (it is used to list the bricks
of a model and to identify them). The other parameters are
flags, respectively:

* if the brick terms are all linear or not.

* if the brick terms are globally symmetric (conjugated in the complex version) or
  at least do not affect the symmetry. The terms corresponding to two different
  variables and declared symmetric are added twice in the global linear system
  (the term and the transpose of the term).

* if the terms do not affect the coercivity.

* if the terms have a real version or not. If yes, the method
  ``asm_real_tangent_terms`` should be redefined.

* if the terms have a complex version or not. If yes, the method
  ``asm_complex_tangent_terms`` should be redefined.

The method ``asm_real_tangent_terms`` is called by the model object for the
assembly of the tangent system. The model object gives the whole framework to the
brick to build its terms. The parameter ``md`` of the ``asm_real_tangent_terms``
method is the model that called the brick, ``ib`` being the brick number in the
model. The parameter ``varl`` is an array of variable/data names defined in this
model and needed in the brick. ``mims`` is an array of |mim| pointers. It
corresponds to the integration methods needed to assemble the terms. ``matl`` is
an array of matrices to be computed. ``vecl`` is an array of vectors to be
computed (rhs or residual vectors). ``vecl_sym`` is an array of vectors to be
computed only for symmetric terms and corresponding to the rhs of the second
variable. A brick can have an arbitrary number of terms. For each term, at least
the corresponding matrix or the corresponding vector has to be filled (or both,
but only in the nonlinear case; see the description of the terms in the next
section). ``region`` is a mesh region number, indicating that the terms have to be
assembled on a certain region. ``nl`` is for nonlinear bricks only. It says whether the
tangent matrix, the residual or both have to be computed (for linear
bricks, everything is computed at each call).

For the very simple Laplacian brick defined above, only one variable and
no data are used, and there is only one term. The lines::

      GMM_ASSERT1(matl.size() == 1,
                  "My Laplacian brick has one and only one term");
      GMM_ASSERT1(mims.size() == 1,
                  "My Laplacian brick need one and only one mesh_im");
      GMM_ASSERT1(varl.size() == 1 && datal.size() == 0,
                  "Wrong number of variables for my Laplacian brick");

are not mandatory and just check that the right numbers of terms (1), integration
methods (1), variables (1) and data (0) are passed to the ``asm_real_tangent_terms``
method.

The lines::

      const getfem::mesh_fem &mf_u = md.mesh_fem_of_variable(varl[0]);
      const getfem::mesh_im &mim = *mims[0];

take the |mf| object of the variable on which the Laplacian term is added
and the |mim| object from the list of integration methods. Finally, the lines::

      gmm::clear(matl[0]);
      getfem::asm_stiffness_matrix_for_homogeneous_laplacian
      (matl[0], mim, mf_u, region);

call a standard assembly procedure for the Laplacian term defined in the file
:file:`getfem/getfem_assembling.h`. The clear method is necessary because,
although the matrices in ``matl`` are guaranteed to have the right sizes, they
may not be cleared before the call of ``asm_real_tangent_terms``.

Note that this simple brick has only one term and is linear. In the case of a
linear brick, either the matrix or the right hand side vector has to be filled,
but not both, depending on the declaration of the term. See below the
addition of the brick to the model.

Let us now see a second example of a simple brick, which prescribes a Dirichlet
condition with a Lagrange multiplier. The Dirichlet condition is
of the form

.. math::

   u = u_D \text{ on } \Gamma,

where :math:`u` is the variable, :math:`u_D` is a given value and :math:`\Gamma`
is a part of the boundary of the considered domain. The weak terms corresponding
to this condition prescribed with a Lagrange multiplier are

.. math::

   \int_{\Gamma} u \mu\ d\Gamma = \int_{\Gamma} u_D \mu\ d\Gamma, \forall \mu \in M,

where :math:`M` is an appropriate multiplier space. The contributions to the
global linear system can be viewed in Fig. :ref:`ud-fig-syslinDir`. The matrix
:math:`B` is the "mass matrix" between the finite element space of the variable
:math:`u` and the finite element space of the multiplier :math:`\mu`.
:math:`L_{u}` is the right hand side corresponding to the data :math:`u_D`.

.. _ud-fig-syslinDir:
.. figure:: images/getfemuserlinsysDir.png
   :align: center
   :width: 7cm

   Contributions of the simple Dirichlet brick

The brick can be defined as follows::

  struct my_Dirichlet_brick: public getfem::virtual_brick {

    void asm_real_tangent_terms(const getfem::model &md, size_type ib,
                                const getfem::model::varnamelist &varl,
                                const getfem::model::varnamelist &datal,
                                const getfem::model::mimlist &mims,
                                getfem::model::real_matlist &matl,
                                getfem::model::real_veclist &vecl,
                                getfem::model::real_veclist &vecl_sym,
                                size_type region, build_version nl) const {
      GMM_ASSERT1(matl.size() == 1,
                  "My Dirichlet brick has one and only one term");
      GMM_ASSERT1(mims.size() == 1,
                  "My Dirichlet brick need one and only one mesh_im");
      GMM_ASSERT1(varl.size() == 2 && datal.size() == 1,
                  "Wrong number of variables for my Laplacian brick");

      const getfem::mesh_fem &mf_u = md.mesh_fem_of_variable(varl[0]);
      const getfem::mesh_fem &mf_mult = md.mesh_fem_of_variable(varl[1]);
      const getfem::mesh_im &mim = *mims[0];
      const getfem::model_real_plain_vector &A = md.real_variable(datal[ind]);
      const getfem::mesh_fem *mf_data = md.pmesh_fem_of_variable(datal[ind]);

      if (mf_data)
        getfem::asm_source_term(vecl[0], mim, mf_mult, *mf_data, A, region);
      else
        getfem::asm_homogeneous_source_term(vecl[0], mim, mf_mult, A, region);

      gmm::clear(matl[0]);
      getfem::asm_mass_matrix(matl[0], mim, mf_mult, mf_u, region);
    }

    my_Dirichlet_brick(void)
    { set_flags("My Dirichlet brick", true /* linear */,
                                      true /* symmetric */,
                                      false /* coercivity */,
                                      true /* real version defined */,
                                      false /* no complex version */);
    }
  };

This brick has again only one term but defines both the matrix and the right hand
side parts. Two variables are concerned, the primal variable on which the
Dirichlet condition is prescribed, and the multiplier variable which should be
defined on a mesh region corresponding to a boundary (it should be added to the
model with the method ``add_multiplier``). The term of the brick is declared
symmetric (see the next section).

The lines::

      const getfem::model_real_plain_vector &A = md.real_variable(datal[ind]);
      const getfem::mesh_fem *mf_data = md.pmesh_fem_of_variable(datal[ind]);

give access to the value of the data corresponding to the right hand
side of the Dirichlet condition and to the |mf| on which this data is defined. If
the data is constant (not described on a fem) then ``mf_data`` is a null pointer.

The lines::

      if (mf_data)
        getfem::asm_source_term(vecl[0], mim, mf_mult, *mf_data, A, region);
      else
        getfem::asm_homogeneous_source_term(vecl[0], mim, mf_mult, A, region);

assemble the right hand side. The two versions correspond to data
defined on a finite element method or to constant size data.

( + some example with a nonlinear term ... )


How to add the brick to a model
-------------------------------

To add a brick to a model, some information has to be passed to the
model:

* A pointer to the brick itself.
* The set of variable names concerned with the terms of the brick.
* The set of data names concerned with the terms of the brick.
* A list of terms description.
* A list of integration methods.
* Possibly the concerned mesh region.

This is done by the call of the |mo| object method::

   md.add_brick(pbr, const getfem::model::varnamelist &varnames,
                     const getfem::model::varnamelist &datanames,
                     const getfem::model::termlist &terms,
                     const getfem::model::mimlist &mims,
                     size_t region);

The method returns the index of the brick in the model. The call of this method is
rather complex, because it can be adapted to many situations. The construction of a
new brick should be accompanied by the definition of a simpler function which adds the new
brick to the model by calling this method.

For instance, for the simple Laplacian brick described above, this function can be
defined as follows::

  size_t add_my_Laplacian_brick(getfem::model &md, const getfem::mesh_im &mim,
                                const std::string &varname,
                                size_t region = size_t(-1)) {
    getfem::pbrick pbr = std::make_shared<my_Laplacian_brick>();
    getfem::model::termlist tl;

    tl.push_back(getfem::model::term_description(varname, varname, true));
    return md.add_brick(pbr, getfem::model::varnamelist(1, varname),
                        getfem::model::varnamelist(), tl,
                        getfem::model::mimlist(1, &mim), region);
  }

This function is called by the user of your brick. The type
``getfem::model::varnamelist`` is a ``std::vector<std::string>`` and represents an
array of variable names. The type ``getfem::model::mimlist`` is a
``std::vector<const getfem::mesh_im *>`` and represents an array of pointers to
integration methods. The type ``getfem::model::termlist`` is an array of term
descriptions. There are two kinds of terms: the terms which only add a right hand side
to the linear (tangent) system, which have to be added to the list with::

  tl.push_back(getfem::model::term_description(varname));

and the terms which contribute to the matrix of the linear system, which have
to be added to the list with::

  tl.push_back(getfem::model::term_description(varname1, varname2, true/false));

In this case, the matrix term is added in the rows corresponding to the variable
``varname1`` and the columns corresponding to the variable ``varname2``. The
third parameter is a boolean which declares whether the term is symmetric or not.
If it is symmetric and if the two variables are different then the assembly
procedure adds the corresponding term AND its transpose. The number of terms is
arbitrary. For each term declared, the brick has to fill the corresponding right
hand side vector (parameter ``vecl`` of ``asm_real_tangent_terms`` above) and/or
the matrix term (parameter ``matl`` of ``asm_real_tangent_terms``) depending on
the declaration of the term. Note that for nonlinear bricks, both the matrix and
the right hand side vectors have to be filled. For linear bricks, if the right
hand side is filled for a term declared to be a matrix term, it is IGNORED.

The variable names and the data names are given in two separate arrays, because the
dependence of the brick is not the same in both cases. A linear term has to be
recomputed if the value of a data is changed but not if the value of a variable is
changed.

The function which adds the simple Dirichlet brick described above can be
defined as follows::

  size_t add_my_Dirichlet_condition_brick(model &md, const mesh_im &mim,
                                          const std::string &varname,
                                          const std::string &multname,
                                          size_t region,
                                          const std::string &dataname) {
    pbrick pbr = std::make_shared<my_Dirichlet_brick>();
    model::termlist tl;
    tl.push_back(model::term_description(multname, varname, true));
    model::varnamelist vl(1, varname);
    vl.push_back(multname);
    model::varnamelist dl;
    if (dataname.size()) dl.push_back(dataname);
    return md.add_brick(pbr, vl, dl, tl, model::mimlist(1, &mim), region);
  }

Here again, the term is declared symmetric, so that the matrix term and its
transpose are added.

