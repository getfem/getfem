.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. index:: fem, mesh, mesh_fem

.. _ud-bfem:

Build a finite element method on a mesh
=======================================


The object |gf_mf| defined in :file:`getfem/getfem_mesh_fem.h` is designed to
describe a finite element method on a whole mesh, i.e. to describe the finite
element space on which some variables will be described. This is a rather complex
object which is central in |gf|. Basically, this structure describes the finite
element method on each element of the mesh and some additional optional
transformations. It is possible to have an arbitrary number of finite element
descriptions for a single mesh. This is particularly necessary for mixed methods,
but also to describe different data on the same mesh. One can instantiate a
|gf_mf| object as follows::

  getfem::mesh_fem mf(mymesh);

where ``mymesh`` is an already existing mesh. The structure is linked to this
mesh and reacts to its modifications.

The finite element method can be specified element by element, so that
|mf|'s of mixed types can be treated, even if they contain elements of different
dimensions. For usual elements, the connection between two elements is made when
the two elements are compatible (same degrees of freedom on the common face). The
degrees of freedom are automatically numbered with a Cuthill-McKee
like algorithm. You have to keep in mind that there is absolutely no connection
between the numbering of the vertices of the mesh and the numbering of the degrees
of freedom. Every |gf_mf| object has its own numbering.

There are three levels in the |gf_mf| object:

* The element level: one finite element method per element. It is possible to mix
  elements of different dimensions, and vector and scalar elements.

* The optional vectorization/tensorization (the qdim in |gf| jargon,
  see `glossary`_), for instance to represent a displacement or a
  tensor field in continuum mechanics. Scalar
  elements are used componentwise. Note that you can mix some
  intrinsically vector elements (the Raviart-Thomas element for instance),
  which are not vectorized, and
  scalar elements, which are.

* The optional additional linear transformation (reduction) of the degrees of
  freedom. It consists in defining two matrices, the reduction matrix and the
  extension matrix. The reduction matrix transforms the basic dofs into the
  reduced dofs (the number of reduced dofs has to be less than or equal to the number
  of basic dofs). The extension matrix should describe the inverse transformation.
  The product of the reduction matrix with the extension matrix should be the
  identity matrix (ensuring in particular that the two matrices are of maximal
  rank). This optional transformation can be used to reduce the finite element
  space to a certain region (typically a boundary) or to prescribe some matching
  conditions between fems which are not naturally compatible (for instance fems of
  different degrees).

This construction has to be kept in mind when manipulating the degrees of freedom of a
|gf_mf| object.


First level: manipulating fems on specific elements
---------------------------------------------------

To select a particular finite element method on a given element, use the method::

  mf.set_finite_element(i, pf);

where ``i`` is the index of the element and ``pf`` is the descriptor (of type
|gf_pfem|, basically a pointer to an object which inherits from |gf_vfem|) of the
finite element method. Alternative forms of this member function are::

  void mesh_fem::set_finite_element(const dal::bit_vector &cvs,
                                    getfem::pfem pf);
  void mesh_fem::set_finite_element(getfem::pfem pf);

which set the finite elements either for the convexes listed in the ``bit_vector
cvs``, or for all the convexes of the mesh. Note that the last method makes a call to
the method::

  void mesh_fem::set_auto_add(pfem pf);

which defines the default finite element method, automatically added
on new elements of the mesh (this is very useful, for instance, when a refinement
of the mesh is performed).

The descriptors of finite element methods and integration methods are obtained
with the following function::

  getfem::pfem pf = getfem::fem_descriptor("name of method");

where ``"name of method"`` is to be chosen among the existing methods. The name of a
method can be retrieved with the following functions::

  std::string femname = getfem::name_of_fem(pf);

A non-exhaustive list (see :ref:`ud-appendixa` or :file:`getfem/getfem_fem.h` for
exhaustive lists) of finite element methods is:

* ``"FEM_PK(n,k)"``: classical :math:`P_K` methods on simplices of dimension ``n``
  with polynomials of degree ``k``.

* ``"FEM_QK(n,k)"``: classical :math:`Q_K` methods on parallelepipeds of dimension
  ``n``. Tensor product of :math:`P_K` methods of degree ``k`` on the segment.

* ``"FEM_PK_PRISM(n,k)"``: classical methods on prisms of dimension ``n``.
  Tensor product of two :math:`P_K` methods of degree ``k``.

* ``"FEM_PRODUCT(a,b)"``: tensor product of the two polynomial finite element
  methods ``a`` and ``b``.

* ``"FEM_PK_DISCONTINUOUS(n,k)"``: discontinuous :math:`P_K` methods on simplices
  of dimension ``n`` with polynomials of degree ``k``.

An alternative way to obtain a Lagrange polynomial fem suitable for a given
geometric transformation is to use::

  getfem::pfem getfem::classical_fem(bgeot::pgeometric_trans pg,
                                     short_type degree);
  getfem::pfem getfem::classical_discontinuous_fem(bgeot::pgeometric_trans pg,
                                                   short_type degree);

The |mf| can call these functions directly with::

  void mesh_fem::set_classical_finite_element(const dal::bit_vector &cvs,
                                              dim_type fem_degree);
  void mesh_fem::set_classical_discontinuous_finite_element(const dal::bit_vector &cvs,
                                                            dim_type fem_degree);
  void mesh_fem::set_classical_finite_element(dim_type fem_degree);
  void mesh_fem::set_classical_discontinuous_finite_element(dim_type fem_degree);

Some other methods:

.. cpp:function:: getfem::mesh_fem::convex_index()

   Set of the indices (a |dal_bv|) of the elements on which a finite element method is defined.

.. cpp:function:: getfem::mesh_fem::linked_mesh()

   gives a reference to the linked mesh.

.. cpp:function:: getfem::mesh_fem::fem_of_element(i)

   gives the descriptor of the finite element method defined on the element of index
   ``i`` (does not take into account the qdim nor the optional reduction).

.. cpp:function:: getfem::mesh_fem::clear()

   Clears the structure: no finite element method is defined any more.


Examples
--------

For instance, to describe a :math:`P_1` finite element
method on a triangle, one writes::

  mf.set_finite_element(i, getfem::fem_descriptor("FEM_PK(2, 1)"));

where ``i`` is still the index of the triangle. It is also possible to select a
particular method directly on a set of elements, passing to
``mf.set_finite_element`` a |dal_bv| instead of a single index. For instance::

  mf.set_finite_element(mymesh.convex_index(),
                        getfem::fem_descriptor("FEM_PK(2, 1)"));

selects the method on all the elements of the mesh.


Second level: optional "vectorization/tensorization"
----------------------------------------------------

If the finite element represents an unknown which is a vector field, the method ``mf.set_qdim(Q)`` sets the
target dimension :math:`Q`.

If the target dimension :math:`Q` is set to a value different from :math:`1`, the
scalar FEMs (such as :math:`P_k` fems etc.) are automatically "vectorized" from
the |mf| object point of view, i.e. each scalar degree of freedom appears :math:`Q`
times to represent the :math:`Q` components of the vector field. If an
intrinsically vector element is used, the target dimension of the ``fem`` and
the one of the |mf| object have to match. To sum up,

* if the fem of the :math:`ith` element is intrinsically a vector FEM, then::

    mf.get_qdim() == mf.fem_of_element(i)->target_dim()
    &&
    mf.nb_dof_of_element(i) == mf.fem_of_element(i).nb_dof()

* if the fem has a ``target_dim`` equal to :math:`1`, then::

    mf.nb_dof_of_element(i) == mf.get_qdim()*mf.fem_of_element(i).nb_dof()

Additionally, if the field to be represented is a tensor field instead of a vector field (for instance the stress or strain tensor field in elasticity), it is possible to specify the tensor dimensions with the methods::

  mf.set_qdim(dim_type M, dim_type N)
  mf.set_qdim(dim_type M, dim_type N, dim_type O, dim_type P)
  mf.set_qdim(const bgeot::multi_index &mii)

respectively for a tensor field of order two, four and arbitrary (but limited to 6). For most operations, this is equivalent to declaring a vector field whose size is the product of the dimensions. However, the declared tensor dimensions are taken into account in the high level generic assembly. Remember that the components of a tensor are stored in Fortran order.



The basic degrees of freedom are defined at this level. Some methods of
|gf_mf| give information on the basic dofs:

.. cpp:function:: getfem::mesh_fem::nb_basic_dof_of_element(i)

   gives the number of basic degrees of freedom on the element of index ``i``.

.. cpp:function:: getfem::mesh_fem::ind_basic_dof_of_element(i)

   gives a container (an array) with all the global indices of the basic degrees
   of freedom of the element of index ``i``.

.. cpp:function:: getfem::mesh_fem::point_of_basic_dof(i, j)

   gives a ``bgeot::base_node`` which represents the point associated with the
   basic dof of local index ``j`` on element of index ``i``.

.. cpp:function:: getfem::mesh_fem::point_of_basic_dof(j)

   gives a ``bgeot::base_node`` which represents the point associated with the
   basic dof of global index ``j``.

.. cpp:function:: getfem::mesh_fem::reference_point_of_basic_dof(i, j)

   gives a ``bgeot::base_node`` which represents the point associated with the
   basic dof of local index ``j`` on element of index ``i`` in the coordinates of
   the reference element.

.. cpp:function:: getfem::mesh_fem::first_convex_of_basic_dof(j)

   gives the index of the first element on which the basic degree of freedom of
   global index ``j`` is defined.

.. cpp:function:: getfem::mesh_fem::nb_basic_dof()

   gives the total number of different basic degrees of freedom.

.. cpp:function:: getfem::mesh_fem::get_qdim()

   gives the target dimension ``Q``.

.. cpp:function:: getfem::mesh_fem::basic_dof_on_region(i)

   Returns a |dal_bv| which represents the indices of the basic dofs which are in the
   set of convexes or the set of faces of index ``i`` (see the |gf_m| object).

.. cpp:function:: getfem::mesh_fem::dof_on_region(i)

   Returns a |dal_bv| which represents the indices of the dofs which are in the set of
   convexes or the set of faces of index ``i`` (see the |gf_m| object). For a
   reduced mesh_fem, a dof lies on a region if its corresponding
   shape function is nonzero on this region. The extension matrix is used to make
   the correspondence between basic and reduced dofs.


Third level: optional linear transformation (or reduction)
----------------------------------------------------------

As described above, it is possible to provide two matrices, a reduction matrix
:math:`R` and an extension matrix :math:`E` which will describe a linear
transformation of the degrees of freedom. If :math:`V` is the vector of basic
degrees of freedom, then :math:`U=RV` is the vector of reduced degrees of
freedom. Conversely, given a vector :math:`U` of reduced dofs, :math:`V=EU`
corresponds to a vector of basic dofs. In simple cases, :math:`E` is simply the
transpose of :math:`R`. NOTE that every row of the extension matrix should be
sparse. Otherwise, each assembled matrix will be dense!

A natural condition is that :math:`RE = I` where :math:`I` is the identity matrix.

.. cpp:function:: getfem::mesh_fem::nb_dof()

   gives the total number of different degrees of freedom. If the optional
   reduction is used, this is the number of rows of the reduction matrix.
   Otherwise, it is the number of basic degrees of freedom.

.. cpp:function:: getfem::mesh_fem::is_reduced()

   returns a boolean, true if the reduction is used.

.. cpp:function:: getfem::mesh_fem::reduction_matrix()

   returns a const reference to the reduction matrix :math:`R`.

.. cpp:function:: getfem::mesh_fem::extension_matrix()

   returns a const reference to the extension matrix :math:`E`.

.. cpp:function:: getfem::mesh_fem::set_reduction_matrices(R, E)

   Sets the reduction and extension matrices to ``R`` and ``E`` and validates their
   use.

.. cpp:function:: getfem::mesh_fem::set_reduction(b)

   where :math:`b` is a boolean. Cancels the reduction if :math:`b` is false and
   validates it if ``b`` is true. If ``b`` is true, the extension and reduction
   matrices have to be set previously.

.. cpp:function:: getfem::mesh_fem::reduce_to_basic_dof(idof)

   Sets the reduction and extension matrices which keep only the basic
   dofs present in ``idof``. The parameter ``idof`` is either a |dal_bv| or a
   ``std::set<size_type>``. This is equivalent to the use of a
   ``getfem::partial_mesh_fem`` object.


Obtaining generic |mf|'s
------------------------

It is possible to use the function::

  const mesh_fem &getfem::classical_mesh_fem(const getfem::mesh &mymesh, dim_type K);

to get a classical polynomial |mf| of order :math:`K` on the given ``mymesh``.
The returned |mf| will be destroyed automatically when its linked mesh is
destroyed. All the |mf| built by this function are stored in a cache, which means
that calling this function twice with the same arguments returns the same |mf|
object. As a consequence, you should NEVER modify this |mf|!


The partial_mesh_fem object
---------------------------

The ``getfem::partial_mesh_fem`` object defined in the file
``getfem_partial_mesh_fem.h`` reduces a |gf_mf| object to a set of dofs.
Its interest is that it is not a complete description of a finite element method: it
refers to the original |gf_mf| and just adds reduction and extension matrices. For
instance, you can reduce a |mf| obtained by the function
``getfem::classical_mesh_fem(mesh, K)`` to obtain a finite element method on a
mesh region (which can be a boundary). The ``getfem::partial_mesh_fem`` is in
particular used to describe the multipliers which prescribe boundary
conditions.

The declaration of a ``getfem::partial_mesh_fem`` object is the following::

  getfem::partial_mesh_fem partial_mf(mf);

Then, one has to call the adapt method as follows::

  partial_mf.adapt(kept_dof, rejected_elt = dal::bit_vector());

where ``kept_dof`` and ``rejected_elt`` are some |dal_bv|. ``kept_dof`` is the
list of dof indices of the original |mf| ``mf`` to be kept. ``rejected_elt`` is an
optional parameter which contains a list of element indices on which the
``getfem::partial_mesh_fem`` states that there is no finite element method. This
avoids unnecessary computations during the assembly procedures.
