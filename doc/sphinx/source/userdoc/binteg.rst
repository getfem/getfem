.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-binteg:

Selecting integration methods
=============================

The description of an integration method on a whole mesh is done with the
structure |gf_mim|, defined in the file :file:`getfem/getfem_mesh_im.h`.
Basically, this structure describes the integration method on each element of the
mesh. One can instantiate a |gf_mim| object as follows::

  getfem::mesh_im mim(mymesh);

where ``mymesh`` is an already existing mesh. The structure is linked to this
mesh and reacts to its modifications (for example, when the
mesh is refined, the integration method is also refined).

The integration method can be specified element by element, so that
elements of mixed types can be treated, even if their dimensions are different.

To select a particular integration method on a given element, one can use::

  mim.set_integration_method(i, ppi);

where ``i`` is the index of the element and ``ppi`` is the descriptor of the
integration method. Alternative forms of this member function are::

  void mesh_im::set_integration_method(const dal::bit_vector &cvs,
                                        getfem::pintegration_method ppi);
  void mesh_im::set_integration_method(getfem::pintegration_method ppi);

which set the integration method either for the convexes listed in the |bv| cvs,
or all the convexes of the mesh.

The list of all the available descriptors of integration methods is in the file
:file:`getfem/getfem_integration.h`. The descriptors of integration methods are
obtained with the following function::

  getfem::pintegration_method ppi = getfem::int_method_descriptor("name of method");

where ``"name of method"`` is to be chosen among the existing methods. The name of a
method can be retrieved with::

  std::string im_name = getfem::name_of_int_method(ppi);

A non-exhaustive list (see :ref:`ud-appendixb` or
:file:`getfem/getfem_integration.h` for exhaustive lists) of integration methods
is given below.

* ``"IM_NONE()"``:
  Dummy integration method.

* ``"IM_PRODUCT(a, b)"``:
  Description of the integration on the convex which is the direct product
  of the convexes of ``a`` and ``b``.

Examples of approximate integration methods:

* ``"IM_GAUSS1D(k)"``:
  Description of the Gauss integration on a segment of order ``k``. Available for
  all odd values of ``k <= 99``.

* ``"IM_NC(n,k)"``:
  Description of the integration on the reference simplex of dimension ``n`` for
  polynomials of degree ``k`` with the Newton-Cotes method (based on Lagrange
  interpolation).

* ``"IM_PRODUCT(a,b)"``:
  Builds the direct product of the methods ``a`` and ``b``.

* ``"IM_TRIANGLE(2)"``:
  Integration on a triangle of order 2 with 3 points.

* ``"IM_TRIANGLE(7)"``:
  Integration on a triangle of order 7 with 13 points.

* ``"IM_TRIANGLE(19)"``:
  Integration on a triangle of order 19 with 73 points.

* ``"IM_QUAD(2)"``:
  Integration on quadrilaterals of order 2 with 3 points.

* ``"IM_GAUSS_PARALLELEPIPED(2,3)"``:
  Integration on quadrilaterals of order 3 with 4 points (shortcut for
  ``"IM_PRODUCT(IM_GAUSS1D(3),IM_GAUSS1D(3))"``).

* ``"IM_TETRAHEDRON(5)"``:
  Integration on a tetrahedron of order 5 with 15 points.

.. note::

    Note that ``"IM_QUAD(3)"`` cannot integrate exactly the basis functions
    of the ``"FEM_QK(2,3)"`` finite element! Since its basis functions are tensor
    products of 1D polynomials of degree 3, one would need to use ``"IM_QUAD(7)"``
    (6 is not available). Hence ``"IM_GAUSS_PARALLELEPIPED(2,k)"`` should always
    be preferred to ``"IM_QUAD(2*k)"``, since it has fewer integration points.

An alternative way to obtain integration methods is::

  getfem::pintegration_method ppi =
    getfem::classical_exact_im(bgeot::pgeometric_trans pgt);

  getfem::pintegration_method ppi =
    getfem::classical_approx_im(bgeot::pgeometric_trans pgt, dim_type d);

These functions return an exact (i.e. analytical) integration method, or select an
approximate integration method which integrates exactly the polynomials of
degree <= ``d`` (at least) on convexes defined with the specified geometric
transformation.


Methods of the |mim| object
---------------------------

Once an integration method is defined on a mesh, it is possible to obtain
information on it with the following methods (the list is not exhaustive).

.. function:: mim.convex_index()

   Set of the indices (a |dal_bv|) of the elements on which an integration method is defined.

.. function:: mim.linked_mesh()

   Gives a reference to the linked mesh.

.. function:: mim.int_method_of_element(i)

   Gives the descriptor of the integration method defined on the element of index ``i``.

.. function:: mim.clear()

   Clears the structure. No integration method is defined on the
   mesh any more.
