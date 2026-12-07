.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-xfem:

Level-sets, Xfem, fictitious domains, Cut-fem
=============================================

Since v2.0, |gf| offers a number of features to support Xfem
and fictitious domain methods with a cut-fem strategy. Most of these
tools were initially developed by Julien Pommier for the
study published in [LA-PO-RE-SA2005]_.

The implementation is fairly general, based on the use of
level-sets as suggested in [SU-CH-MO-BE2001]_, and allows the simultaneous
use of a large number of level-sets, which can cross each other.

The Xfem implementation for the discretization of the jump follows
the strategy of [HA-HA2004]_, although we had no knowledge of this work
during the implementation. This means that there is no degree of freedom
representing the jump across the level-set. Instead, the degrees of
freedom represent the displacement of each side of the level-set.
This is essential in the presence of level-sets which
intersect each other, because there may be more than two different
zones of continuity inside a single element.

The cut-fem strategy for fictitious domain methods was used for
the first time with |gf| in the study published in [HA-RE2009]_, where
a quite simple stabilization strategy is proposed. Here also, this was done before
we knew of the work of
E. Burman and P. Hansbo [bu-ha2010]_ on that topic.

The tools for Xfem were then enriched by the PhD works
of J. Larsy (see for instance [LA-RE-SA2010]_),
of E. Chahine (see for instance [CH-LA-RE2011]_, [NI-RE-CH2011]_),
of S. Amdouni (see for instance [AM-MO-RE2014]_, [AM-MO-RE2014b]_)
and of M. Fabre (see for instance [Fa-Po-Re2015]_).


.. important::

   All the tools listed below need the package `qhull <http://www.qhull.org>`_
   installed on your system. This package is widely available.
   It computes convex hulls and Delaunay triangulations in arbitrary dimension.

The programs :file:`tests/crack.cc`, :file:`interface/tests/matlab-octave/demo_crack.m` and :file:`interface/tests/python/demo_crack.py` are good examples of the use of these tools.


Representation of level-sets
----------------------------

Some structures are defined to manipulate level-set functions defined by
piecewise polynomial functions on a mesh. In the file
:file:`getfem/getfem_levelset.h` a level-set is represented by a
function defined on a Lagrange fem of a certain degree on a mesh.
The constructor to define a new |gf_ls| is the following::

  getfem::level_set ls(mesh, degree = 1, with_secondary = false);

where ``mesh`` is a valid mesh of type |gf_m|, ``degree`` is the degree of the
polynomials (1 is the default value), and ``with_secondary`` is a boolean whose
default value is false. The secondary level-set is used to represent
fractures (if :math:`p(x)` is the primary level-set function and
:math:`s(x)` is the secondary level-set function, the crack is defined
by :math:`p(x) = 0` and :math:`s(x) \leq 0`: the role of the secondary
is to delimit the crack).

Each level-set function is defined by a |mf| ``mf`` and the dof values
over this |mf|, in a vector. The object |gf_ls| contains a |mf| and the
vectors of dof for the corresponding function(s). The method
``ls.value(0)`` returns the vector of dof for the primary level-set
function, so that these values can be set. The method ``ls.value(1)``
returns the dof vector for the secondary level-set function if any.
The method ``ls.get_mesh_fem()`` returns a reference to the |gf_mf| object.

Note that, in applications, the level-set function often evolves according
to a Hamilton-Jacobi equation (for its re-initialization for instance).
See the :ref:`ud-convect` which can be used in the approximation of a
Hamilton-Jacobi equation.


Mesh cut by level-sets
----------------------

To compute adapted integration methods and finite element methods
representing a field which is discontinuous across one or several level-sets,
a number of precomputations have to be done at the mesh level. The object |gf_mls|, defined in
:file:`getfem/getfem_mesh_level_set.h`,
handles these precomputations. The constructor of this object is the
following::

  getfem::mesh_level_set mls(mesh);

where ``mesh`` is a valid mesh of type |gf_m|. To indicate that
the mesh is cut by a level-set, one has to call the method
``mls.add_level_set(ls)``, where ``ls`` is an object of type |gf_ls|.
An arbitrary number of level-sets can be added. To initialize the object,
or to update it when the value of the level-set function is modified,
one has to call the method ``mls.adapt()``.

In particular, each element cut by the level-set is subdivided into
simplices. Note that the whole cut-mesh is generally not conforming.

The cut-mesh can be obtained, for instance for post-processing, with ``mls.global_cut_mesh(m)``, which fills ``m`` with the cut-mesh.




Adapted integration methods
---------------------------

For fields which are discontinuous across a level-set, integration methods have
to be adapted. The object |gf_mimls| defined in the file
:file:`getfem/getfem_mesh_im_level_set.h` defines a composite integration method
for the elements cut by the level-set. The constructor of this object is the
following::

  getfem::mesh_im_level_set mim(mls, where, regular_im = 0, singular_im = 0);

where ``mls`` is an object of type |gf_mls| and ``where`` is an enum whose
possible values are

* ``getfem::mesh_im_level_set::INTEGRATE_INSIDE`` (integrate over :math:`p(x)<0`),

* ``getfem::mesh_im_level_set::INTEGRATE_OUTSIDE`` (integrate over :math:`p(x)>0`),

* ``getfem::mesh_im_level_set::INTEGRATE_ALL``,

* ``getfem::mesh_im_level_set::INTEGRATE_BOUNDARY`` (integrate over :math:`p(x)=0`
  and :math:`s(x)\leq 0`)

The argument ``regular_im`` should be of type ``pintegration_method``; it is
the integration method applied on each sub-simplex of the composite integration
of the elements cut by the level-set. The optional ``singular_im`` should also be of
type ``pintegration_method`` and is used for crack singular functions: it is
applied to sub-simplices which share a vertex with the crack tip (the specific
integration method ``IM_QUASI_POLAR(..)`` is well suited for this purpose).

The object |gf_mimls| can be used as a classical |gf_mim| object (for instance the
method ``mim.set_integration_method(...)`` sets the integration methods
of the elements which are not cut by the level-set).

To initialize the object, or to update it when the value of the level-set
function is modified, one has to call the method ``mim.adapt()``.


When more than one level-set is declared on the |gf_mls| object, the integration domain can be set more precisely with the method::

  mim.set_level_set_boolean_operations("desc");

where "desc" is a string containing the description of the boolean operation which defines the integration domain. The syntax is simple; for example, if there are 3 different level-sets,

  "a*b*c" is the intersection of the domains defined by each
  level-set (this is the default behavior if this function is not
  called).

  "a+b+c" is the union of their domains.

  "c-(a+b)" is the domain of the third level-set minus the union of
  the domains of the two others.

  "!a" is the complement of the domain of a (i.e. the
  domain where a(x)>0).

  The first level-set is always referred to with "a", the second
  with "b", and so on.


Cut-fem
-------

The implementation of a cut finite element method such as described in [bu-ha2010]_, i.e. a finite element on a fictitious domain restricted to a smaller real domain, is possible with just the previous tools, mainly the adapted integration method. Several examples are available in the |gf| test programs. See for instance :file:`interface/tests/python/demo_fictitious_domains.py` or :file:`interface/tests/matlab-octave/demo_fictitious_domains.m`.

In this context, one often needs to restrict the unknown finite element field to the degrees of freedom whose shape functions have a support which intersects the real domain. This can be done with the ``partial_mesh_fem`` object. See for instance :file:`interface/tests/matlab-octave/demo_structural_optimization.m`.

Note that a stabilization technique often has to be considered to treat possible locking phenomena due to elements with a very small intersection with the real domain, for example when applying a Dirichlet condition. See for instance [bu-ha2010]_, [HA-RE2009]_ and [Fa-Po-Re2015]_.


Discontinuous field across some level-sets
------------------------------------------

The object |gf_mfls| is defined in the file
:file:`getfem/getfem_mesh_fem_level_set.h`. It is derived from |gf_mf| object
and can be used in the same way. It defines a finite element method with
discontinuity across the level-sets (it can deal with an arbitrary number of
level-sets). The constructor is the following::

  getfem::mesh_fem_level_set mfls(mls, mf);

where ``mls`` is a valid object of type ``getfem::mesh_level_set`` and ``mf`` is an object of type
|gf_mf| which defines the finite element method used for elements which are not
cut by the level-sets.

To initialize the object, or to update it when the value of the level-set
function is modified, one has to call the method ``mfls.adapt()``.

To represent discontinuous fields, the finite element method is enriched
with discontinuous functions which are the product of some Heaviside functions
by the shape functions of the finite element method represented by ``mf``
(see [HA-HA2004]_ and [Xfem]_ for more details).


Xfem
----

The Xfem (see [Xfem]_) consists not only in the enrichment with Heaviside functions (which is done by the object ``getfem::mesh_fem_level_set``), but also in the enrichment with the asymptotic displacement at the crack tip. There are several ways to enrich with an asymptotic displacement: enrichment only on the element containing the crack tip as in [Xfem]_, enrichment in a fixed size zone as in [LA-PO-RE-SA2005]_ or [Be-Mi-Mo-Bu2005]_, enrichment with a cut-off function as in [CH-LA-RE2008]_ or [NI-RE-CH2011]_ or with an integral matching condition between the enriched and non-enriched zones as in [CH-LA-RE2011]_. In |gf|, the choice was made for maximum flexibility, to easily implement all the possibilities. As it is mainly a transformation of the finite element method itself, two tools have been defined to produce enriched finite elements::

  getfem::mesh_fem_product mf_asympt(mf_part_unity, mf_sing)
  getfem::mesh_fem_sum mf_sum(mf1, mf2)

where ``mf_sing`` should be a global 'finite element method', in fact just a collection of global functions (with or without a cut-off function) defined with the object ``getfem::mesh_fem_global_function`` (see the file :file:`src/getfem/getfem_mesh_fem_global_function.h`) and ``mf_part_unity`` a basic scalar finite element method. The resulting ``getfem::mesh_fem_product`` is the linear combination of all the products of the shape functions of the two given finite element methods, possibly restricted to a subset of the degrees of freedom of the first finite element method, given by the method ``mf_asympt.set_enrichment(enriched_dofs)``.

Once the asymptotic enrichment is defined, the object ``getfem::mesh_fem_sum`` produces the direct sum of two finite element methods, for instance of the one enriched by the Heaviside functions (``getfem::mesh_fem_level_set`` object) and of the asymptotic enrichment.

See :file:`interface/tests/matlab-octave/demo_crack.m`, :file:`interface/tests/python/demo_crack.py` or :file:`tests/crack.cc` for some examples of the use of these tools.

Additionally, GWFL, the generic weak form language, defines the two commands ``Xfem_plus`` and ``Xfem_minus``, which take into account the jump of any field or of its derivatives across a level-set (see :ref:`ud-gasm-high_xfem`). This allows any interface law to be written easily.


Note also that some procedures are available in the file :file:`src/getfem/getfem_crack_sif.h` to compute the stress intensity factors in 2D (restricted to homogeneous isotropic linearized elasticity).



Post-processing
---------------

Several tools are available to represent the solution only on one side of a level-set, or on both sides taking the discontinuity into account (for Xfem approximations).

When a cut-mesh ``mls`` is used (i.e. a ``getfem::mesh_level_set`` object), it is possible to obtain the set of all sub-elements with the command::

  mls.global_cut_mesh(mcut);

where ``mcut`` has to be an empty mesh, which is filled with the sub-elements. Note that the resulting mesh is not regular, in the sense that the sub-meshes of the elements are not conforming at the element edges/faces. It is however possible to interpolate on a Lagrange fem on this mesh and use it for post-processing, to correctly represent a discontinuous field.

Another way to represent only the relevant part of the solution when a fictitious domain method is used is to use the mesh slices defined by an isovalue of a level-set (see :ref:`ud-export_slices`).

See for instance the files :file:`interface/tests/matlab-octave/demo_crack.m`, :file:`interface/tests/python/demo_fictitious_domains.py` and :file:`interface/tests/matlab-octave/demo_structural_optimization.m`.
