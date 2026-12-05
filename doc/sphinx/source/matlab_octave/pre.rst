.. $Id$

.. include:: ../replaces.txt

.. highlight:: matlab

.. _mlab-pre:

Preliminary
===========

This is just a short summary of the terms used in this manual. If you are not
familiar with finite elements, it should be useful (but in any case, you should
definitely read the :ref:`dp`).

The :envvar:`mesh` is composed of :envvar:`convexes`. What we call convexes can be
simple line segments, prisms, tetrahedra, curved triangles, or even something
which is not convex (in the geometrical sense). They all have an associated
:envvar:`reference convex`: for segments, this will be the :math:`[0,1]` segment,
for triangles this will be the canonical triangle :math:`(0,0)-(0,1)-(1,0)`, etc.
All convexes of the mesh are constructed from the reference convex through a
:envvar:`geometric transformation`. In simple cases (when the convexes are
simplices for example), this transformation will be linear (hence it is easily
inverted, which can be a great advantage). In order to define the geometric
transformation, one defines :envvar:`geometrical nodes` on the reference convex.
The geometrical transformation maps these nodes to the :envvar:`mesh nodes`.

On the mesh, one defines a set of basis functions: the :envvar:`FEM`. An FEM is
associated with each convex. The basis functions are also attached to some
geometrical points (which can be arbitrarily chosen). These points are similar to
the mesh nodes, but **they do not have to be the same** (this only happens in very
simple cases, such as a classical :math:`P_1` fem on a triangular mesh). The set
of all basis functions on the mesh forms the basis of a vector space, on which the
PDE will be solved. These basis functions (and their associated geometrical points)
are the :envvar:`degrees of freedom` (abbreviated to :envvar:`dof`). The FEM is
said to be :envvar:`Lagrangian` when each of its basis functions is equal to one
at its attached geometrical point, and vanishes at the geometrical points of the other
basis functions. This is an important property, as it makes it very easy to
:envvar:`interpolate` an arbitrary function on the finite element space.

The finite element method involves the evaluation of integrals of these basis
functions (or of products of basis functions, etc.) on convexes (and faces of
convexes). In simple cases (polynomial basis functions and linear geometrical
transformation), these integrals can be evaluated analytically. In other cases,
they have to be approximated with :envvar:`quadrature formulas`. Hence, an
:envvar:`integration method` is attached to each convex along with the FEM. If you have
to use an approximate integration method, always choose its order carefully (i.e. the
highest degree of the polynomials which are exactly integrated by the method): the
degree of the FEM, the polynomial degree of the geometrical transformation and
the nature of the elementary matrix have to be taken into account. If you are
unsure about the appropriate degree, always prefer a high order integration method
(which will slow down the assembly) to a low order one which will produce a
useless linear system.

The construction of a global linear system from integrals of basis
functions on each convex is the :envvar:`assembly`.

A mesh with a set of FEMs attached to its convexes is called a :envvar:`mesh_fem`
object in |gf|.

A mesh with a set of integration methods attached to its convexes is called a
:envvar:`mesh_im` object in |gf|.

A |mf| can be used to approximate scalar fields (heat, pressure, ...) or vector
fields (displacement, electric field, ...). A |mim| is used to perform
numerical integrations on these fields. Most of the finite elements implemented in
|gf| are scalar (however, :math:`RT_0` and edge elements are also available). Of
course, these scalar FEMs can be used to approximate each component of a vector
field. This is done by setting the :math:`Qdim` of the |mf| to the dimension of
the vector field (i.e. :math:`Qdim=1` :math:`\rm I\hspace{-0.15em}Rightarrow` scalar field,
:math:`Qdim=2` :math:`\rm I\hspace{-0.15em}Rightarrow` 2D vector field etc.).

When solving a PDE, one often has to use more than one FEM. The most important one
is of course the one on which the solution of the PDE is defined. But most
PDEs involve various coefficients, for example:

.. math::

   \nabla\cdot(\lambda(x)\nabla u) = f(x).

Hence one has to define an FEM for the main unknown :math:`u`, but also for the
data :math:`\lambda(x)` and :math:`f(x)` if they are not constant. To
easily interpolate these coefficients on their finite element space, one often
chooses a Lagrangian FEM.

The convexes, mesh nodes, and dof are all numbered. We sometimes refer to the
number associated with a convex as its :envvar:`convex id` (abbreviated to
:envvar:`cvid`). Mesh node numbers are also called :envvar:`point id` (abbreviated
to :envvar:`pid`). Faces of convexes do not have a global numbering, but only a
local number in each convex. Hence functions which need or return a list of faces
always use a two-row matrix, the first row containing convex ids, and the
second one local face numbers.

While the dof are always numbered consecutively, **this is not always the case for
point ids and convex ids**, especially if you have removed points or convexes from
the mesh. To make them a continuous sequence (starting from 1), you
have to call::

  >> gf_mesh_set(m,'optimize structure')
