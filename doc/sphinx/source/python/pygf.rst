.. include:: ../replaces.txt

|py| |gf| interface
===================

Introduction
------------

|gf| provides an interface to the |py| scripting language. |py| is a nice,
cross-platform and free language. With the NumPy package,
Python provides a subset of the Matlab features (i.e. dense arrays). The
`VTK`_ toolkit may provide visualization tools through its Python interface (or
through `MayaVi`_), and data files for `OpenDX`_ may be exported. In this guide,
however, the results are visualized by exporting them to the `Gmsh`_
post-processing format. The sparse matrix routines are provided by the |gf|
interface.

The Python interface is available through the Python module getfem.py. To
use the interface, you have to load it with::

  import getfem
  m = getfem.Mesh('cartesian', range(0, 3), range(0,3))

or::

  from getfem import *
  m = Mesh('cartesian', range(0, 3), range(0,3))

If the getfem.py module (and the internal \_getfem.so) is not installed in a
standard location for Python, you may have to set the ``PYTHONPATH``
environment variable to its location, for example with::

  import sys
  sys.path.append('.../getfem/getfem++/interface/src/python/')


Parallel version
----------------

For the moment, the Python interface is the only one which interfaces the MPI parallel version of |gf|. See :ref:`ud-parallel`.

Memory Management
-----------------

A nice advantage over the Matlab interface is that you do not have to
explicitly delete the objects which are not used any more: this is done
automagically. You can however inspect the content of the |gf| workspace
with the function ``getfem.memstats()``.

Documentation
-------------

The `getfem` module is extensively documented. This documentation has been
extracted into the :ref:`api`. The user guide of the Matlab interface may also be used,
as 95% of its content translates quite directly into Python (except
for the plotting functions, which are specific to Matlab).

|py| |gf| organization
----------------------

The general organization of the Python interface is the following:

  * Each class of the Matlab interface has a corresponding class in the
    Python interface: the gfMesh class becomes the getfem.Mesh class in Python,
    gfSlice becomes getfem.Slice, etc.
  * Each get and set method of the Matlab interface has been translated into a
    method of the corresponding class in the Python interface. For example::

      gf_mesh_get(m, 'outer faces');
      gf_mesh_get(m, 'pts');

    becomes::

      m.outer_faces();
      m.pts();

    Some methods have been renamed when there was an ambiguity, for example
    ``gf_mesh_set(m, 'pts', P)`` is ``m.set_pts(P)``.
  * The other functions of the Matlab interface have a very simple mapping to their Python
    equivalents:

    +----------------------------+-------------------------------+
    | gf_compute(mf,U,'foo',...) | getfem.compute_foo(mf,U) or   |
    |                            | getfem.compute('foo',...)     |
    +----------------------------+-------------------------------+
    | gf_asm('foobar',...)       | getfem.asm_foobar(...) or     |
    |                            | getfem.asm('foobar',...)      |
    +----------------------------+-------------------------------+
    | gf_linsolve('gmres',...)   | getfem.linsolve_gmres(...) or |
    |                            | getfem.linsolve('gmres',...)  |
    +----------------------------+-------------------------------+

.. figure:: images/hierarchy.png
   :align: center
   :scale: 75

   python-getfem interface main objects hierarchy.

.. class:: CvStruct(self, *args)

  Descriptor for convex structure objects, which store formal information about convex
  structures (nb. of points, nb. of faces which are themselves convex
  structures).

.. class:: GeoTrans(self, *args)

  Descriptor for geometric transformation objects (which define the shape/position
  of the convexes).

.. class:: Mesh(self, *args)

  Descriptor for mesh structure (nodes, convexes, geometric transformations for
  each convex).

.. class:: Fem(self, fem_name)

  Descriptor for FEM (Finite Element Method) objects (one per convex, can be
  PK, QK, HERMITE, etc...).

.. class:: Integ(self, *args)

  Descriptor for integration method objects (exact, quadrature formulas, ...).
  Although not linked directly to GeoTrans, an integration method is usually
  specific to a given convex structure.

.. class:: MeshFem(self, *args)

  Descriptor for objects linked to a mesh, where each convex has been assigned
  an FEM.

.. class:: MeshIm(self, *args)

  Descriptor for objects linked to a mesh, where each convex has been assigned
  an integration method.

.. class:: Model(self, *args)

  Descriptor for *model* objects, which hold the global data, variables and
  description of a model. Evolution of the *model state* and *model brick*
  objects of version 4.0 of |gf|.
