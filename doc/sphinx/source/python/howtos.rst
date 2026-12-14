.. include:: ../replaces.txt

.. _howtos:

How-tos
=======

Import a Gmsh mesh
------------------

If the file `quad.geo` contains a parameterized mesh, such as:

.. literalinclude:: code_samples/quad.geo
   :language: c
   :linenos:

then, when we run::

  $ gmsh -2 quad.geo -format msh1

the file `quad.msh` is created and contains the encoding of the mesh and of its
regions. We can import this file (*quad.msh*) into |gf|::

  import getfem as gf

  m = gf.Mesh('import','gmsh','quad.msh')
  m.transform([[1,0,0],[0,1,0]])
  print(m.regions())

|gmsh| always writes 3D points, kept by the import: the transformation
makes the planar mesh 2D. The last command shows the *region ids*. When we import the mesh,
we might get the following warning::

  Level 3 Warning in getfem_import.cc, line 137:
    All regions must have different number!

This means that the parametrization of the mesh in the |gmsh| *.geo file* must
assign a **different** number to each region. The problem comes from the fact that
"Physical Surface (200)" and "Physical Line
(200)" can coexist in |gmsh|, since they are different "types of regions" in |gmsh|, which is
not the case in |gf|, where there is only one "type of region".
