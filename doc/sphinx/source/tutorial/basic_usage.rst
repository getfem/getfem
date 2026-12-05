.. $Id: install.rst 4738 2014-07-27 12:25:54Z renard $

.. include:: ../replaces.txt

.. highlight:: python

.. _tut_bsic_usage:

Basic Usage of |gf|
===================

The structure of |gf| can be summarized as follows:

.. _tut-figstructget:
.. figure:: images/getfem_structure.png
   :align: center
   :scale: 100

A program using |gf| will often have the following structure::


  ... define one or more Mesh objects

  ... define one or more MeshFem objects

  ... define one or more MeshIm objects

  ... define a Model and set it up:

      Model.add_fem_variable(MeshFem, "some variable name")

      Model.add_fem_variable(MeshFem, "another variable name")

      Model.add_fem_data(MeshFem, "some data name")

      Model.add_nonlinear_term(MeshIm,
                               "copy & paste your PDE weak formulation here", MeshRegion)
	
      Model.solve(...options)

Note that instead of defining your PDE terms with GWFL, the generic weak form language (see :ref:`ud-gasm-high` for the details of its syntax), you can use predefined bricks for standard terms: generic elliptic term, linearized or finite strain elasticity, standard boundary conditions, ...
