.. $Id: install.rst 4738 2014-07-27 12:25:54Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-intro-tut:

Introduction
============

This tutorial presents the main aspects of the |gf| library on simple commented examples. |gf| allows the numerical modeling of complex problems, including coupled ones. Arbitrary coupling terms are relatively simple to add thanks to a weak form description language. The expressions in weak form are compiled into a list of optimized instructions which are executed during the assembly.

The main features presented are the following:

  - Approximation of multiphysics problems and the use of the generic assembly.
  - The use of fixed-size variables.
  - Contact problems.
  - Fictitious domain functionalities and transformations allowing inter-mesh or inter-region assembly.
  - Continuation / bifurcation problems.

Of course, this tutorial does not replace the documentation. The user documentation (the one of the C++ library) is the reference for the description of the implemented methods. The documentation of each interface describes how to use the features from this interface, but does not repeat the description of the methods. The contributor's guide describes the internal organization of the library.

|Gf| is a free collaborative project hosted on `Savannah <http://savannah.gnu.org>`_ (see https://savannah.nongnu.org/projects/getfem). New contributors are welcome for all aspects of the project.



C++, Python, Scilab or Matlab?
------------------------------



|gf| is basically a library written in C++. However, it has an interface, available in Python, Scilab and Matlab versions, which gives access to all the advanced features. It is recommended to start with the interface in a scripting language, which makes programming easier. The three versions of the interface differ only by small syntax details, except for the graphical post-processing: the Scilab and Matlab interfaces have integrated post-processing, while dedicated software such as ParaView, Mayavi2, PyVista or Gmsh is needed with the Python interface or with the C++ library. The Python interface is compiled by default along with the C++ library.

Using the |gf| interface is a good strategy even for complex applications: the performance is comparable to the direct use of the C++ library, and it is more flexible. However, only the Python interface allows parallel computations (with MPI). Adding a feature to the interface is a relatively simple operation.

The first example of the tutorial (a thermo-elastic and electrical coupling) shows the differences between the use of the C++ library and of the versions of the interface.


Where are the demo files?
-------------------------

Many demonstration programs can be found

* for the C++ examples in the directory::

        tests/

* for the Python interface in the directory::

        interface/tests/python

* for the Scilab interface in the directory::

        interface/src/scilab/demos

* and for the Matlab interface in the directory::

        interface/tests/matlab-octave

