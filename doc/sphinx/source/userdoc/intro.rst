.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-intro:

Introduction
============

The |gf| project focuses on the development of a generic and
efficient |c++| library for the elementary computations of finite element
methods. The goal is to provide a library allowing the
computation of any elementary matrix (even for mixed finite element
methods) on the largest class of methods and elements, and in
arbitrary dimension (i.e. not only for 2D and 3D problems).

It offers a complete separation between integration methods (exact or
approximate), geometric transformations (linear or not) and finite
element methods of arbitrary degrees. It can really relieve a more
integrated finite element code of the technical difficulties of
elementary computations.

Examples of available finite element methods are: Pk on simplices of
arbitrary degree and dimension, Qk on parallelepipeds, P1, P2 with
bubble functions, Hermite elements, elements with hierarchical basis
(for multigrid methods for instance), discontinuous Pk or Qk, XFem,
Argyris, HCT, Raviart-Thomas, etc.

The addition of a new finite element method is straightforward. Its
description on the reference element must be provided (in most
cases, this is the description of the basis functions, and nothing
more). Extensions are provided for Hermite elements, piecewise
polynomial, non-polynomial and vector elements, and XFem.

The library also includes the usual tools for finite elements such as
assembly procedures for classical PDEs, interpolation methods,
computation of norms, mesh operations, boundary conditions,
post-processing tools such as extraction of slices from a mesh, etc.

|gf| can be used to build very general finite element codes, where
the finite elements, the integration methods and the dimension of the meshes
are just parameters which can be changed very easily, thus
allowing a large spectrum of experiments. Numerous examples are
available in the ``tests`` directory of the distribution.

|gf| has only a (very) experimental mesher (and builds regular meshes), hence it is generally
necessary to import meshes. The import formats currently known by |gf|
are the |gid|, |gmsh| and *emc2* mesh files. However, given a mesh, it
is possible to refine it automatically.

.. include:: ../license.txt
