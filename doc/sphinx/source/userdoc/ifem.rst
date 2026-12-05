.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-ifem:

Incorporate new finite element methods in |gf|
==============================================

Basically, it is sufficient to describe an element on the reference element, i.e.
to describe the basis function of each degree of freedom. Intrinsically vector
elements are supported (see for instance the Nedelec and Raviart-Thomas elements).
For finite element methods which are not equivalent through the geometric transformation
(not :math:`\tau`-equivalent in |gf| jargon, such as vector elements, Hermite
elements, ...), an additional linear transformation of the degrees of freedom,
depending on the real element, has to be described (see the implementation of
Argyris element for instance).

Please read :ref:`dp` for more details and see the files
:file:`getfem/getfem_fem.h`, :file:`getfem_fem.cc` for the practical implementation.
