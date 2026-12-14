.. $Id: index.rst 4627 2014-04-25 14:26:26Z renard $

.. include:: ../replaces.txt

.. _ud_tutorial:

|gf| Tutorials
##############

Commented examples, each one a complete program.

.. toctree::
   :hidden:

   thermo_coupling
   wheel

Thermo-elastic and electrical coupling
======================================

:ref:`A simple nonlinear coupled problem <tut-thermo_elec_coupling>`: model
object, generic assembly, solve and visualization, with the C++ library and
with each interface.

.. image:: images/thumb_thermo.png
   :target: thermo_coupling.html
   :width: 600px
   :alt: Temperature in a plate with three holes heated by Joule effect

Wheel in contact
================

:ref:`A wheel pressed on a deformable foundation <tut-wheel>`: assembly between
two meshes, transformations and fixed size variables, with the Python
interface.

.. image:: images/thumb_wheel.png
   :target: wheel.html
   :width: 360px
   :alt: Von Mises stress in a wheel in contact with a deformable foundation
