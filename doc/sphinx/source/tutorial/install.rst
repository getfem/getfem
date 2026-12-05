.. $Id: install.rst 4738 2014-07-27 12:25:54Z renard $

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-install-tut:

How to install
==============

Since |gf| is developed on Linux (Ubuntu), the installation is simpler on Linux, especially on Debian-based distributions (Debian/Ubuntu/Mint). However, |gf| can also be installed on other Linux distributions, on macOS and on Windows. To compile |gf| from the sources, you need a recent C++ compiler (supporting the C++14 standard) and a recent version of Python.

The main dependencies of |gf| on other libraries are:

* a git client, automake, autoconf and libtool if you want to build the
  binaries from the git version, to get the latest changes;

* the Python development files (Python.h, etc.) and the |np| and |sp| packages
  if you want to build the Python interface;

* the sequential MUMPS package (direct solver for sparse matrices) if you want to use it instead of the version of SuperLU distributed with |gf|;

* the parallel MUMPS, METIS and MPI4PY packages if you want to use the parallel (MPI) version of |gf|;

* the Qhull package for mesh generation and fictitious domain applications;

* the BLAS and LAPACK packages.

The |gf| C++ library can be built on its own or together with the Python, Scilab and/or Matlab interfaces.

You can also install the stable release of |gf| on Linux distributions with the corresponding package management system.

More specific information on how to build the |gf| C++ library can be found on the `download and install <../download.html>`_ page.
