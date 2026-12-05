.. $Id$

.. include:: ../replaces.txt

.. highlight:: none

.. _ud-install-linux:

How to install from sources on Linux
====================================

See the `download and install <../download.html>`_ page for the general requirements and the download of the last stable version of |gf|.



Download sources
----------------

There are two ways to get |gf|: either as a compressed package for the stable
release (file getfem-|version|.tar.gz, available on the `download and install <../download.html>`_ page), or with an anonymous git access (current unstable version under development).

You can get the last stable version directly with:

 * download package:

     $ wget http://download-mirror.savannah.gnu.org/releases/getfem/stable/getfem-|version|.tar.gz

 * unpack:

     $ tar xzf getfem-|version|.tar.gz

 * and go to the root directory of |gf|:

     $ cd getfem-|version|/

For the current git version:

* clone the git repository::

     $ git clone https://git.savannah.nongnu.org/git/getfem.git

* go to the root directory of |gf|::

     $ cd getfem

* and run the ``autogen.sh`` script (you need m4, automake and libtool)::

     $ bash autogen.sh


Compiling
----------

Configure with::

  $ ./configure

then start the compilation with::

  $ make

and finally install with::

  $ make install

Additional help on how to build the Matlab interface on Ubuntu can be found on the page of `Mirko Windhoff <http://windhoff.net/wiki/how_to/build_getfem_matlab_toolbox_on_ubuntu_linux>`_.



Configure options
^^^^^^^^^^^^^^^^^

* If you want to use a different compiler than the one chosen
  automatically by the ``./configure`` script, just specify its
  name on the command line::

    $ ./configure CXX=mycompiler

* If you want to build one of the interfaces, use::

    $ ./configure ``--enable-python``
    $ ./configure ``--enable-scilab``
    $ ./configure ``--enable-matlab``

  depending on the interface you want to build. Note that the python interface
  is build by default.

* If you want to use a specific **BLAS** library, you may have to
  supply the necessary link flags and libs to the configure script
  with::

    $ ./configure BLAS_LIBS="-L/path/to/lib -lfoo -lbar ....etc"

  for example::

    $ ./configure BLAS_LIBS="-L/usr/lib/sse2/atlas -lblas"

* If you want to set the prefix directory where to install the library
  you can use the ``--prefix`` option (the default prefix directory is
  ``/usr/local``)::

    $ ./configure --prefix=my_dest_dir

* By default, the Python interface is built, for Python 3. You can disable the build of the Python interface with::

    $ ./configure --disable-python

Note that the configure script has other options;
``./configure --help`` lists them.


.. warning::

     * On linux/x86_64 platforms, a mandatory option when building |gf|
       (and any static library linked to them) is the ``--with-pic``
       option of their ``./configure`` script.



Scilab interface
^^^^^^^^^^^^^^^^

The installation of the |sci| |gf| toolbox can be somewhat tricky, since it combines a C++ compiler, libraries and the interaction with |sci|. In case of trouble with a
non-GNU compiler, gcc/g++ (>= 8.0) should be a safe solution.


.. caution::

   * The minimal |sci| release is the 5.2.2.

   * you should have built the |gf| static library (i.e. do not use ``./configure
     --disable-static`` when building |gf|). On linux/x86_64 platforms, a
     mandatory option when building |gf| and |gfi| toolbox (and any static library linked
     to them) is the ``--with-pic`` option of their ``./configure`` script.

   * you should have use the ``--enable-scilab`` option to configure the |gf| sources (i.e. ``./configure --enable-scilab`` ...)

You may also use ``--with-scilab-toolbox-dir=toolbox_dir`` to change the default toolbox installation directory (``gfdest_dir/getfem_toolbox``). Use ``./configure --help`` for more options.


Since the Scilab interface is contained in the |gf| sources (in the directory interface/src), you can then compile both the |gf| library and the Scilab interface with::

  make

Optionally, you can install it with::

  make install

If you want to use a different compiler than the one chosen automatically by the ``./configure`` script, just specify its name on the command line: ``./configure CXX=mycompiler``.


Once |gf| is compiled:

  - Go to the Scilab GetFEM interface install directory (interface/src/scilab if the installation is not done)

  - launch Scilab

  - load the GetFEM toolbox with:
    ``exec loader.sce;``

  - You can try to launch a demo with:
    ``cd demos;``
    ``exec demo_static_contact.sce;``

Octave interface
^^^^^^^^^^^^^^^^

You first have to install |octv| with the development package

.. caution::

   * You have first to install |octv|, minimal release 4.1.1 with the development package such
     that the command ``mkoctfile`` is available (liboctave-dev package on Debian, for instance)

   * you should have built the |gf| static library (i.e. do not use ``./configure
     --disable-static`` when building |gf|). On linux/x86_64 platforms, a
     mandatory option when building |gf| and |gfi| toolbox (and any static library linked
     to them) is the ``--with-pic`` option of their ``./configure`` script.

   * you should have use the ``--enable-octave`` option to configure the |gf| sources (i.e. ``./configure --enable-octave`` ...)



The last step is to add the path of the toolbox to the Octave path:

* you can put ``addpath('toolbox_dir', '-begin')`` in your ``$HOME/.octaverc`` file,
* or you can simply use the ``addpath`` command in the Octave command line.

Matlab interface
^^^^^^^^^^^^^^^^

The installation of the |gfi| toolbox can be somewhat tricky, since it combines a
C++ compiler, libraries and the interaction with |Mlab|. In case of trouble with a
non-GNU compiler, gcc/g++ (>= 8.0) should be a safe solution.


.. caution::

   * you should have built the |gf| static library (i.e. do not use ``./configure
     --disable-static`` when building |gf|). On linux/x86_64 platforms, a
     mandatory option when building |gf| and |gfi| (and any static library linked
     to them) is the ``--with-pic`` option of their ``./configure`` script.

   * you should have use the --enable-matlab option to configure the |gf| sources (i.e. ./configure --enable-matlab ...)

You may also use ``--with-matlab-toolbox-dir=toolbox_dir`` to change the default toolbox installation directory (``gfdest_dir/getfem_toolbox``). Use ``./configure --help`` for more options.


Since the Matlab interface is contained in the |gf| sources (in the directory interface/src), you can then compile both the |gf| library and the Matlab interface with::

  make

An optional step is ``make check``, to check the Matlab interface (it
sets some environment variables and runs the ``check_all.m`` script of the ``tests/matlab-octave`` directory of the distribution), and then install it (the libraries
are copied to ``gfdest_dir/lib``, and the MEX and M-files are
copied to ``toolbox_dir``)::

  make install

If you want to use a different compiler than the one chosen automatically by the ``./configure`` script, just specify its name on the command line: ``./configure CXX=mycompiler``.

When the library is installed, you may have to set the ``LD_LIBRARY_PATH``
environment variable to the directory containing the ``libgetfem.so`` and
``libgetfemint.so``, which is ``gfdest_dir/lib``::

  export LD_LIBRARY_PATH=gfdest_dir/lib # if you use bash

The last step is to add the path of the toolbox to the Matlab path:

* you can set the environment variable ``MATLABPATH`` to ``toolbox_dir``
  (``export MATLABPATH=toolbox_dir`` for example).
* or you can put ``addpath('toolbox_dir')`` in your ``$HOME/matlab/startup.m``

A very common problem at this step is the incompatibility of the C and C++ libraries used by Matlab. Matlab is distributed with its own libc and libstdc++ libraries. An error message of the following type occurs when one tries to use a command of the interface::

  /usr/local/matlab14-SP3/bin/glnxa64/../../sys/os/??/libgcc_s.so.1:
  version `GCC_?.?' not found (required by .../gf_matlab.mex??).

To fix this problem, Matlab has to be forced to load the C and C++ libraries of the system. There are two ways to do this. The most radical one is to delete the C and C++ libraries distributed with Matlab (if you have administrator privileges!), for instance with::

  mv /usr/local/matlab14-SP3/sys/os/??/libgcc_s.so.1 libgcc_s.so.1_old
  mv /usr/local/matlab14-SP3/sys/os/??/libstdc++_s.so.6 libstdc++_s.so.6_old
  mv /usr/local/matlab14-SP3/sys/os/??/libgfortran.so.3 libgfortran.so.3_old

The second one is to set the variable LD_PRELOAD before launching Matlab, for instance with (depending on the system)::

  LD_PRELOAD=/usr/lib/libgcc_s.so:/usr/lib/libstdc++.so.6 matlab

More specific instructions can be found in the ``README*`` files of the
distribution.

A few precompiled versions of the Matlab interface are available on the `download and install <../download.html>`_ page of |gf|.


A second problem, arising with recent distributions of Matlab (since 2016a), is the incompatibility of some libraries with the ILP64 version of MKL loaded by Matlab, which uses 64-bit integers instead of the 32-bit ones of most system BLAS/LAPACK libraries. Recent releases of |gf| are compatible with both 64-bit and 32-bit integer BLAS/LAPACK libraries. However, MUMPS, for instance, has to be recompiled with 64-bit integers to be compatible with MKL ILP64, while the MUMPS version of the system uses 32-bit integers. If problems of this kind are encountered, you can try to force Matlab to load 32-bit BLAS and LAPACK libraries with::

  LD_PRELOAD=/usr/lib/libblas.so:/usr/lib/liblapack.so matlab


How to use the Docker images of the Python interface
====================================================

Docker images of |gf| are published on `Docker Hub <https://hub.docker.com/>`_:

- `getfemdoc/getfem <https://hub.docker.com/repository/docker/getfemdoc/getfem>`_

.. hint::

   To run a Python script with the development version::

      $ docker run --rm -v `pwd`:/work getfemdoc/getfem:latest /venv/bin/python3 script.py

   To run the Python interpreter with the development version::

      $ docker run --rm -v `pwd`:/work -t -i getfemdoc/getfem:latest /venv/bin/python3

   To run a Python script with version 5.4::

      $ docker run --rm -v `pwd`:/work getfemdoc/getfem:v5.4 /venv/bin/python3 script.py

   To run the Python interpreter with version 5.4::

      $ docker run --rm -v `pwd`:/work -t -i getfemdoc/getfem:v5.4 /venv/bin/python3

