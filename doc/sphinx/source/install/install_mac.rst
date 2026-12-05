.. $Id$

.. include:: ../replaces.txt

.. highlight:: none

.. _ud-install-mac:

How to install from sources on macOS
======================================

See the `download and install <../download.html>`_ page for the general requirements and the download of the last stable version of |gf|.

First, check that the following components are installed on your system:

  - Xcode
  - Xquartz
  - Homebrew

(XQuartz is not strictly necessary, but more comfortable).

Then, if you download the current git version:

   $ brew install m4

   $ brew install automake

   $ brew install libtool

For the sequential MUMPS:

   $ brew tap brewsci/num

   $ brew install brewsci-mumps --without-mpi

For the parallel one, just omit --without-mpi and also install MPI and METIS.

For Qhull:

   $ brew install qhull

For Python:

   $ pip install numpy

   $ pip install scipy

   $ pip install matplotlib


Download sources
----------------

There are two ways to get |gf|: either as a compressed package for the stable
release (file getfem-|version|.tar.gz, available on the `download and install <../download.html>`_ page), or with an anonymous git access (current unstable version under development).

You can get the last stable version directly with:

 * download package:

     $ curl -# "http://download-mirror.savannah.gnu.org/releases/getfem/stable/getfem-|version|.tar.gz" -o "getfem-|version|.tar.gz"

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
  is build by default and for python 3 version.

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

Note that the configure script has other options;
``./configure --help`` lists them.

Octave interface
^^^^^^^^^^^^^^^^

The compilation of the Octave interface is performed with the ``--enable-octave`` option of the ``configure`` script.

First, the ``octave`` and ``mkoctfile`` commands have to be accessible from your shell prompt (for instance after ``brew install octave``).


The last step is to add the path of the toolbox to the Octave path:

* you can put ``addpath('toolbox_dir', '-begin')`` in your ``$HOME/.octaverc`` file,
* or you can simply use the ``addpath`` command in the Octave command line.


Matlab interface
^^^^^^^^^^^^^^^^

The compilation of the Matlab interface (with the ``--enable-matlab`` option of the ``configure`` script) may fail because of a bad configuration of the Matlab compiler `mex`.

First, the ``matlab`` and ``mex`` commands have to be accessible from your shell prompt. If they are not, add ``Applications/MATLAB_RXXXX.app/bin`` on your path (for instance with ``export PATH=$PATH:Applications/MATLAB_RXXXX.app/bin`` if your shell is ``bash`` and for ``XXXX`` your Matlab installed version. Alternatively, you can make symbolic links to ``matlab`` and ``mex`` executable in ``/usr/local/bin`` thanks to the command ``sudo ln -s Applications/MATLAB_RXXXX.app/bin/matlab matlab`` and ``sudo ln -s Applications/MATLAB_RXXXX.app/bin/mex mex``.

Then, you will probably have to run:

    $ mex -setup

to produce the correct ``mexopts.sh`` file in the ``.matlab/`` directory of your home directory. If it still does not work, then you can try to modify the ``.matlab/mexopts.sh`` or replace it. Some ``mexopts.sh`` files specially adapted to macOS/Xcode are available on the internet (see for instance here for `MATLAB_R2015 <https://gist.github.com/varunagrawal/811e05ee4ca0f6a9952d>`_).




.. caution::

   * you should have built the |gf| static library (i.e. do not use ``./configure
     --disable-static`` when building |gf|).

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

You can then try to run one of the demo programs in ``getfem_root_directory/interface/tests/matlab-octave``.


A few precompiled versions of the Matlab interface are available on the `download and install <../download.html>`_ page of |gf|.









Scilab interface
^^^^^^^^^^^^^^^^

The installation of the |sci| |gf| toolbox can be somewhat tricky, since it combines a C++ compiler, libraries and the interaction with |sci|. In case of trouble with a
non-GNU compiler, gcc/g++ (>= 4.8) should be a safe solution.


.. caution::

   * The minimal |sci| release is the 5.2.2.

   * you should have built the |gf| static library (i.e. do not use ``./configure
     --disable-static`` when building |gf|).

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

