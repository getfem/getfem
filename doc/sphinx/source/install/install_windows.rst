.. $Id$

.. include:: ../replaces.txt

.. highlight:: none

.. _ud-install-windows:

How to install |gf| from sources on Windows
===========================================

See the `download and install <../download.html>`_ page for general
requirements and the download of the last stable version of |gf|.

Building |gf| in an environment as hostile to open source as Windows
is naturally more painful than on Linux or macOS. Several possibilities
exist to build |gf| with a commercial C++ compiler (see the ``msvc``
directory of the git version of |gf| for some MSVC project files).
We describe in the following how to build the sequential version of
|gf| with both Python and Matlab interfaces under
`MinGW <http://www.mingw.org/>`_
and `Msys <http://www.mingw.org/wiki/MSYSwhich>`_ which provide a
minimal GNU environment for Windows. A similar installation should be
possible with `Cygwin <https://www.cygwin.com/>`_.

  - The first step is to install the 64-bit version of MinGW
    (x86_64, posix, sjlj options,
    see the `MinGW-w64 web page <https://mingw-w64.org/doku.php/download>`_).
    For this, you can use an installer or simply download MinGW and copy it
    in the directory ``C:\mingw64``

  - Also install the 64-bit version of Msys the same way (either with an installer
    or by copying Msys to the directory ``C:\msys``).

  - If it is not done by the installer, add to the Windows path variable the
    directories ``C:\mingw64\bin;C:\msys;C:\msys\bin``. To do so, go to the
    start menu of Windows, search ``"system"``, select
    ``"edit the system environment variables"`` and edit the path variable.

  - Open a Windows command console and enter ``msys``. This should open an Msys
    shell console. If you are familiar with sh/bash, you should feel
    in a more civilized environment, although
    this environment
    is rather minimal (on purpose). Normally, Msys creates a home
    directory for you (try the command ``pwd`` to see the Msys path, and note that it
    corresponds to the Windows path ``C:\msys\home\login``, where ``login`` is
    the name of your home directory). You first have to create a file in this directory
    named ``.profile`` and containing at least the following two lines::

      export CPATH="/usr/local/include"
      export LIBRARY_PATH="$LIBRARY_PATH:/usr/local/lib"

    In theory, this should not be necessary, because ``/usr/local/include``
    and ``/usr/local/lib`` are default directories, but in some configurations
    it does not work without them. Note that you can use any text editor to create
    this file, for instance ``vim`` of Msys (there are also good versions of
    Emacs for Windows, or you can use the rudimentary Notepad of Windows).

  - You will have to compile and install BLAS and LAPACK (it would
    be possible to avoid it, but it is not a difficult step). Download the
    tar.gz source packages of BLAS and LAPACK into your Msys home
    directory. Untar the two archives (for instance with
    ``tar xvzf blas-?.?.?.tar.gz``,  ``tar xvzf lapack-?.?.?.tar.gz``,
    ``?.?.?`` being the version numbers), then
    enter the BLAS source directory, and compile and install BLAS with::

      $ cd blas-?.?.?
      $ make
      $ cp blas_LINUX.a /usr/local/lib/libblas.a
      $ cd ..

    Do the same for LAPACK with::

      $ cd lapack-?.?.?
      $ cp make.inc.example make.inc
      $ cp ../BLAS-?.?.?/blas_LINUX.a librefblas.a
      $ make
      $ cp liblapack.a /usr/local/lib
      $ cd ..

  - You now need the Qhull library to have access to
    the meshing and Xfem tools of |gf|
    (see `Qhull <http://www.qhull.org>`_ and
    `Qhull install instructions <http://www.qhull.org/README.txt>`_).
    Download the sources of Qhull into your Msys home (as you did
    for BLAS and LAPACK), untar them and enter the Qhull source
    directory with Msys. You can compile and install Qhull simply with::

      $ make SO=dll
      $ make install

  - Similarly, we now compile and install a sequential version of
    the sparse linear solver `MUMPS <http://mumps.enseeiht.fr/>`_.
    Again, it is not strictly necessary since a version of
    `Superlu <http://crd-legacy.lbl.gov/~xiaoye/SuperLU/>`_ is
    included with the |gf| sources, but, especially in 3D, MUMPS can solve
    much larger systems. So, download a MUMPS source package into your
    Msys home directory, untar it and follow these steps::

      $ cd MUMPS_?.?.?
      $ cp Make.inc/Makefile.inc.generic.SEQ Makefile.inc

    Then, edit the ``Makefile.inc`` file, and replace ``f90`` with
    ``gfortran`` and ``cc`` with ``gcc``. Then compile MUMPS and install it with::

      $ make all
      $ cp lib/*.a /usr/local/lib
      $ cp libseq/*.a /usr/local/lib
      $ cp include/*.h /usr/local/include


  - At this stage, you should be able to make a first compilation of |gf|
    without the interfaces. Download the last released version of |gf| from the
    `download and install <../download.html>`_ page (you can also download the
    current git version, but it requires the additional installation
    of m4, autoconf, automake and libtool). Then, untar the package, enter
    the source directory of |gf| with Msys and compile with::

      $ ./configure --with-blas="-lblas -lgfortran"
      $ cd superlu
      $ make
      $ cp .libs/libsuperlu.a /usr/local/lib
      $ cd ..
      $ ./configure --with-blas="-lblas -lgfortran" --disable-superlu
      $ make
      $ make check

    The ``make check`` is not necessary, but it checks that the
    compilation is correct. The separate compilation of
    the ``superlu`` library is due to some difficulties with the Msys
    command ``ar``.

Build with the Python interface
*******************************

To build the Python interface, you first have to install a 64-bit version of Python on your system, together with the NumPy and SciPy packages. The simplest way is to install Anaconda (which already contains the NumPy and SciPy packages). For instance, with Anaconda2:

  - Install Anaconda2 and add to windows path ``C:\install_dir\Anaconda2``
    and ``C:\install_dir\Anaconda2\Scripts`` where ``install_dir`` is the
    installation directory of Anaconda2 (``ProgramData`` by default for
    a system installation)

  - close and reopen a Windows command shell and Msys

  - run again::

      $ ./configure --with-blas="-lblas -lgfortran" --disable-superlu

    Python should be detected and the Python interface prepared to be built.

  - Then just run::

      $ make

    It should build the interface correctly. Then just add the Windows
    system variable ``PYTHONPATH`` with the
    value ``c:\msys\home\login\getfem-5.?\interface\src\python``, where
    ``login`` and ``5.?`` have to be adapted. You can also copy the
    directory ``interface\src\python``, where the interface has been built,
    to a Python directory. You can then run the test programs in
    ``interface/tests/python`` using python.


Build with the Matlab interface
*******************************

Here are the additional steps to build the Matlab interface. Of course, a (recent) version of Matlab has to be installed on your system first.

  - You also need an installation of Python, because some Python scripts
    are used to build the interface. You can follow the steps described
    in the previous section for Python interface installation.
    However, for the Matlab interface, Numpy and Scipy are not required.

  - Download `gnumex <http://gnumex.sourceforge.net/>`_ and run it in Matlab
    (see the instructions on the gnumex website). Make it generate the
    ``mexopts.bat`` and ``mexopts.stp`` files in an accessible directory.

  - In the source top directory of |gf|, add the file ``gnumex.opts``
    with the following lines (to be adapted)::

      #!/bin/sh
      MATLAB_ROOT="c:\Program Files\MATLAB\R20???"
      MATLAB_RELEASE=14
      MATLAB_INC_DIR="$MATLAB_ROOT\extern\include"
      MEXOPTS=c:\path_to_mexopts\mexopts.bat

  - Re-run the configure script and compile with::

      $ ./configure --with-blas="-lblas -lgfortran" --disable-superlu --enable-matlab
      $ make

    The Matlab interface should compile without error. If there are
    linker errors, go to the ``interface\src\matlab`` directory
    and try to adapt the library list of the matlab/mex call by copying and pasting the
    command which builds the interface.

  - Once the interface is properly compiled, you can launch Matlab, add the
    path of the compiled interface (on the matlab command line) with::

      add_path('c:\msys\home\login\getfem-5.?\interface/tests/matlab-octave')

    and try the demo matlab programs of the interface in
    ``interface\tests\matlab``. In order not to have to call the ``addpath``
    command each time you open Matlab, you can add a Windows system variable
    ``MATLABPATH`` set to
    ``c:\msys\home\login\getfem-5.?\interface/tests/matlab-octave``.
    You can also move the ``interface\tests\matlab`` directory into your
    Matlab installation directory.



