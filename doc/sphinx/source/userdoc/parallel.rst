.. $Id$

.. include:: ../replaces.txt

.. highlight:: c++

.. _ud-parallel:

MPI Parallelization of |gf|
===========================

Of course, each problem may require a specific
parallelization, adapted to its specificities, to
obtain a good load balancing. You may build your own parallelization
using the mesh regions to parallelize assembly procedures.

Nevertheless, the model object offers a generic parallelization based on `Open MPI <https://www.open-mpi.org>`_
(communication between processes),
`METIS <http://glaros.dtc.umn.edu/gkhome/metis/metis/overview>`_
(partition of the mesh)
and `MUMPS <http://graal.ens-lyon.fr/MUMPS>`_ (parallel sparse direct solver).
It is available with the compiler option ``-D GETFEM_PARA_LEVEL=2``
and the library itself has to be compiled with the
option ``--enable-paralevel=2`` of the configure script.
The initial MPI parallelization of |gf| was designed with the help of Nicolas Renon from CALMIP, Toulouse.


When the configure script is run with the option ``--enable-paralevel=2``,
it searches for MPI, METIS and parallel MUMPS libraries.
If the Python interface is built, it also searches for the MPI4PY library.
In that case, the Python interface can
be used to drive the parallel version of |gf| (the other interfaces have
not been parallelized for the moment). See demo_parallel_laplacian.py in
the interface/tests/python directory.

With the option ``-D GETFEM_PARA_LEVEL=2``, each mesh used is implicitly
partitioned (using METIS) into a
number of regions corresponding to the number of processors and the assembly
procedures are parallelized. This means that the tangent matrix and the
constraint matrix assembled in the model are distributed.
The choice made (for the moment) is not to distribute the vectors,
so that the right hand side vectors of the model
are communicated to each processor (the contributions are summed
at the end of the assembly and each processor has the complete vector).
Note that you have to keep in mind that the matrices stored by the
bricks are all distributed.

A model of C++ parallelized program is :file:`tests/elastostatic.cc`.
To run it in parallel, you have to launch for instance::

  mpirun -n 4 elastostatic elastostatic.param

For a program using the Python interface, the call reads::

  mpirun -n 4 python demo_parallel_laplacian.py

If you do not perform a `make install`, do not forget to first set the shell variable PYTHONPATH to the |gf| Python library, for instance with::

  export PYTHONPATH=my_getfem_directory/interface/src/python


State of progress of |gf| MPI parallelization
---------------------------------------------

The parallelization of |gf| is still considered a "work in progress". A number of procedures are still sequential. Of course, a good test of the correctness of the parallelization of your program is to check that the result of the computation is indeed independent of the number of processes.

- Assembly procedures

  Most assembly procedures (in :file:`getfem/getfem_assembling.h`) have a parameter corresponding to the region on which the assembly is computed. They are not parallelized themselves, but are meant to be called with a different region in each process to distribute the job. Note that the file :file:`getfem/getfem_config.h` contains a procedure called MPI_SUM_SPARSE_MATRIX which gathers the contributions of a distributed sparse matrix.

  The following assembly procedures are implicitly parallelized using the option ``-D GETFEM_PARA_LEVEL=2``:

  * computation of norms (``asm_L2_norm``, ``asm_H1_norm``, ``asm_H2_norm`` ..., in :file:`getfem/getfem_assembling.h`),

  * ``asm_mean_value`` (in :file:`getfem/getfem_assembling.h`),

  * ``error_estimate`` (in :file:`getfem/getfem_error_estimate.h`).

  This means in particular that these functions have to be called on each
  processor.

- Mesh_fem object

  The dof numbering of the getfem::mesh_fem object remains sequential and is executed on each process. Its parallelization remains to be done. This could affect the efficiency of the parallelization for very large and/or evolving meshes.


- Model object and bricks

  The model system is globally parallelized, which mainly means that the
  assembly procedures of standard bricks use a METIS partition of the
  meshes to distribute the assembly. The tangent/stiffness matrices
  remain distributed and the standard solve calls the parallel version
  of MUMPS (which accepts distributed matrices).

  For the moment, the procedure ``actualize_sizes()`` of the model
  object remains sequential and is executed on each process.
  Its parallelization remains to be done.

  Some specificities:

  * The explicit matrix brick: the given matrix is considered to be
    distributed. If it is not, only add it on the master process (otherwise,
    the contribution will be multiplied by the number of processes).

  * The explicit rhs brick: the given vector is not considered to be
    distributed. Only the given vector on the master process is taken into
    account.

  * Constraint brick: the given matrix and rhs are not considered to be
    distributed. Only the given matrix and vector on the master process are
    taken into account.

  * Concerning contact bricks, only integral contact bricks are fully
    parallelized for the moment. Nodal contact bricks work in parallel
    but all the computation is done on the master process.



