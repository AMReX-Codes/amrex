.. role:: cpp(code)
   :language: c++

.. role:: fortran(code)
   :language: fortran

.. _sec:gpu:overview:

Overview of AMReX GPU Support
=============================

AMReX's GPU support focuses on providing performance portability
across a range of important architectures with minimal
code changes required at the application level. This allows
application teams to use a single, maintainable codebase that works
on a variety of platforms while allowing for the performance tuning of specific,
high-impact kernels if desired.

Internally, AMReX uses the native programming languages for GPUs: CUDA for NVIDIA, HIP
for AMD and SYCL for Intel. This will be designated with ``CUDA/HIP/SYCL``
throughout the documentation.  However, application teams can also use
OpenACC or OpenMP in their individual codes.

At this time, AMReX does not support cross-native language compilation
(HIP for non-AMD systems and SYCL for non Intel systems).  It may work with
a given version, but AMReX does not track or guarantee such functionality.

AMReX uses an ``MPI+X`` approach to hierarchical parallelism. When running on
CPUs, ``X`` is ``OpenMP``, and threads are used to process tiles assigned to the
same MPI rank concurrently, as detailed in :ref:`sec:basics:mfiter:tiling`. On GPUs,
``X`` is one of ``CUDA/HIP/SYCL``, and tiling is disabled by default
to mitigate the overhead associated with kernel launching. Instead, kernels are usually
launched at the ``Box`` level, and one or more cells
in a given ``Box`` are mapped to each GPU thread, as detailed in :numref:`fig:gpu:threads`
below.

Presented here is an overview of important features of AMReX's GPU strategy.
Additional information that is required for creating GPU applications is
detailed throughout the rest of this chapter:

- Each MPI rank offloads its work to a single GPU. Multiple ranks can share the
  same device, but for best performance we usually recommend ``(MPI ranks == Number of GPUs)``.

- To provide performance portability, GPU kernels are usually launched through ``ParallelFor`` looping constructs
  that use GPU extended lambdas to specify the work to be performed on each loop element. When compiled with GPU
  support, these constructs launch kernels with a large number of GPU threads that only work on a few cells each. This work
  distribution is illustrated in :numref:`fig:gpu:threads`.

.. |a| image:: ./GPU/gpu_2.png
       :width: 100%

.. |b| image:: ./GPU/gpu_3.png
       :width: 100%

.. _fig:gpu:threads:

.. table:: Comparison of OpenMP and GPU work distribution. Pictures provided by Mike Zingale and the CASTRO team.

   +-----------------------------------------------------+------------------------------------------------------+
   |                        |a|                          |                        |b|                           |
   +-----------------------------------------------------+------------------------------------------------------+
   |   OpenMP tiled box.                                 |   GPU threaded box.                                  |
   |   OpenMP threads break down the valid box           |   Each GPU thread works on a few cells of the        |
   |   into two large boxes (blue and orange).           |   valid box. This example uses one cell per          |
   |   The lo and hi of one tiled box are marked.        |   thread, each thread using a box with lo = hi.      |
   +-----------------------------------------------------+------------------------------------------------------+

- These kernels are usually launched inside AMReX's :cpp:`MFIter` and :cpp:`ParIter`
  loops, since in AMReX's approach to parallelism it is assumed that separate :cpp:`Box` objects
  can be processed independently. However, AMReX also provides a :cpp:`MultiFab` version
  of :cpp:`ParallelFor` that can process an entire level worth of :cpp:`Box` objects in
  a single kernel launch when it is safe to do so. :cpp:`ParallelForStrided` and
  :cpp:`ParallelForRedBlack` do the same for a strided subset of points, e.g., one
  color of a multi-color or red-black Gauss-Seidel sweep. With an
  :cpp:`IndexType` argument after the :cpp:`MultiFab`, the loop runs over the
  boxes converted to that index type, e.g., over the nodes of a cell-centered
  :cpp:`MultiFab`.

- AMReX can utilize GPU managed memory to automatically handle memory
  movement for mesh and particle data.  Simple data structures, such
  as :cpp:`IntVect`\s can be passed by value and complex data structures, such as
  :cpp:`FArrayBox`\es, have specialized AMReX classes to handle the
  data movement for the user. This is particularly useful for the early stages
  of porting an application to GPUs. However, for best performance on a
  variety of platforms, we recommend disabling managed memory and handling
  host/device data migration explicitly. managed memory is not used by
  :cpp:`FArrayBox` and :cpp:`MultiFab` by default.

- Best performance is usually achieved when keeping mesh and particle data structures
  on the GPU for as long as possible, minimizing movement back to the CPU.
  In many AMReX applications, the mesh and particle data can stay on the GPU for most
  subroutines except for I/O operations.

- AMReX further parallelizes GPU applications by utilizing streams.
  Streams guarantee execution order of kernels within the same stream, while
  allowing different streams to run simultaneously. AMReX places each iteration
  of :cpp:`MFIter` loops on separate streams, allowing each independent
  iteration to be run simultaneously and sequentially, while maximizing GPU usage.

  The AMReX implementation of streams is illustrated in :numref:`fig:gpu:streams`.
  The CPU runs the first iteration of the MFIter loop (blue), which contains three
  GPU kernels.  The kernels begin immediately in GPU Stream 1 and run in the same
  order they were added. The second (red) and third (green) iterations are similarly
  launched in Streams 2 and 3. The fourth (orange) and fifth (purple) iterations
  require more GPU resources than remain, so they have to wait until resources are
  freed before beginning. Meanwhile, after all the loop iterations are launched, the
  CPU reaches a synchronize in the MFIter's destructor and waits for all GPU launches
  to complete before continuing.

- The Fortran interface of AMReX does not currently have GPU support.  AMReX recommends
  porting Fortran code to C++ when coding for GPUs.

.. raw:: latex

   \begin{center}

.. _fig:gpu:streams:

.. figure:: ./GPU/Streams.png

   Timeline illustration of GPU streams. Illustrates the case of an
   MFIter loop of five iterations with three GPU kernels each being
   run with three GPU streams.

.. raw:: latex

   \end{center}

.. _sec:gpu:build:

Building GPU Support
====================

Building with GNU Make
----------------------

To build AMReX with GPU support, add ``USE_CUDA=TRUE``, ``USE_HIP=TRUE`` or
``USE_SYCL=TRUE`` to the ``GNUmakefile`` or as a command line argument.

AMReX does not require OpenACC, but application codes
can use them if they are supported by the compiler.  For OpenACC support, add
``USE_ACC=TRUE``.  PGI, Cray and GNU compilers support OpenACC.  Thus,
for OpenACC, you must use ``COMP=pgi``, ``COMP=cray`` or ``COMP=gnu``.

Currently, only IBM is supported with OpenMP offloading. To use OpenMP
offloading, make with ``USE_OMP_OFFLOAD=TRUE``.

Compiling AMReX with CUDA requires compiling the code through NVIDIA's
CUDA compiler driver in addition to the standard compiler.  This driver
is called ``nvcc`` and it requires a host compiler to work through.
The default host compiler for NVCC is GCC even if ``COMP`` is set to
a different compiler.  One can change this by setting ``NVCC_HOST_COMP``.
For example, ``COMP=pgi`` alone will compile C/C++ codes with NVCC/GCC
and Fortran codes with PGI, and link with PGI.  Using ``COMP=pgi`` and
``NVCC_HOST_COMP=pgi`` will compile C/C++ codes with PGI and NVCC/PGI.

With CUDA, ``GPU_MIN_BLOCKS=B`` (``-DAMReX_GPU_MIN_BLOCKS=B`` in CMake) limits
the registers per thread in GPU code so that ``B`` blocks of
``GPU_MAX_THREADS`` threads fit on a streaming multiprocessor. A larger ``B``
gives higher occupancy but can cause register spilling. Keep ``B`` times
``GPU_MAX_THREADS`` within the GPU's limit of resident threads per
multiprocessor.

You can use ``amrex-tutorials/Base/HelloWorld/``
to test your programming environment.  For example, building with:

.. highlight:: console

::

   make COMP=gnu USE_CUDA=TRUE USE_MPI=FALSE

should produce an executable named ``main3d.gnu.CUDA.ex``.  You
can run it and that will generate results like:

.. highlight:: console

::

   $ ./main3d.gnu.CUDA.ex
   Initializing AMReX (26.11-6-gb33ab585fb22)...
   Initializing CUDA...
   CUDA initialized with 1 device.
   AMReX (26.11-6-gb33ab585fb22) initialized
   Hello world from AMReX version 26.11-6-gb33ab585fb22
     MPI ranks:      1
     OpenMP threads: 1
     GPU backend:    CUDA
     Rank 0 says hello
   AMReX (26.11-6-gb33ab585fb22) finalized

SYCL configuration variables
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When building with ``USE_SYCL=TRUE``, one can set the following makefile
variables to configure the build

.. raw:: latex

   \begin{center}

.. _tab:gnumakesyclvar:

.. table:: AMReX SYCL-specific GNU Make build options

   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | Variable Name                | Description                                     | Default     | Possible values |
   +==============================+=================================================+=============+=================+
   | SYCL_AOT                     | Enable SYCL ahead-of-time compilation           | FALSE       | TRUE, FALSE     |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | SYCL_AOT_GRF_MODE            | Specify AOT register file mode                  | Default     | Default, Large, |
   |                              |                                                 |             | AutoLarge       |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMREX_INTEL_ARCH             | Specify target if AOT is enabled                | None        | pvc, etc.       |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | SYCL_SPLIT_KERNEL            | Enable SYCL kernel splitting                    | FALSE       | TRUE, FALSE     |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | USE_ONEDPL                   | Enable SYCL's oneDPL algorithms                 | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | SYCL_SUB_GROUP_SIZE          | Specify subgroup size                           | 32          | 64, 32, 16      |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | SYCL_PARALLEL_LINK_JOBS      | Number of parallel jobs in device link          | 1           | 1, 2, 3, etc.   |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
.. raw:: latex

   \end{center}


Building with CMake
-------------------

To build AMReX with GPU support in CMake, add
``-DAMReX_GPU_BACKEND=CUDA|HIP|SYCL`` to the ``cmake`` invocation, for CUDA,
HIP and SYCL, respectively. By default, AMReX uses 256 threads per GPU
block/group in most situations. This can be changed with
``-DAMReX_GPU_MAX_THREADS=N``, where ``N`` is 128 for example.

Enabling CUDA support
^^^^^^^^^^^^^^^^^^^^^

To build AMReX with CUDA support in CMake, add ``-DAMReX_GPU_BACKEND=CUDA`` to the
``cmake`` invocation. For a full list of CUDA-specific configuration options,
check the :ref:`table <tab:cmakecudavar>` below.

.. raw:: latex

   \begin{center}

.. _tab:cmakecudavar:

.. table:: AMReX CUDA-specific build options

   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | Variable Name                | Description                                     | Default     | Possible values |
   +==============================+=================================================+=============+=================+
   | CMAKE_CUDA_ARCHITECTURES     |  Target CUDA architecture(s) (standard CMake)   | native      | See below       |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_FASTMATH          |  Enable CUDA fastmath library                   | YES         | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_BACKTRACE         |  Host function symbol names (e.g. cuda-memcheck)| Auto        | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_COMPILATION_TIMER |  CSV table with time for each compilation phase | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_DEBUG             |  Device debug information (optimizations: off)  | YES: Debug  | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_ERROR_CAPTURE_THIS|  Error if a CUDA lambda captures a class' this  | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_ERROR_CROSS       |  Error if a host function is called from a host | NO          | YES, NO         |
   | _EXECUTION_SPACE_CALL        |  device function                                |             |                 |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_KEEP_FILES        |  Keep intermediate files (folder: nvcc_tmp)     | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_OBJDIR_AS_TEMPDIR |  Place intermediate files in object file folder | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_LTO               |  Enable CUDA device link-time optimization      | NO          | YES, NO         |
   |                              |  (requires AMReX_GPU_RDC)                       |             |                 |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_MAXREGCOUNT       |  Limits the number of CUDA registers available  | 255         | User-defined    |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_GPU_MIN_BLOCKS         |  Min resident blocks per SM (see above)         | None        | User-defined    |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_PTX_VERBOSE       |  Verbose code generation statistics in ptxas    | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_SHOW_CODELINES    |  Source information in PTX (optimizations: on)  | NO          | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_SHOW_LINENUMBERS  |  Line-number information (optimizations: on)    | YES         | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
   | AMReX_CUDA_WARN_CAPTURE_THIS |  Warn if a CUDA lambda captures a class' this   | YES         | YES, NO         |
   +------------------------------+-------------------------------------------------+-------------+-----------------+
.. raw:: latex

   \end{center}


The target architecture(s) to build for are selected via the standard CMake option
``-DCMAKE_CUDA_ARCHITECTURES=<arch>`` (or the ``CUDAARCHS`` environment variable), where
``<arch>`` is one or more `CUDA compute capabilities <https://developer.nvidia.com/cuda-gpus>`_
given as integers without the dot, e.g., ``80`` for compute capability 8.0. Multiple
architectures can be set as a semicolon-separated list, e.g.,
``-DCMAKE_CUDA_ARCHITECTURES="80;90"``. Building for multiple architectures generally
results in a larger library and longer build times. The special values ``native`` (the
default), ``all`` and ``all-major``, as well as the ``-real``/``-virtual`` and ``<NN>a``
suffixes documented for CMake's
`CUDA_ARCHITECTURES <https://cmake.org/cmake/help/latest/prop_tgt/CUDA_ARCHITECTURES.html>`__
target property, are supported, as is ``OFF`` for packagers who pass the architecture flags
themselves. Architectures below compute capability 6.0 are not supported by AMReX; they are
dropped with a message - including when they are part of what ``all`` or ``all-major`` stands
for - and configuration stops with an error if nothing is left.

.. highlight:: console

::

   cmake [options] -DAMReX_GPU_BACKEND=CUDA -DCMAKE_CUDA_ARCHITECTURES=80 /path/to/amrex/source


If no architecture is specified, AMReX defaults to ``native``, which builds for the GPU(s)
installed in the machine running CMake. If a GPU is visible at configuration time, CMake
resolves ``native`` right away and the resulting architecture is printed, used for the build
and exported to downstream projects. If no GPU is visible, configuration stops with an error:
``native`` is resolved when CMake runs, not when the code is compiled. On machines without a
visible GPU (e.g., HPC login nodes, CI runners or container builds) an explicit architecture
must therefore be provided, such as ``-DCMAKE_CUDA_ARCHITECTURES=80``. This includes
configuring on a login node and building on a GPU node.

.. note::

   The legacy ``-DAMReX_CUDA_ARCH`` option and the ``AMREX_CUDA_ARCH`` environment variable
   are deprecated but still honored (with a warning): they map to ``CMAKE_CUDA_ARCHITECTURES``
   and the standard ``CUDAARCHS`` environment variable, respectively, and keep their historical
   precedence over them. The exception is ``-DCMAKE_CUDA_ARCHITECTURES=...`` passed on the
   ``cmake`` command line, which wins over the deprecated hints. Please migrate to the standard
   CMake variables. Note that ``AMREX_CUDA_ARCH`` is unaffected in GNU Make builds, where it
   remains the way to select architectures.

   The architectures are selected again on every configure step, so a hint that is still in
   place - an exported ``AMREX_CUDA_ARCH``, for instance - can change what an earlier step
   chose. AMReX warns when that happens; pass ``-DCMAKE_CUDA_ARCHITECTURES=...`` to pin the
   choice for a build directory.

   Their historical values are translated for convenience: ``Auto`` becomes ``native``,
   ``All`` and ``Common`` become ``all`` and ``all-major``, generation names such as
   ``Volta``, ``Turing``, ``Ampere`` or ``Hopper`` become the corresponding compute
   capability (``Blackwell`` becomes both ``100`` and ``120``, the two families it spans),
   dots are dropped (``8.0`` becomes ``80``) and a trailing ``+PTX`` is removed
   (the plain integer form of ``CMAKE_CUDA_ARCHITECTURES`` already embeds PTX). A
   whitespace-separated list is accepted as well, as in GNU Make builds (``"70 80"``), and a
   hint that is set but empty or blank counts as not set at all. None of these legacy spellings are
   accepted by ``CMAKE_CUDA_ARCHITECTURES`` itself, so use the values documented above when
   you migrate.

Setting ``-DAMReX_CUDA_LTO=ON`` enables CUDA device link-time optimization. This requires
relocatable device code, so it is an error to combine it with ``-DAMReX_GPU_RDC=OFF``.
Device LTO is currently available only with the NVIDIA ``nvcc`` compiler; with a Clang
``-x cuda`` compiler it is gracefully disabled with a warning. It only applies to device
code: host code generation is unchanged. It also applies to the AMReX-dependent targets
of the AMReX build itself (tests, tutorials and tools), and downstream targets that are
set up with ``setup_target_for_cuda_compilation`` take part in it as well: most AMReX
device code is instantiated in the translation units of the calling code, so a target
compiled straight to SASS would only get nvlink's *partial* LTO. Because it is applied per architecture, device LTO
also needs the architectures to be known at configure time: ``all`` and ``all-major`` are
always expanded when it is on, and ``CMAKE_CUDA_ARCHITECTURES=OFF`` is an error rather than a
build that quietly comes out without device LTO. (An unresolved ``native`` is already an
error regardless of this option, see above.)

**Note that AMReX supports NVIDIA GPU architectures with compute capability 6.0 or higher and
CUDA Toolkit version 12.2 or higher.**

**Environment hints.** Compiler and architecture selection can also be driven through the
standard CMake and compiler environment variables. These are especially handy on HPC systems and in CI,
where they are typically exported in a job or module script before invoking ``cmake``.
Example on a Cray/HPE machine:

.. code-block:: bash

   # For Cray/HPE machines: necessary to use CUDA-Aware MPI and run a job
   # Note: also sometimes already set by a loaded module.
   export CRAY_ACCEL_TARGET=nvidia80

   # overwrite the "native" default to optimize CUDA compilation for A100
   export CUDAARCHS=80

   # optimize CPU (host) microarchitecture for AMD EPYC 3rd Gen (Milan/Zen3)
   export CXXFLAGS="-march=znver3"
   export CFLAGS="-march=znver3"

   # CMake compiler selection
   export CC=$(which gcc)       # or $(which cc) for Cray/HPE
   export CXX=$(which g++)      # or $(which CC) for Cray/HPE
   export FC=$(which gfortran)  # or $(which ftn) for Cray/HPE
   export CUDACXX=$(which nvcc)
   export CUDAHOSTCXX=${CXX}

In order to import the CUDA-enabled AMReX library into your CMake project, you need to include
the following code into the appropriate CMakeLists.txt file:

.. highlight:: console

::

   # Find CUDA-enabled AMReX installation
   find_package(AMReX REQUIRED CUDA)


If instead of using an external installation of AMReX you prefer to include AMReX as a subproject
in your CMake setup, simply enable the CUDA language before adding the AMReX source directory:

.. highlight:: console

::

   # Select the target architecture(s) before enabling the CUDA language,
   # otherwise CMake picks the compiler default for your own targets
   set(CMAKE_CUDA_ARCHITECTURES 80)

   # Enable CUDA in your CMake project
   enable_language(CUDA)

   # Include AMReX source directory ONLY AFTER enabling the CUDA language
   add_subdirectory(/path/to/amrex/source/dir)

.. note::

   Select the architectures yourself before ``enable_language(CUDA)``, as shown above. If you
   do not, your own CUDA targets are built for the CUDA compiler's default architecture when
   they are created before ``add_subdirectory``, and for AMReX's selection when they are
   created after it.



To ensure consistency between CUDA-enabled AMReX and any CMake target that links against it,
we provide the helper function ``setup_target_for_cuda_compilation()``:


.. highlight:: console

::

   # Set all sources for my_target
   target_sources(my_target source1 source2 source3 ...)

   # Setup my_target to be compiled with CUDA and be linked against CUDA-enabled AMReX
   # MUST be done AFTER all sources have been assigned to my_target
   setup_target_for_cuda_compilation(my_target)

   # Link against amrex
   target_link_libraries(my_target PUBLIC AMReX::amrex)



Enabling HIP Support
^^^^^^^^^^^^^^^^^^^^

To build AMReX with HIP support in CMake, add
``-DAMReX_GPU_BACKEND=HIP -DAMReX_AMD_ARCH=<target-arch> -DCMAKE_CXX_COMPILER=<your-hip-compiler>``
to the ``cmake`` invocation.
If you don't need Fortran features (``AMReX_FORTRAN=OFF``), it is recommended to use AMD's ``clang++`` as the HIP compiler.
(Please see these issues for reference in rocm/HIP <= 4.2.0
`[1] <https://github.com/ROCm-Developer-Tools/HIP/issues/2275>`__
`[2] <https://github.com/AMReX-Codes/amrex/pull/2031>`__.)

In AMReX CMake, the HIP compiler is treated as a special C++ compiler and therefore
the standard CMake variables used to customize the compilation process for C++,
for example ``CMAKE_CXX_FLAGS``, can be used for HIP as well.


Since CMake does not support autodetection of HIP compilers/target architectures
yet, ``CMAKE_CXX_COMPILER`` must be set to a valid HIP compiler, i.e. ``clang++`` or ``hipcc``,
and ``AMReX_AMD_ARCH`` to the target architecture you are building for.
Thus **AMReX_AMD_ARCH and CMAKE_CXX_COMPILER are required user inputs when AMReX_GPU_BACKEND=HIP**.
We also read the *environment variable* ``AMREX_AMD_ARCH`` (note: all caps), and the C++ compiler can be specified as usual, e.g., with ``export CXX=$(which clang++)``.
Below is an example configuration for HIP on Tulip:

.. highlight:: console

::

   cmake -S . -B build -DAMReX_GPU_BACKEND=HIP -DCMAKE_CXX_COMPILER=$(which clang++) -DAMReX_AMD_ARCH="gfx906;gfx908"  # [other options]
   cmake --build build -j 6


Enabling SYCL Support
^^^^^^^^^^^^^^^^^^^^^

To build AMReX with SYCL support in CMake, add
``-DAMReX_GPU_BACKEND=SYCL -DCMAKE_CXX_COMPILER=<your-sycl-compiler>``
to the ``cmake`` invocation.
For a full list of SYCL-specific configuration options,
check the :ref:`table <tab:cmakesyclvar>` below.


In AMReX CMake, the SYCL compiler is treated as a special C++ compiler and therefore
the standard CMake variables used to customize the compilation process for C++,
for example ``CMAKE_CXX_FLAGS``, can be used for SYCL as well.


Since CMake does not support autodetection of SYCL compilers yet,
``CMAKE_CXX_COMPILER`` must be set to a valid SYCL compiler, i.e., ``icpx``.
Thus **CMAKE_CXX_COMPILER is a required user-input when AMReX_GPU_BACKEND=SYCL**.
At this time, **the only supported SYCL compiler is icpx**.
Below is an example configuration for SYCL:

.. highlight:: console

::

   cmake -DAMReX_GPU_BACKEND=SYCL -DCMAKE_CXX_COMPILER=$(which icpx)  [other options] /path/to/amrex/source


.. raw:: latex

   \begin{center}

.. _tab:cmakesyclvar:

.. table:: AMReX SYCL-specific build options

   +-------------------------------+----------------------------------------------+-------------+------------------+
   | Variable Name                 | Description                                  | Default     | Possible values  |
   +===============================+==============================================+=============+==================+
   | AMReX_SYCL_AOT                | Enable SYCL ahead-of-time compilation        | NO          | YES, NO          |
   +-------------------------------+----------------------------------------------+-------------+------------------+
   | AMReX_SYCL_AOT_GRF_MODE       | Specify AOT register file mode               | Default     | Default, Large,  |
   |                               |                                              |             | AutoLarge        |
   +-------------------------------+----------------------------------------------+-------------+------------------+
   | AMREX_INTEL_ARCH              | Specify target if AOT is enabled             | None        | pvc, etc.        |
   +-------------------------------+----------------------------------------------+-------------+------------------+
   | AMReX_SYCL_SPLIT_KERNEL       | Enable SYCL kernel splitting                 | YES         | YES, NO          |
   +-------------------------------+----------------------------------------------+-------------+------------------+
   | AMReX_SYCL_ONEDPL             | Enable SYCL's oneDPL algorithms              | NO          | YES, NO          |
   +-------------------------------+----------------------------------------------+-------------+------------------+
   | AMReX_SYCL_SUB_GROUP_SIZE     | Specify subgroup size                        | 32          | 64, 32, 16       |
   +-------------------------------+----------------------------------------------+-------------+------------------+
   | AMReX_PARALLEL_LINK_JOBS      | Specify number of parallel link jobs         | 1           | positive integer |
   +-------------------------------+----------------------------------------------+-------------+------------------+
.. raw:: latex

   \end{center}



.. ===================================================================

.. _sec:gpu:namespace:

Gpu Namespace and Macros
========================

Most GPU related classes and functions are in ``namespace Gpu``,
which is inside ``namespace amrex``. For example, the GPU configuration
class ``Device`` can be referenced to at ``amrex::Gpu::Device``.

For portability, AMReX defines some macros for CUDA/HIP function qualifiers
and they should be preferred to allow execution when ``USE_CUDA=FALSE`` and
``USE_HIP=FALSE``.
These include:

.. highlight:: c++

::

   #define AMREX_GPU_HOST        __host__
   #define AMREX_GPU_DEVICE      __device__
   #define AMREX_GPU_GLOBAL      __global__
   #define AMREX_GPU_HOST_DEVICE __host__ __device__

Note that when AMReX is not built with ``CUDA/HIP/SYCL``,
these macros expand to empty space.

When AMReX is compiled with ``USE_CUDA=TRUE``, ``USE_HIP=TRUE``,
``USE_SYCL=TRUE``, or ``USE_ACC=TRUE``  the preprocessor
macros ``AMREX_USE_CUDA``, ``AMREX_USE_HIP``, ``AMREX_USE_SYCL``,
or ``AMREX_USE_ACC`` respectively are defined for
conditional programming, as well as ``AMREX_USE_GPU``.
This ``AMREX_USE_GPU`` definition can be used in application code
if different functionality should be used when AMReX is built with
GPU support.
When AMReX is compiled with ``USE_OMP_OFFLOAD=TRUE``,
``AMREX_USE_OMP_OFFLOAD`` is defined.

The macros ``AMREX_IF_ON_DEVICE((code_for_device))`` and
``AMREX_IF_ON_HOST((code_for_host))`` should be used when a
``__host__ __device__`` function requires separate code for the
CPU and GPU implementations.

.. ===================================================================

.. _sec:gpu:memory:

Memory Allocation
=================

To provide portability and improve memory allocation performance,
AMReX provides a number of memory pools.  When compiled without
GPU support, all :cpp:`Arena`\ s use standard :cpp:`new` and :cpp:`delete`
operators. With GPU support, the :cpp:`Arena`\ s each allocate with a
specific type of GPU memory:

.. raw:: latex

    \begin{center}

.. _tab:gpu:arena:

.. table:: Memory Arenas

    +---------------------+---------------------------------------------------+
    | Arena               |        Memory Type                                |
    +=====================+===================================================+
    | The_Arena()         |  managed or device memory                         |
    +---------------------+---------------------------------------------------+
    | The_Device_Arena()  |  device memory, could be an alias to The_Arena()  |
    +---------------------+---------------------------------------------------+
    | The_Managed_Arena() |  managed memory, could be an alias to The_Arena() |
    +---------------------+---------------------------------------------------+
    | The_Pinned_Arena()  |  pinned memory                                    |
    +---------------------+---------------------------------------------------+

.. raw:: latex

    \end{center}

The Arena object returned by these calls provides access
to two functions:

.. highlight:: c++

::

   void* alloc (std::size_t sz);
   void free (void* p);

:cpp:`The_Arena()` is used for memory allocation of data in
:cpp:`BaseFab`.  By default, it allocates device memory.  This can be changed with
a boolean runtime parameter ``amrex.the_arena_is_managed=1``.
When managed memory is enabled, the data in a :cpp:`MultiFab` is placed in
device memory by default and is accessible from both CPU host and GPU device.
This allows application codes to develop their GPU capability
gradually. The behavior of :cpp:`The_Managed_Arena()` likewise depends on the
``amrex.the_arena_is_managed`` parameter. If ``amrex.the_arena_is_managed=0``,
:cpp:`The_Managed_Arena()` is a separate pool of managed memory. If
``amrex.the_arena_is_managed=1``, :cpp:`The_Managed_Arena()` is simply aliased
to :cpp:`The_Arena()` to reduce memory fragmentation.

In :cpp:`amrex::Initialize`, a large amount of GPU device memory is
allocated and is kept in :cpp:`The_Arena()`.  The default is 3/4 of the
total device memory divided by the number of MPI processes sharing the
device.  On integrated GPUs (e.g., AMD MI300A) that share memory with the
host, the default is 3/8 instead, leaving memory for the host.  SYCL
devices are not detected as integrated.  The size can be changed with a
:cpp:`ParmParse` parameter,
``amrex.the_arena_init_size``, in the unit of bytes.  Note that only the
processes in the communicator passed to :cpp:`amrex::Initialize` are
counted.  In MPMD runs, or when an application splits the communicator and
initializes AMReX on each part, processes from different communicators may
share a device.  In that case, the default oversubscribes the device, and
the size should be set explicitly.  The default
can also be changed with an environment variable
``AMREX_THE_ARENA_INIT_SIZE=X``, where ``X`` is the number of bytes. When
both the :cpp:`ParmParse` parameter and the environment variable are
present, the former will override the latter. In both cases, the number
string could have optional single quotes ``'`` as separators (e.g.,
``10'000'000'000``). It may also use floating-point notation (``2.5e10``),
as long as converting it does not introduce any loss of precision.

The default initial size for other arenas is 8388608 (i.e., 8 MB).  For
:cpp:`The_Managed_Arena()` and :cpp:`The_Device_Arena()`, it can be changed
with ``amrex.the_managed_arena_init_size`` and
``amrex.the_device_arena_init_size``, respectively, if they are not an alias
to :cpp:`The_Arena()`.  For :cpp:`The_Pinned_Arena()`, it can be changed
with ``amrex.the_pinned_arena_init_size``.  The user can also specify a
release threshold for these arenas.  If the memory usage in an arena is
below the threshold, the arena will keep the memory for later reuse,
otherwise it will try to release memory back to the system if it is not
being used.  By default, the release threshold for :cpp:`The_Arena()` is set
to be a huge number that prevents the memory being released automatically,
and it can be changed with a parameter,
``amrex.the_arena_release_threshold``.  For :cpp:`The_Pinned_Arena()`, the
default release threshold is the size of the total device memory, and the
runtime parameter is ``amrex.the_pinned_arena_release_threshold``.  If it is
a separate arena, the behavior of :cpp:`The_Device_Area()` or
:cpp:`The_Managed_Arena()` can be changed with
``amrex.the_device_arena_release_threshold`` or
``amrex.the_managed_arena_release_threshold``.  Note that the units for all
the parameter discussed above are bytes.  All these arenas also have a
member function :cpp:`freeUnused()` that can be used to manually release
unused memory back to the system.

If an arena runs out of memory, it throws :cpp:`amrex::OutOfMemoryError`,
which is derived from :cpp:`std::bad_alloc`, and its :cpp:`what()` describes
the request and the current memory usage.  An uncaught exception terminates the
run.

If you want to print out the current memory usage
of the Arenas, you can call :cpp:`amrex::Arena::PrintUsage()`.
When AMReX is built with SUNDIALS turned on, :cpp:`amrex::sundials::The_SUNMemory_Helper()`
can be provided to SUNDIALS data structures so that they use the appropriate
Arena object when allocating memory. For example, it can be provided to the
SUNDIALS CUDA vector:

.. highlight:: c++

::

  N_Vector x = N_VNewWithMemHelp_Cuda(size, use_managed_memory, *The_SUNMemory_Helper());


.. ===================================================================

.. _sec:gpu:classes:

GPU Safe Classes and Functions
==============================

AMReX GPU work takes place inside of MFIter and ParIter loops.
Therefore, there are two ways classes and functions have been modified
to interact with the GPU:

1. A number of functions used within these loops are labeled using
``AMREX_GPU_HOST_DEVICE`` and can be called on the device. This includes member
functions, such as :cpp:`IntVect::type()`, as well as non-member functions,
such as :cpp:`amrex::min` and :cpp:`amrex::max`. In specialized cases,
classes are labeled such that objects can be constructed and destroyed
on the device, and their functions can be called there, including ``IntVect``.

2. Functions that contain MFIter or ParIter loops have been rewritten
to contain device launches. For example, the :cpp:`FillBoundary`
function cannot be called from device code, but calling it from
CPU will launch GPU kernels if AMReX is compiled with GPU support.

Necessary and convenient AMReX functions and objects have been given a device
version and/or device access.

In this section, we discuss some examples of AMReX device classes and functions
that are important for programming GPUs.


GpuArray, Array1D, Array2D, and Array3D
---------------------------------------

:cpp:`GpuArray`, :cpp:`Array1D`, :cpp:`Array2D`, and :cpp:`Array3D` are trivial types
that work on both host and device. They can be used whenever a fixed size array
needs to be passed to the GPU or created on GPU.  A variety of
functions in AMReX return :cpp:`GpuArray` and they can be
lambda-captured to GPU code. For example,
:cpp:`GeometryData::CellSizeArray()`, :cpp:`GeometryData::InvCellSizeArray()`
and :cpp:`Box::length3d()` all return :cpp:`GpuArray`\s.

.. _sec:gpu:classes:asyncarray:


AsyncArray
----------

Where the :cpp:`GpuArray` is a statically-sized array designed to be
passed by value onto the device, :cpp:`AsyncArray` is a
dynamically-sized array container designed to work between the CPU and
GPU. :cpp:`AsyncArray` stores a CPU pointer and a GPU pointer and
coordinates the movement of an array of objects between the two.  It
can take initial values from the host and move them to the device.  It
can copy the data from device back to host.  It can also be used as
scratch space on device.

The destructor of :cpp:`AsyncArray` does not release the memory
immediately. The memory is held until the next time the GPU stream is
synchronized, so it continues to exist after the :cpp:`AsyncArray`
object goes out of scope while GPU kernels already launched in the
stream may still be using it. In case too much memory is being held,
the stream is synchronized automatically. The resulting
:cpp:`AsyncArray` class is "async-safe", meaning it can be safely used
in asynchronous code regions that contain both CPU work and GPU
launches, including :cpp:`MFIter` loops.

:cpp:`AsyncArray` is also portable. When AMReX is compiled without
GPU support, the object only stores and handles the CPU version of
the data.

An example using :cpp:`AsyncArray` is given below,

.. highlight:: c++

::

    Real h_s = 0.0;
    AsyncArray<Real> aa_s(&h_s, 1);  // Build AsyncArray of size 1
    Real* d_s = aa_s.data();         // Get associated device pointer

    for (MFIter mfi(mf); mfi.isValid(); ++mfi)
    {
        Vector<Real> h_v = a_cpu_function();
        AsyncArray<Real> aa_v1(h_v.data(), h_v.size());
        Real* d_v1 = aa_v1.data();  // A device copy of the data

        std::size_t n = ...;
        AsyncArray<Real> aa_v2(n);  // Allocate temporary space on device
        Real* d_v2 = aa_v2.data();  // A device pointer to uninitialized data

        ... // gpu kernels using the data pointed by d_v1 and atomically
            // updating the data pointed by d_s.
            // d_v2 can be used as scratch space and for pass data
            // between kernels.

        // If needed, we can copy the data back to host using
        // AsyncArray::copyToHost(host_pointer, number_of_elements);

        // At the end of each loop the compiler inserts a call to the
        // destructor of aa_v* on cpu.  Objects aa_v* are deleted, but
        // their associated memory pointed by d_v* is not deleted
        // immediately until the gpu kernels in this loop finish.
    }

    aa_s.copyToHost(&h_s, 1); // Copy the value back to host

Gpu Vectors
-----------

AMReX also provides a number of dynamic vectors for use with GPU kernels.
These are configured to use the different AMReX memory Arenas, as
summarized below. By using the memory Arenas, we can avoid expensive
allocations and deallocations when (for example) resizing vectors.

.. raw:: latex

    \begin{center}

.. _tab:gpu:gpuvectors:

.. table:: Memory Arenas Associated with each Gpu Vector

    +----------------+----------------------+
    | Vector         | Arena                |
    +================+======================+
    | DeviceVector   | The_Arena()          |
    +----------------+----------------------+
    | HostVector     | The_Pinned_Arena()   |
    +----------------+----------------------+
    | ManagedVector  | The_Managed_Arena()  |
    +----------------+----------------------+

.. raw:: latex

    \end{center}

These classes behave almost identically to an
:cpp:`amrex::Vector`, (see :ref:`sec:basics:vecandarr`), except that they
can only hold "plain-old-data" objects (e.g. Reals, integers, amrex Particles,
etc... ). If you want a resizable vector that doesn't use a memory Arena,
simply use :cpp:`amrex::Vector`.

Note that, even if the data in the vector is managed and available on GPUs,
the member functions of e.g. :cpp:`Gpu::ManagedVector` are not.
To use the data on the GPU, it is necessary to pass the underlying data pointer
in to the GPU kernels. The managed data pointer can be accessed using the :cpp:`data()`
member function.

Be aware: resizing of dynamically allocated memory on the GPU is unsupported.
All resizing of the vector should be done on the CPU, in a manner that avoids
race conditions with concurrent GPU kernels.

Also note: :cpp:`Gpu::ManagedVector` is not async-safe.  It cannot be safely
constructed inside of an MFIter loop with GPU kernels and great care should
be used when accessing :cpp:`Gpu::ManagedVector` data on GPUs to avoid race
conditions.

.. _sec:gpu:sort:

Sorting
-------

``AMReX_Sort.H`` provides sorting functions that run on the GPU when AMReX
is built with GPU support and on the CPU otherwise.
:cpp:`Gpu::sort` sorts an array in place, and :cpp:`Gpu::sort_by_key` sorts
an array of keys and reorders an array of values in the same way.
:cpp:`Gpu::segmented_sort` and :cpp:`Gpu::segmented_sort_by_key` do the
same for each segment of an array independently, where segment ``s`` is
``[offsets[s], offsets[s+1])``. Each function takes either a pair of
pointers or a :cpp:`PODVector` such as :cpp:`Gpu::DeviceVector`, and an
optional comparison function such as :cpp:`std::greater<T>` or a lambda
marked ``AMREX_GPU_HOST_DEVICE``. The default is ascending order. For
example, the following sorts the particle indices of each cell by
decreasing weight.

.. highlight:: c++

::

    #include <AMReX_Sort.H>

    // w and idx hold np entries grouped by cell; cell_offsets has ncells+1
    // entries, with cell_offsets[0] = 0 and cell_offsets[ncells] = np.
    Gpu::DeviceVector<ParticleReal> w;
    Gpu::DeviceVector<int> idx;
    Gpu::DeviceVector<int> cell_offsets;
    // ...
    Gpu::segmented_sort_by_key(w, idx, cell_offsets, std::greater<ParticleReal>{});

The data must be in memory accessible on the device. The functions return
after the sort is complete. The sorts are stable: elements with equal keys
keep their relative order. With GPU support, at most ``INT_MAX`` items can be sorted in one
call.

.. _sec:gpu:buffer_managed_tracked:

Gpu::Buffer, Gpu::ManagedVector, and Gpu::TrackedVector
-------------------------------------------------------

:cpp:`Gpu::Buffer` (``AMReX_GpuBuffer.H``) and :cpp:`Gpu::TrackedVector`
(``AMReX_TrackedVector.H``) pair a host allocation with a device mirror.

:cpp:`Gpu::Buffer` uses :cpp:`Gpu::PinnedVector` on the host and
``copyToDeviceAsync()`` / ``copyToHost()`` for transfers.  Use it for
**frequent, performance-oriented** async copies during a normal GPU run.

:cpp:`Gpu::ManagedVector` is the arena-backed unified-memory vector introduced
under **Gpu Vectors** above (``The_Managed_Arena()``).  Like :cpp:`Gpu::Buffer`
it can only be used while AMReX is initialized / a GPU device context exists.

:cpp:`Gpu::TrackedVector` exposes a host ``std::vector`` via ``host()`` /
``host_const()`` and a device :cpp:`Gpu::NonManagedDeviceVector` via
``device()`` / ``device_const()`` (GPU builds only).  Every accessor **automatically
synchronizes** the other side when needed: if the host was modified and you
call ``device()`` or ``device_const()``, a synchronous host-to-device copy
runs first (and vice versa).  Writable accessors (``host()``, ``device()``)
additionally mark the returned side as dirty so that the next access to the
opposite side triggers a copy back.  Read-only accessors
(``host_const()``, ``device_const()``) leave the status as ``up_to_date``
after syncing.  You may populate the host **before**
:cpp:`amrex::Initialize()`. Device memory is only valid while AMReX is
initialized.  On :cpp:`amrex::Finalize()`, AMReX clears device storage via
``release_gpu()`` and leaves the host copy for reuse, which supports
**Python / pyAMReX** and other workflows that cross multiple AMReX
initialize/finalize cycles.  Use read-only ``host_const()`` /
``device_const()`` when you are not writing, so the object does not flip to a
dirty state unnecessarily.

.. _tab:gpu:buffer_managed_tracked:

.. list-table::
   :widths: 12 28 28 28
   :header-rows: 1

   * -
     - :cpp:`Gpu::Buffer`
     - :cpp:`Gpu::ManagedVector`
     - :cpp:`Gpu::TrackedVector`
   * - **Lifetime**
     - Only between ``amrex::Initialize/Finalize()``
     - Only between ``amrex::Initialize/Finalize()``
     - Anytime and cross-session, GPU part only between ``amrex::Initialize/Finalize()``
   * - **Usage**
     - ``operator[]`` etc., explicit ``copyToDeviceAsync`` /
       ``copyToHost``
     - Single ``data()`` like :cpp:`amrex::Vector`
     - Separate ``host()`` / ``device()`` (and ``*_const``)
   * - **Synchronization**
     - explicit
     - implicit
     - automatic on access, tracks status
   * - **Performance**
     - Best: pinned host enables asynchronous transfers
     - Implicit memory migration can add latency
     - Synchronous copy adds latency
   * - **Best for**
     - hot copy loops inside a run
     - maximum simplicity
     - interactive and cross-AMReX session usage, e.g., in pyAMReX for user inputs that do not change often


A minimal :cpp:`Gpu::Buffer` pattern (host fill, async upload, kernel pointer):

.. highlight:: c++

::

    amrex::Initialize(argc, argv);

    Gpu::Buffer<int> buf(n);
    for (int i = 0; i < n; ++i) { buf[i] = i; }

    int* dp = buf.copyToDeviceAsync();
    // launch kernels using dp, then optionally:
    buf.copyToHost();

:cpp:`Gpu::ManagedVector` example (unified memory, accessible from both host and device):

.. highlight:: c++

::

    amrex::Initialize(argc, argv);

    Gpu::ManagedVector<int> mv(n);
    for (int i = 0; i < n; ++i) { mv[i] = i; }

    int* dp = mv.data();
    amrex::ParallelFor(n, [=] AMREX_GPU_DEVICE (int i) {
        dp[i] *= 2;  // access on device
    });

    Gpu::streamSynchronize();
    // mv[i] now accessible on host with updated values

:cpp:`Gpu::TrackedVector` example:
On GPU builds, you can create this type at any time, even before ``amrex::Initialize()``.
``amrex::Finalize()`` releases device storage for the vector but
keeps the host ``std::vector``, so a later ``Initialize()`` session
can access ``device_const()`` or ``device()`` and the host data is
automatically copied to the device.

.. highlight:: c++

::

    // Host data before AMReX init; GPU available after Initialize().
    amrex::Gpu::TrackedVector<int> cross_session;
    cross_session.host() = {7, 8, 9};

    // ... a lot of other interactive user code, e.g., to set up
    // complex input data, optimization libraries or ML frameworks
    // in multi-simulation workflows ...

    amrex::Initialize(argc, argv);
    {
        // device access auto-syncs host data to device.
        int const* dp = cross_session.device_const().data();
        // use dp in kernels ...
    }
    amrex::Finalize();

    // cross_session.device() is not available now and will throw,
    // but you can keep using cross_session.host() / .host_const()

    amrex::Initialize(argc, argv);
    {
        // Device buffer is re-created automatically on access.
        int const* dp = cross_session.device_const().data();
        // kernels may read via device_const().data()
        // or write via device().data()
    }
    amrex::Finalize();

Optional: Call ``release_gpu()`` when you need to free device memory while
keeping the host ``std::vector`` for later (unless already released,
``amrex::Finalize()`` clears device storage registered for the object).

Generally, after device kernels, call :cpp:`Gpu::streamSynchronize()`
(or equivalent ordering) before relying on host data, as for any other device work.

MultiFab Reductions
-------------------

AMReX provides functions for performing standard reduction operations on
:cpp:`MultiFabs`, including :cpp:`MultiFab::sum` and :cpp:`MultiFab::max`.
When AMReX is built with GPU support, these functions automatically implement the
corresponding reductions on GPUs in an efficient manner.

Function template :cpp:`ParReduce` can be used to implement user-defined
reduction functions over :cpp:`MultiFab`\ s.  For example, the following
function computes the sum of total kinetic energy using the data in a
:cpp:`MultiFab` storing the mass and momentum density.

.. highlight:: c++

::

    Real compute_ek (MultiFab const& mf)
    {
        auto const& ma = mf.const_arrays();
        return ParReduce(TypeList<ReduceOpSum>{}, TypeList<Real>{},
                         mf, IntVect(0), // zero ghost cells
               [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                   noexcept -> GpuTuple<Real>
               {
                   Array4<Real const> const& a = ma[box_no];
                   Real rho = a(i,j,k,0);
                   Real rhovx = a(i,j,k,1);
                   Real rhovy = a(i,j,k,2);
                   Real rhovz = a(i,j,k,3);
                   Real ek = (rhovx*rhovx+rhovy*rhovy+rhovz*rhovz)/(2.*rho);
                   return { ek };
               });
    }

As another example, the following function computes the max- and 1-norm of a
:cpp:`MultiFab` in the masked region specified by an :cpp:`iMultiFab`.

.. highlight:: c++

::

    GpuTuple<Real,Real> compute_norms (MultiFab const& mf,
                                       iMultiFab const& mask)
    {
        auto const& data_ma = mf.const_arrays();
        auto const& mask_ma = mask.const_arrays();
        return ParReduce(TypeList<ReduceOpMax,ReduceOpSum>{},
                         TypeList<Real,Real>{},
                         mf, IntVect(0), // zero ghost cells
               [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k)
                   noexcept -> GpuTuple<Real,Real>
               {
                   if (mask_ma[box_no](i,j,k)) {
                       Real a = std::abs(data_ma[box_no](i,j,k));
                       return { a, a };
                   } else {
                       return { 0., 0. };
                   }
               });
    }

It should be noted that the reduction result of :cpp:`ParReduce` is local
and it is the user's responsibility if MPI communication is needed.

If a process has no data to reduce (e.g., it owns no boxes), its local result
is a special value: the largest value of the data type (e.g., about
:cpp:`1.8e308` for :cpp:`double`) for :cpp:`ReduceOpMin`, and the lowest value
(about :cpp:`-1.8e308`) for :cpp:`ReduceOpMax`.  This is harmless if you then
take the minimum or maximum over all processes, but be careful when using the
local result directly.

:cpp:`ParReduce` with a number of components reduces over the components as
well.  To get a separate result for each component, use
:cpp:`ParReducePerComp`, which takes the same arguments and returns a
:cpp:`Vector` with one result per component.  :cpp:`ParReducePerBoxComp`
returns one result per local box and component, stored at index
``box_no*ncomp+n``.  For example, the following function computes the
minimum and maximum of every component of a :cpp:`MultiFab`.

.. highlight:: c++

::

    Vector<GpuTuple<Real,Real>> compute_minmax (MultiFab const& mf)
    {
        auto const& ma = mf.const_arrays();
        return ParReducePerComp(TypeList<ReduceOpMin,ReduceOpMax>{},
                                TypeList<Real,Real>{},
                                mf, IntVect(0), mf.nComp(),
               [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k, int n)
                   noexcept -> GpuTuple<Real,Real>
               {
                   Real a = ma[box_no](i,j,k,n);
                   return { a, a };
               });
    }

Like :cpp:`ParReduce`, these functions return local results.

Box, IntVect and IndexType
--------------------------

In AMReX, :cpp:`Box`, :cpp:`IntVect` and :cpp:`IndexType`
are classes for representing indices.  These classes and most of
their member functions, including constructors and destructors,
have both host and device versions.  They can be used freely
in device code.


Geometry
--------

AMReX's :cpp:`Geometry` class is not a GPU safe class.  However, we often need
to use geometric information such as cell size and physical coordinates
in GPU kernels.  We can use the following member functions and pass
the returned values to GPU kernels:

.. highlight:: c++

::

    GpuArray<Real,AMREX_SPACEDIM> ProbLoArray () const noexcept;
    GpuArray<Real,AMREX_SPACEDIM> ProbHiArray () const noexcept;
    GpuArray<int,AMREX_SPACEDIM> isPeriodicArray () const noexcept;
    GpuArray<Real,AMREX_SPACEDIM> CellSizeArray () const noexcept;
    GpuArray<Real,AMREX_SPACEDIM> InvCellSizeArray () const noexcept;

Alternatively, we can copy the data into a GPU safe class that can be
passed by value to GPU kernels. This class is called
:cpp:`GeometryData`, which is created by calling
:cpp:`Geometry::data()`.  The accessor functions of
:cpp:`GeometryData` are identical to :cpp:`Geometry`.

.. _sec:gpu:classes:basefab:

BaseFab, FArrayBox, IArrayBox
-----------------------------

:cpp:`BaseFab<T>`, :cpp:`IArrayBox` and :cpp:`FArrayBox` have some GPU
support.  They cannot be constructed in device code unless they are
constructed as an alias to :cpp:`Array4`.  Many of their member
functions can be used in device code as long as they have been
constructed in device memory. Some of the device member functions
include :cpp:`array`, :cpp:`dataPtr`, :cpp:`box`, :cpp:`nComp`, and
:cpp:`setVal`.

All :cpp:`BaseFab<T>` objects in :cpp:`FabArray<FAB>` are allocated in
CPU memory, including :cpp:`IArrayBox` and :cpp:`FArrayBox`, which are
derived from :cpp:`BaseFab`, and the array data contained are
allocated in either device or managed memory.  We cannot pass a :cpp:`BaseFab` object by
value because they do not have copy constructor.  However, we can make
an :cpp:`Array4` using member function :cpp:`BaseFab::array()`, and pass it
by value to GPU kernels. In GPU device code, we can use :cpp:`Array4`
or, if necessary, we can make an alias :cpp:`BaseFab` from an
:cpp:`Array4`.  For example,

.. highlight:: c++

::

    AMREX_GPU_HOST_DEVICE void g (FArrayBox& fab) { ... }

    AMREX_GPU_HOST_DEVICE void f (Box const& bx, Array4<Real> const& a)
    {
      FArrayBox fab(a,bx.ixType());
      g(fab);
    }

.. _sec:gpu:classes:elixir:

Elixir
------

We often have temporary :cpp:`FArrayBox`\ es in :cpp:`MFIter` loops.
These objects go out of scope at the end of each iteration.  Because
of the asynchronous nature of GPU kernel execution, their destructors
might get called before their data are used on GPU.  :cpp:`Elixir` can
be used to extend the life of the data.  For example,

.. highlight:: c++

::

    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      FArrayBox tmp_fab(bx, numcomps);
      Elixir tmp_eli = tmp_fab.elixir();
      Array4<Real> const& tmp_arr = tmp_fab.array();

      // GPU kernels using the temporary
    }

Without :cpp:`Elixir`, the code above will likely cause memory errors
because the temporary :cpp:`FArrayBox` is deleted on cpu before the
gpu kernels use its memory.  With :cpp:`Elixir`, the ownership of the
memory is transferred to :cpp:`Elixir` that is guaranteed to be
async-safe.

Async Arena
-----------

Using a stream-ordered allocator, the temporary memory
allocation and deallocation issue discussed above can be solved.
Instead of using :cpp:`Elixir`, we can write code like below,

.. highlight:: c++

::

    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      FArrayBox tmp_fab(bx, numcomps, The_Async_Arena());
      Array4<Real> const& tmp_arr = tmp_fab.array();

      // GPU kernels using the temporary
    }

The freed memory is held in a buffer until the next time the GPU stream is synchronized.
In case too much memory is in this buffer, the stream is synchronized automatically.
This is now the recommended way because it's usually more efficient than
:cpp:`Elixir`. Note that the code above works on all platforms.

.. _sec:gpu:launch:

Kernel Launch
=============

In this section, how to offload work to the GPU will be demonstrated.
AMReX supports offloading work with CUDA, HIP, SYCL, OpenACC, or OpenMP.

When using CUDA, HIP, or SYCL, AMReX provides users with portable C++ function calls or
C++ macros that launch a user-defined lambda function.  When compiled without CUDA/HIP/SYCL,
the lambda function is ran on the CPU. When compiled with CUDA/HIP/SYCL, the launch function
prepares and launches the lambda function on the GPU. The preparation includes
calculating the appropriate number of blocks and threads, selecting the CUDA stream or HIP stream
or SYCL queue, and defining the appropriate work chunk for each GPU thread.

When using OpenACC or OpenMP offloading pragmas, the users add the appropriate
pragmas to their work loops and functions to offload to the GPU.  These work
in conjunction with AMReX's internal CUDA-based memory management, described
earlier, to ensure the required data is available on the GPU when the offloaded
function is executed.

The available launch schema are presented here in three categories: launching
nested loops over Boxes or 1D arrays, launching generic work and launching using
OpenACC or  OpenMP pragmas. Examples of launching nested loops with
:cpp:`ParallelFor` can be found in the `Base`_ tutorials, e.g., `MultiFab`_ and
`GpuContainers`_.
Users should also refer to Chapter :ref:`Chap:Basics` as needed for information about basic
AMReX classes.

.. _`Base`: https://amrex-codes.github.io/amrex/tutorials_html/Base.html

.. _`MultiFab`: https://amrex-codes.github.io/amrex/tutorials_html/Base.html#base-multifab

.. _`GpuContainers`: https://amrex-codes.github.io/amrex/tutorials_html/Base.html#base-gpucontainers


AMReX also recommends writing primary floating point operation kernels
in C++ using AMReX's :cpp:`Array4` object syntax.  It provides a
multi-dimensional array syntax, similar in appearance to Fortran,
while maintaining performance.  The details can be found in
:ref:`Array4 <sec:basics:array4>` and :ref:`C++ Kernel
<sec:basics:cppkernel>`.

.. Overview table???

.. _sec:gpu:for:

Launching C++ nested loops
--------------------------

The most common AMReX work construct is a set of nested loops over
the cells in a box. AMReX provides C++ functions and macro equivalents to port nested
loops efficiently onto the GPU.  There are 3 different nested loop GPU
launches: a 4D launch for work over a box and a number of components, a 3D
launch for work over a box and a 1D launch for work over a number of arbitrary elements.
Each of these launches provides a performance portable set of nested loops for
both CPU and GPU applications.

These loop launches should only be used when each iteration of the
nested loop is independent of other iterations.  Therefore, these
launches have been marked with ``AMREX_PRAGMA_SIMD`` when using the
CPU and they should only be used for ``simd``-capable nested loops.
Calculations that cannot vectorize should be rewritten wherever
possible to allow efficient utilization of GPU hardware.

For loops whose iterations are *not* independent, AMReX provides
:cpp:`amrex::For`.  It supports the same set of signatures as
:cpp:`amrex::ParallelFor` (including the variants taking a
:cpp:`TypeList` of :cpp:`CompileTimeOptions`) and generates identical
code on GPU, but omits ``AMREX_PRAGMA_SIMD`` on CPU.  A common case
requiring :cpp:`amrex::For` is scatter-style accumulation with
:cpp:`Gpu::Atomic` operations: on the host these compile to plain
(non-atomic) updates, so different iterations may update the same
memory location.  Using :cpp:`amrex::ParallelFor` for such a loop
licenses the compiler to vectorize it anyway, which can silently drop
updates from vector lanes that touch the same address.

However, it is important for applications to use these launches whenever appropriate
because they contain optimizations for both CPU and GPU variations of nested
loops.  For example, on the GPU the spatial coordinate loops are reduced to a single
loop and the component loop is moved to these innermost loops.  AMReX's launch functions
apply the appropriate optimizations for compiling both with and without GPU support
in a compact and readable format.

.. _sec:gpu:compile-time-options:

Compile-time options for ParallelFor
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When a kernel has a small set of runtime choices, :cpp:`amrex::ParallelFor`
can generate a specialized kernel for each choice using
:cpp:`amrex::CompileTimeOptions`. The runtime value selects which specialization
to launch. Inside the lambda, the selected option is a compile-time constant,
so :cpp:`if constexpr` can discard branches that do not apply to that
specialization. This interface works on both CPUs and GPUs.

For example, the following code either assigns or adds to component zero of a
:cpp:`MultiFab` named :cpp:`mf`:

.. code-block:: c++

    #include <AMReX_GpuLaunch.H>
    #include <AMReX_MFIter.H>
    #include <AMReX_MultiFab.H>

    enum Update : int { Assign = 0, Add = 1 };
    int update = Add; // May instead be selected from runtime input.

    for (amrex::MFIter mfi(mf, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        auto const& box = mfi.tilebox();
        auto const arr = mf.array(mfi);

        amrex::ParallelFor(
            amrex::TypeList<amrex::CompileTimeOptions<Assign, Add>>{},
            {update}, box,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, auto option)
            {
                // Reference the captured array before the constexpr branches.
                auto const& a = arr;
                if constexpr (option.value == Assign) {
                    a(i,j,k,0) = 1.0;
                } else {
                    a(i,j,k,0) += 1.0;
                }
            });
    }

The :cpp:`TypeList` contains one :cpp:`CompileTimeOptions` set for each
runtime parameter. Each set lists the allowed :cpp:`int` values; every runtime
value must belong to its corresponding set. The next argument supplies the
runtime values in the same order. After the usual loop indices, the lambda
receives one :cpp:`auto` argument per option set, also in that order. Each
argument is a :cpp:`std::integral_constant<int, value>` whose :cpp:`.value`
can be used in a compile-time condition.

For multiple parameters, use, for example,
:cpp:`amrex::TypeList<amrex::CompileTimeOptions<0, 1>, amrex::CompileTimeOptions<0, 1, 2>>{}`
with runtime values :cpp:`{first_option, second_option}` and trailing lambda
arguments :cpp:`auto first, auto second`. All combinations are instantiated:
this example produces six specializations, but each call launches only the
matching one. Keep the option sets small, since their Cartesian product can
increase compilation time and executable size.

Compile-time options are supported for the 1D :cpp:`N`, :cpp:`Box`, and
:cpp:`Box` plus component-count overloads. For the component-count overload,
the option arguments follow the component index :cpp:`n`. The same interface
is available for :cpp:`amrex::For`, which omits the CPU SIMD pragma as described
above.

.. note::

    CUDA extended device lambdas have a restriction on first capturing a
    variable inside an :cpp:`if constexpr` branch. If NVCC reports a capture
    error, reference the captured variable before the branches, as shown with
    :cpp:`arr` above. Alternatively, use a regular :cpp:`if`; its condition is
    still known at compile time and can be optimized by the compiler.

Loop launch examples
^^^^^^^^^^^^^^^^^^^^

AMReX also provides a variation of the launch function that is implemented as a
C++ macro.  It behaves identically to the function, but hides the lambda function
from the user.  There are some subtle differences between the two implementations,
that will be discussed.  It is up to the user to select which version they would like
to use.  For simplicity, the function variation will be discussed throughout the rest of
this documentation, however all code snippets will also include the macro variation
for reference.

A 4D example of the launch function, :cpp:`amrex::ParallelFor`, is given here:

.. highlight:: c++

::

    int ncomp = mf.nComp();
    for (MFIter mfi(mf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& fab = mf.array(mfi);

        amrex::ParallelFor(bx, ncomp,
        [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
        {
            fab(i,j,k,n) += 1.;
        });

        /* MACRO VARIATION:
        /
        /   AMREX_PARALLEL_FOR_4D ( bx, ncomp, i, j, k, n,
        /   {
        /       fab(i,j,k,n) += 1.;
        /   });
        */
    }

This code works whether it is compiled for GPUs or CPUs. :cpp:`TilingIfNotGPU()`
returns ``false`` in the GPU case to turn off tiling and maximize the amount of
work given to the GPU in each launch. When tiling is off, :cpp:`tilebox()`
returns the :cpp:`validbox()`.  The :cpp:`BaseFab::array()` function returns a
lightweight :cpp:`Array4` object that defines access to the underlying :cpp:`FArrayBox`
data.  The :cpp:`Array4`\s are then captured by the C++ lambda functions defined in the
launch function.

``amrex::ParallelFor()`` expands into different variations of a quadruply-nested
:cpp:`for` loop depending on dimensionality and whether it is being implemented on CPU or GPU.
The best way to understand this function is to take a look at the 4D :cpp:`amrex::ParallelFor`
that is implemented when AMReX is compiled without GPU support, such as ``USE_CUDA=FALSE``.
A simplified version is reproduced here:

.. highlight:: c++

::

    void ParallelFor (Box const& box, int ncomp, /* LAMBDA FUNCTION */)
    {
        const Dim3 lo = amrex::lbound(box);
        const Dim3 hi = amrex::ubound(box);

        for (int n = 0; n < ncomp; ++n) {
            for (int z = lo.z; z <= hi.z; ++z) {
            for (int y = lo.y; y <= hi.y; ++y) {
            AMREX_PRAGMA_SIMD
            for (int x = lo.x; x <= hi.x; ++x) {
                /* LAUNCH LAMBDA FUNCTION (x,y,z,n) */
            }}}
        }
    }

:cpp:`amrex::ParallelFor` takes a :cpp:`Box` and a number of components, which define the bounds
of the quadruply-nested :cpp:`for` loop, and a lambda function to run on each iteration of the
nested loop.  The lambda function takes the loop iterators as parameters, allowing the current
cell to be indexed in the lambda.  In addition to the loop indices, the lambda function captures
any necessary objects defined in the local scope.

CUDA lambda functions can only capture by value, as the information
must be able to be copied onto the device.  In this example, the
lambda function captures a :cpp:`Array4` object, ``fab``, that defines
how to access the :cpp:`FArrayBox`.  The macro uses ``fab`` to
increment the value of each cell within the :cpp:`Box bx`.  If
AMReX is compiled with GPU support, this incrementation is performed on the GPU, with
GPU optimized loops.

This 4D launch can also be used to work over any sequential set of components, by passing the
number of consecutive components and adding the iterator to the starting component:
:cpp:`fab(i,j,k,n_start+n)`.

The 3D variation of the loop launch does not include a component loop and has the syntax
shown here:

.. highlight:: c++

::

    for (MFIter mfi(mf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& fab = mf.array(mfi);
        amrex::ParallelFor(bx,
        [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            fab(i,j,k) += 1.;
        });

        /* MACRO VARIATION:
        /
        /   AMREX_PARALLEL_FOR_3D ( bx, i, j, k,
        /   {
        /       fab(i,j,k) += 1.;
        /   });
        */
    }

Finally, a 1D version is available for looping over a number of elements, such as particles.
An example of a 1D function launch is given here:

.. highlight:: c++

::

    for (MFIter mfi(mf); mfi.isValid(); ++mfi)
    {
        FArrayBox& fab = mf[mfi];
        Real* AMREX_RESTRICT p = fab.dataPtr();
        const long nitems = fab.box().numPts() * fab.nComp();

        amrex::ParallelFor(nitems,
        [=] AMREX_GPU_DEVICE (long idx)
        {
            p[idx] += 1.;
        });

        /* MACRO VARIATION:
        /
        /   AMREX_PARALLEL_FOR_1D ( nitems, idx,
        /   {
        /       p[idx] += 1.;
        /   });
        */
    }

Instead of passing an :cpp:`Array4`, :cpp:`FArrayBox::dataPtr()` is called to obtain a
pointer to the :cpp:`FArrayBox` data.  This is an alternative way to access
the :cpp:`FArrayBox` data on the GPU. Instead of passing a :cpp:`Box` to define the loop
bounds, a :cpp:`long` or :cpp:`int` number of elements is passed to bound the single
:cpp:`for` loop.  This construct can be used to work on any contiguous set of memory by
passing the number of elements to work on and indexing the pointer to the starting
element: :cpp:`p[idx + 15]`.

GPU block size
--------------

By default, :cpp:`ParallelFor` launches ``AMREX_GPU_MAX_THREADS`` threads
per GPU block, where ``AMREX_GPU_MAX_THREADS`` is a compile-time constant
with a default value of 256.  The users can also explicitly specify the
number of threads per block by :cpp:`ParallelFor<MY_BLOCK_SIZE>(...)`, where
``MY_BLOCK_SIZE`` is a multiple of the warp size (e.g., 128).  This allows
the users to do performance tuning for individual kernels.

Launching general kernels
-------------------------

To launch more general work on the GPU, AMReX provides a standard launch function:
:cpp:`amrex::launch`.  Instead of creating nested loops, this function
prepares the device launch based on a :cpp:`Box`, launches with an appropriate sized
GPU kernel and constructs a thread :cpp:`Box` that defines the work for each thread.
On the CPU, the thread :cpp:`Box` is set equal to the total launch :cpp:`Box`, so
tiling works as expected.  On the GPU, the thread :cpp:`Box` usually
contains a single cell to allow all GPU threads to be utilized effectively.

An example of a generic function launch is shown here:

.. highlight:: c++

::

    for (MFIter mfi(mf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        Array4<Real> const& arr = mf.array(mfi);

        amrex::launch(bx,
        [=] AMREX_GPU_DEVICE (Box const& tbx)
        {
            pluseone_array4(tbx, arr);
            FArrayBox fab(arr, tbx.ixType());
            plusone_fab(tbx, fab); // this version takes FArrayBox
        });

        /* MACRO VARIATION
        /
        /   AMREX_LAUNCH_DEVICE_LAMBDA ( bx, tbx,
        /   {
        /       plusone_array4(tbx, arr);
        /       plusone_fab(tbx, FArrayBox(arr,tbx.ixType()));
        /   });
        */
    }

It also shows how to make a :cpp:`FArrayBox` from :cpp:`Array4` when
needed.  Note that :cpp:`FarrayBox`\ es cannot be passed to GPU
kernels directly.  :cpp:`TilingIfNotGPU()` returns ``false`` in the
GPU case to turn off tiling and maximize the amount of work given to
the GPU in each launch, which substantially improves performance.
When tiling is off, :cpp:`tilebox()` returns the :cpp:`validbox()` of
the :cpp:`FArrayBox` for that iteration.

Launching over many small boxes
-------------------------------

Some operations touch many small boxes of different sizes, for example
the ghost cells outside the domain boundary of every box, and none of
them has enough cells to fill the GPU.  :cpp:`ParallelFor` can take a
:cpp:`Vector` of tags instead of a single :cpp:`Box` and run all of them
in one kernel launch.  A tag is a small struct with a :cpp:`box()` member
(or :cpp:`size()` for 1D work) and whatever else the kernel needs, such as
an :cpp:`Array4`; AMReX provides :cpp:`Array4BoxTag` and others, and
user-defined tags work too.  The kernel receives the cell index and the
tag,

.. highlight:: c++

::

    Vector<Array4BoxTag<Real>> tags;
    for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
        tags.push_back({mf.array(mfi), some_box(mfi)});
    }
    ParallelFor(tags, ncomp,
    [=] AMREX_GPU_DEVICE (int i, int j, int k, int n, Array4BoxTag<Real> const& tag)
    {
        tag.dfab(i,j,k,n) = ...;
    });

This copies the tags to the device on every call.  Like other
:cpp:`ParallelFor` calls, it is asynchronous: the kernel may still be
running when the function returns.  When the same tags are used repeatedly,
build a :cpp:`TagVector` from them once and pass it to :cpp:`ParallelFor`
instead.  See the `TagParallelFor`_ tutorial.

.. _`TagParallelFor`: https://amrex-codes.github.io/amrex/tutorials_html/Base.html#base-tagparallelfor

Launching with shared memory
----------------------------

:cpp:`amrex::launch<nthreads>(nblocks, stream, f)` runs ``f`` on a given
number of thread blocks.  The kernel body is written in the native
programming model, so it differs between CUDA/HIP and SYCL, and there is
no CPU version; a separate CPU path is needed.  It is for performance hot
spots that benefit from shared memory or block-wide synchronization among
the threads of a block.  The `SharedMemory`_ tutorial uses it for a binned
sum with block-private partial sums, with a CPU implementation alongside.

.. _`SharedMemory`: https://amrex-codes.github.io/amrex/tutorials_html/Base.html#base-sharedmemory

Offloading work using OpenACC or OpenMP pragmas
-----------------------------------------------

When using OpenACC or OpenMP with AMReX, the GPU offloading work is done
with pragmas placed on the nested loops. This leaves the :cpp:`MFIter` loop
largely unchanged.  An example GPU pragma based :cpp:`MFIter` loop that calls
a Fortran function is given here:

.. highlight:: c++

::

    for (MFIter mfi(mf,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        FArrayBox& fab = mf[mfi];
        plusone_acc(BL_TO_FORTRAN_BOX(tbx),
                    BL_TO_FORTRAN_ANYD(fab));
    }

The function ``plusone_acc`` is a CPU host function.  The
:cpp:`FArrayBox` reference
from :cpp:`operator[]` is a reference to a :cpp:`FArrayBox` in host
memory with data that has been placed in GPU memory.
``BL_TO_FORTRAN_BOX`` and ``BL_TO_FORTRAN_ANYD`` behave identically
to implementations used on the CPU.  These macros return the
individual components of the AMReX C++ objects to allow passing to
the Fortran function.

The corresponding OpenACC labeled loop in ``plusone_acc`` is:

.. highlight:: fortran

::

    !dat = pointer to fab's GPU data

    !$acc kernels deviceptr(dat)
    do       k = lo(3), hi(3)
       do    j = lo(2), hi(2)
          do i = lo(1), hi(1)
             dat(i,j,k) = dat(i,j,k) + 1.0_amrex_real
          end do
       end do
    end do
    !$acc end kernels

Since the data pointer passed to ``plusone_acc`` points to
device memory, OpenACC can be told the data is available on the
device using the ``deviceptr`` construct.  For further details
about OpenACC programming, consult the OpenACC user's guide.

The OpenMP implementation of this loop is similar, only requiring
changing the pragmas utilized to obtain the proper offloading. The
OpenMP labeled version of this loop is:

.. highlight:: fortran

::

    !dat = pointer to fab's GPU data

    !$omp target teams distribute parallel do collapse(3) schedule(static,1) is_device_ptr(dat)
    do       k = lo(3), hi(3)
       do    j = lo(2), hi(2)
          do i = lo(1), hi(1)
             dat(i,j,k) = dat(i,j,k) + 1.0_amrex_real
          end do
       end do
    end do

In this case, ``is_device_ptr`` is used to indicate that :cpp:`dat`
is available in device memory. For further details about programming
with OpenMP for GPU offloading, consult the OpenMP user's guide.


Kernel launch details
---------------------

CUDA (and HIP) kernel calls are asynchronous and they return before the kernel
is finished on the GPU. So the :cpp:`MFIter` loop finishes iterating on
the CPU and is ready to move on to the next work before the actual
work completes on the GPU.  To guarantee consistency,
there is an implicit device synchronization (a GPU barrier) in
the destructor of :cpp:`MFIter`.  This ensures that all GPU work
inside of an :cpp:`MFIter` loop will complete before code outside of
the loop is executed. Any kernel launches made outside of an
:cpp:`MFIter` loop must ensure appropriate device synchronization
occurs. This can be done by calling :cpp:`Gpu::streamSynchronize()`.

CUDA and HIP supports multiple streams and kernels. Kernels launched in the
same stream are executed sequentially, but different streams of kernel
launches may be run in parallel.  For each iteration of :cpp:`MFIter`,
AMReX uses a different GPU stream (up to 4 streams in total).  This
allows each iteration of an :cpp:`MFIter` loop to run independently,
but in the expected sequence, and maximize the use of GPU parallelism.
However, AMReX uses the default GPU stream outside of :cpp:`MFIter`
loops.

Launching kernels with AMReX's launch macros or functions implement
a C++ lambda function. Lambda functions used for launches on the GPU have some
restrictions the user must understand.  First, the function enclosing the
extended lambda must not have private or protected access within its parent
class,  otherwise the code will not compile.  This can be fixed by changing
the access of the enclosing function to public.

Another pitfall that must be considered: if the lambda function
accesses a member of the enclosing class, the lambda function actually
captures :cpp:`this` pointer by value and accesses variables and functions
via :cpp:`this->`.  If the object is not accessible on GPU, the code will
not work as intended.  For example,

.. highlight:: c++

::

    class MyClass {
    public:
        Box bx;
        int m;                           // integer created on the host.
        void f () {
            amrex::ParallelFor(bx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                printf("m = %d\n", m);   // Failed attempt to use m on the GPU.
            });
        }
    };

The function ``f`` in the code above will not work unless the :cpp:`MyClass`
object is in unified memory.  If it is undesirable to put the object into
unified memory, a local copy of the information can be created for the
lambda to capture. For example:

.. highlight:: c++

::

    class MyClass {
    public:
        Box bx;
        int m;
        void f () {
            int local_m = m;                  // Local temporary copy of m.
            amrex::ParallelFor(bx,
            [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                printf("m = %d\n", local_m);  // Lambda captures local_m by value.
            });
        }
    };

C++ macros have some important limitations. For example, commas outside
of a set of parentheses are interpreted by the macro, leading to errors such
as:

.. highlight:: c++

::

    AMREX_PARALLEL_FOR_3D (bx, tbx,
    {
        Real a, b;   <---- Error. Macro reads "{ Real a" as a parameter
                                                 and "b; }" as
                                                 another.
        Real a;      <---- OK
        Real b;
    });

One should also avoid using :cpp:`continue` and :cpp:`return` inside the macros
because it is not an actual :cpp:`for` loop.
Users that choose to implement the macro launches should be aware of the limitations
of C++ preprocessing macros to ensure GPU offloading is done properly.

Finally, AMReX's most common CPU threading strategy for GPU/CPU systems is to utilize
OpenMP threads to maintain multi-threaded parallelism on work chosen to run on the host.
This means OpenMP pragmas should be maintained where CPU work is performed and usually
turned off where work is offloaded onto the GPU.  OpenMP pragmas can be turned
off using the conditional pragma and :cpp:`Gpu::notInLaunchRegion()`, as shown below:

.. highlight:: c++

::

    #ifdef AMREX_USE_OMP
    #pragma omp parallel if (Gpu::notInLaunchRegion())
    #endif

It is generally expected that simply using OpenMP threads to launch GPU work quicker
will show little improvement or even perform worse. So, this conditional statement
should be added to MFIter loops that contain GPU work, unless users specifically test
the performance or are designing more complex workflows that require OpenMP.

.. _sec:gpu:stream:

Stream and Synchronization
==========================

As mentioned in Section :ref:`sec:gpu:overview`, AMReX uses a number of GPU
streams that are either CUDA streams or HIP streams or SYCL queues.  Many
GPU functions (e.g., :cpp:`ParallelFor` and :cpp:`Gpu::copyAsync`) are
asynchronous with respect to the host.  To facilitate synchronization that
is sometimes necessary, AMReX provides :cpp:`Gpu::streamSynchronize()` and
:cpp:`Gpu::streamSynchronizeAll()` to synchronize the current stream and all
AMReX streams, respectively.  For performance reasons, one should try to
minimize the number of synchronization calls.  For example,

.. highlight:: c++

::

   // The synchronous version is NOT recommended
   Gpu::copy(Gpu::deviceToHost, ....);
   Gpu::copy(Gpu::deviceToHost, ....);
   Gpu::copy(Gpu::deviceToHost, ....);

   // NOT recommended because of unnecessary synchronization
   Gpu::copyAsync(Gpu::deviceToHost, ....);
   Gpu::streamSynchronize();
   Gpu::copyAsync(Gpu::deviceToHost, ....);
   Gpu::streamSynchronize();
   Gpu::copyAsync(Gpu::deviceToHost, ....);
   Gpu::streamSynchronize();

   // recommended
   Gpu::copyAsync(Gpu::deviceToHost, ....);
   Gpu::copyAsync(Gpu::deviceToHost, ....);
   Gpu::copyAsync(Gpu::deviceToHost, ....);
   Gpu::streamSynchronize();

In addition to stream synchronization, there is also
:cpp:`Gpu::synchronize()` that will perform a device wide synchronization.
However, a device wide synchronization is usually too excessive and it might
interfere with other libraries (e.g., MPI).

AMReX functions can exhibit different synchronization behaviors. Functions
that launch user-provided GPU kernels are typically asynchronous. For
example, GPU kernels launched by the :cpp:`ParallelFor` family of functions
(including variants for 1D arrays, :cpp:`Box`\ es, and an entire
:cpp:`MultiFab` in a single kernel) are asynchronous with respect to the
host.

The only exception in the :cpp:`ParallelFor` family is
:cpp:`ParallelForRNG`, which is used when random number generation is
required inside the GPU kernel. It contains an implicit stream
synchronization to avoid potential race conditions. Many member functions of
:cpp:`BaseFab` and :cpp:`FArrayBox` are also asynchronous. However, implicit
synchronizations occur in a number of situations. Some are unavoidable. For
example, :cpp:`Reduce::Sum` returns a value on the host, and therefore must
perform an implicit synchronization. Another example is the communication
functions such as :cpp:`FillBoundary`. Since MPI has no notion of GPU
streams, the data must be synchronized before being passed to MPI calls.

Other synchronizations are introduced for safety. A notable example is
:cpp:`MFIter`, which performs an implicit synchronization at the end of
the loop (as a whole, not on each iteration). This synchronization can be
disabled using :cpp:`MFItInfo`. For example,

.. highlight:: c++

::

   // There is no implicit synchronization in the following loop.
   for (MFIter mfi(mf, MFItInfo{}.DisableDeviceSync()); mfi.isValid(); ++mfi)
   { ... }

One could also use :cpp:`Gpu::NoSyncRegion`, as shown below:

.. highlight:: c++

::

   {
     Gpu::NoSyncRegion no_sync{}; // No implicit GPU synchronization in the
                                  // current scope

     for (MFIter mfi(mf); mfi.isValid(); ++mfi) { ... }

     // Gpu::streamSynchronize(); Explicit synchronization is allowed.

     for (MFIter mfi(mf2); mfi.isValid(); ++mfi) { .... }
   }

This approach suppresses implicit synchronization for all operations within
the scoped region and restores the previous synchronization setting upon
exiting.  A variant, :cpp:`Gpu::SyncAtExitOnly`, additionally synchronizes
the GPU streams when the scope is exited, unless the enclosing code is
already inside a :cpp:`Gpu::NoSyncRegion`.  This is convenient for functions
that want to skip the implicit synchronizations internally but return with
all their GPU work completed.  For example, :cpp:`MLMG::solve` uses
:cpp:`Gpu::DeferredSyncRegion` (described below), which combines it with
:cpp:`Gpu::StreamOrderedRegion`, by default for AMReX's own linear operators
(see :cpp:`MLMG::setNoGpuSync`).

.. warning::

   To skip the implicit synchronizations, use :cpp:`Gpu::DeferredSyncRegion`
   or :cpp:`Gpu::StreamOrderedRegion` (described below), and do not switch
   AMReX's GPU stream explicitly.  Inside such a region, AMReX does not
   always wait for the GPU before calling your functions (e.g., boundary,
   derive and tagging functions).  If they access data on the host, they must
   call :cpp:`Gpu::streamSynchronize()` first.

Inside a no-sync region (but not a stream-ordered region, i.e.,
:cpp:`Gpu::StreamOrderedRegion` or :cpp:`Gpu::DeferredSyncRegion`), all GPU
work should be launched on a single stream (e.g., by also using
:cpp:`Gpu::SingleStreamRegion`) unless the ordering between streams is managed
explicitly.  In any no-sync region, when a :cpp:`MultiFab` or
:cpp:`FArrayBox` is destroyed, its data are released in a
stream-ordered fashion, whatever arena they were allocated from.  Such a
temporary can therefore go out of scope while kernels using it are still
queued on the current stream.  Other device memory that is allocated and
freed inside the region should come from :cpp:`The_Async_Arena()` or be
released with :cpp:`Gpu::freeAsync`.  Memory freed directly to an ordinary
arena, such
as :cpp:`The_Arena()`, may be returned to the system (e.g., when the arena
is under pressure or :cpp:`amrex.the_arena_release_threshold` is small)
while kernels using it are still queued on the stream.  Whether that is
safe depends on the backend (CUDA and HIP synchronize the whole device
before releasing memory, SYCL does not), so it must not be relied upon.
The auxiliary pinned host buffers
AMReX allocates for a :cpp:`FabArray` are always released in a
stream-ordered fashion.  AMReX functions that launch GPU kernels, including
communication functions such as :cpp:`FillBoundary` and
:cpp:`ParallelCopy`, may return with those kernels still queued on the
stream, reading their sources and writing their destinations.  Host code
that needs to read the results of GPU work must still synchronize explicitly
(reductions such as :cpp:`MultiFab::sum` do this internally), and so must
code that hands GPU data to a library that runs on its own stream (e.g.,
HYPRE).

:cpp:`Gpu::StreamOrderedRegion` is a no-sync region that keeps the
concurrency of multiple streams.  Inside it, every :cpp:`MFIter` or
:cpp:`Gpu::StreamIter` loop, whatever its number of streams, orders its
streams on the GPU instead of synchronizing the host: before the loop, the
streams it uses wait for the work already queued on stream 0, and after the
loop, stream 0 waits for all of them.  Work queued after the loop is
therefore ordered after the whole loop, and the host waits only where it
reads results or synchronizes explicitly (see :ref:`sec:gpu:ordering`).

Only the iterations of one loop have no order among them.  If an iteration
queues GPU work that the other iterations depend on (e.g., it fills a cache
they share), call :cpp:`Gpu::orderLoopStreamsAfterCurrent()` after queuing
it.  Code that hands data to a library that runs on its own stream, or that
uses an external stream (see :ref:`sec:gpu:external-streams`), has to order
that work itself.

.. highlight:: c++

::

   {
     Gpu::StreamOrderedRegion ordered{}; // No implicit host synchronization,
                                         // multiple streams ordered on the GPU

     for (MFIter mfi(mf); mfi.isValid(); ++mfi) { ... } // several streams

     mf2.FillBoundary(geom.periodicity()); // ordered after the loop

     Real s = mf2.sum(0); // the host waits here, for the reduction's result
   }

The memory rules above still apply.  Memory that is freed in a
stream-ordered fashion is released once the GPU work queued before the free
has completed.
Outside the region, a stream with more than 100 pending frees makes the
host wait for it; inside the region, the pending frees are instead
released when an event recorded after their work has completed.
The host then waits only if more than 16 such groups of frees are still
pending on one stream, which keeps the memory they hold bounded.

:cpp:`Gpu::DeferredSyncRegion` combines :cpp:`Gpu::SyncAtExitOnly` and
:cpp:`Gpu::StreamOrderedRegion` in one object.  Inside its scope there is no
implicit host synchronization and the GPU work stays in program order.  When
the scope is exited, the GPU streams are synchronized, unless the enclosing
code is already inside a no-sync region.  Use it in a function that should
return with all its GPU work completed by default, and without waiting when
it is called inside a no-sync region.

.. highlight:: c++

::

   void advance (MultiFab& mf, Geometry const& geom)
   {
     Gpu::DeferredSyncRegion region{};

     for (MFIter mfi(mf); mfi.isValid(); ++mfi) { ... } // several streams

     mf.FillBoundary(geom.periodicity()); // ordered after the loop

   } // The host waits here, unless the caller is in a no-sync region.

The two regions differ only at the end of the scope.
:cpp:`Gpu::StreamOrderedRegion` does not wait there, so GPU work may still be
running afterward, whereas :cpp:`Gpu::DeferredSyncRegion` waits unless it is
inside another no-sync region (e.g., an outer :cpp:`Gpu::DeferredSyncRegion`).
If unsure, use :cpp:`Gpu::DeferredSyncRegion`.

Async output (``amrex.async_out=1``, see :ref:`sec:io:async`) started inside
any no-sync region, including a :cpp:`Gpu::StreamOrderedRegion`, waits for
all GPU streams to finish before handing the data to the output thread.

.. note::

   Removing implicit synchronizations does not always make a code faster,
   so measure the performance of your application with and without the
   region.  A no-sync region with a single stream gives up the concurrency
   of multiple streams, so it can be slower than the default of implicit
   synchronizations with multiple streams.  Try
   :cpp:`Gpu::StreamOrderedRegion` first: it keeps the concurrency of
   multiple streams while removing the host synchronizations between
   loops, and it has been found to be faster than a single-stream
   :cpp:`Gpu::NoSyncRegion` in many tests.

   When measuring, keep in mind that GPU kernels are launched
   asynchronously: an ordinary host timer may stop before the work launched
   inside it has finished, and that work is then charged to whichever timer
   contains the next synchronization.  Without implicit synchronizations
   this happens more often, so per-timer numbers from the two
   configurations are not comparable.  Compare total run times, or use
   synchronized timers (see :ref:`sec:gpu:profiling`).

.. _sec:gpu:ordering:

Ordering of GPU work between AMReX functions
--------------------------------------------

AMReX's :cpp:`MultiFab`-level functions (e.g., :cpp:`setVal`,
:cpp:`MultiFab::Copy`, :cpp:`FillBoundary`, :cpp:`ParallelCopy`) and
:cpp:`MFIter` loops follow one rule: when they return, all their GPU work
is complete or ordered before the work queued afterward on stream 0.

* By default, work that ran on other streams has completed when the
  function returns. Only work on stream 0 may still be running. The
  :cpp:`_nowait` functions are an exception: their work on other streams may
  also still be running, but stream 0 waits for it on the GPU.
* Inside a :cpp:`Gpu::StreamOrderedRegion`, work on other streams may still
  be running, but stream 0 waits for it on the GPU.

So GPU work you queue afterward, including the next AMReX function or loop,
sees the results, and :cpp:`Gpu::streamSynchronize()` is enough before the
host reads them. The rule does not hold in a plain :cpp:`Gpu::NoSyncRegion`
that uses more than one stream, or if you switch AMReX's stream explicitly.
Code that queues work on a library's own stream must order that work before
stream 0, or wait for it, to keep the rule.

Do not start an :cpp:`MFIter` loop, or call a :cpp:`MultiFab`-level function,
inside an iteration of another :cpp:`MFIter` loop. Nested :cpp:`MFIter`
loops are not supported.

For simplicity, do not run GPU code in an OpenMP parallel region; there is
usually no reason to. Write
:cpp:`#pragma omp parallel if (Gpu::notInLaunchRegion())`, so that OpenMP
threads are used only when the loop runs on the CPU. An :cpp:`MFIter` loop
that does run on the GPU inside an OpenMP parallel region still follows the
rule above.

.. _sec:gpu:external-streams:

External GPU Streams
====================

AMReX normally launches GPU kernels from an internal pool of GPU streams and
round-robins across them inside :cpp:`MFIter` loops.  When an application
needs to integrate with an externally managed stream, AMReX provides an
override mechanism.  External-stream overrides form a stack and all calls
must occur outside OpenMP parallel regions.  If you install a new external
stream while another is already active, the new handle becomes current until
it is reset, at which point AMReX restores the previous external stream.

* Call :cpp:`amrex::Gpu::setExternalGpuStream(stream)` (or use the RAII
  helper :cpp:`amrex::Gpu::ExternalGpuStreamRegion(stream,sync_on_exit)`) on
  the host.  Every subsequent call to :cpp:`amrex::Gpu::gpuStream()` returns
  the supplied stream.  Calls must be paired with
  :cpp:`amrex::Gpu::resetExternalGpuStream(sync_stream)` (RAII helpers pass
  the same flag via ``sync_on_exit``); popping the current stream restores
  the previous external stream, if any.  Passing
  :cpp:`amrex::Gpu::ExternalStreamSync::No` to
  ``sync_stream``/``sync_on_exit`` skips the final
  :cpp:`Gpu::streamSynchronize` unless deferred frees recorded by
  :cpp:`The_Async_Arena` are still pending, in which case AMReX forces a
  synchronization to keep the arena safe.  The external stream or queue must
  belong to the active AMReX device.  For SYCL, the queue must also use the
  same SYCL context as AMReX and must be an in-order queue.  AMReX
  selects an active GPU during :cpp:`amrex::Initialize` from the device
  platform's default context, whose overloads accept an
  optional trailing :cpp:`int device_id` argument; pass the desired GPU there
  if an external runtime needs AMReX to adopt a specific device before the
  stream is created.  Conversely, if AMReX should drive the selection, query
  :cpp:`amrex::Gpu::Device::deviceId()` and configure the external runtime
  (for example, by calling :cpp:`cudaSetDevice` or :cpp:`hipSetDevice` before
  constructing the stream) so that the stream is associated with the device
  AMReX is already using.
* All asynchronous frees recorded through :cpp:`amrex::Gpu::freeAsync` and
  The_Async_Arena continue to work because AMReX tracks the external stream with
  an internal :cpp:`StreamManager`.

Limitations and best practices:

* Entering or exiting the override inside an OpenMP parallel region is
  illegal and will trigger an assertion.  Configure the stream on the main
  thread before launching GPU work, if OpenMP threading is used.
* Backend compatibility rules are checked when the override is installed.
  CUDA and HIP external streams must be associated with the current
  :cpp:`amrex::Gpu::Device::deviceId()`.  SYCL external queues must use
  AMReX's SYCL device and SYCL context, and must be in-order.
* While an override is active, :cpp:`Gpu::numGpuStreams()` reports ``1``.  This
  keeps :cpp:`MFIter` from trying to pipeline across multiple AMReX-managed
  streams, but it also means you cannot currently provide a *set* of external
  streams for MFIter to round-robin across.
* Objects that use stream-ordered memory (for example, a :cpp:`BaseFab`
  allocated from :cpp:`The_Async_Arena`) should generally be created and
  destroyed within the same external-stream region.  In particular, avoid
  creating or resizing such an object inside an external-stream region and
  then destroying it after that region has exited, or creating it outside and
  then resizing or destroying it inside the region.  Stream-ordered frees
  remember the stream associated with the allocation, and AMReX requires that
  stream to still be managed when the free occurs.  If that stream was
  external and has already been popped, AMReX aborts instead of guessing where
  to enqueue the deferred free.
* Likewise, reuse a given :cpp:`Reducer` or :cpp:`ReduceData` object only on a
  single external stream.  Reusing the same object across different external
  stream regions, or across an external stream and AMReX stream 0, is not
  supported.  If a reduction is launched inside an external-stream region,
  read its final value before leaving that region.
* When an external stream is involved, it is up to the application to
  synchronize it where needed.  AMReX does not order the work on an external
  stream with the work on its own streams, also in a
  :cpp:`Gpu::StreamOrderedRegion`, and loops do not wait for the external
  stream before their first iteration.
* Make sure the external stream remains valid for the duration of the override.
  Destroying it before the RAII guard goes out of scope is undefined behavior.
* Using :cpp:`ExternalStreamSync::No` transfers synchronization responsibility
  to the caller.  After :cpp:`resetExternalGpuStream(ExternalStreamSync::No)`,
  AMReX no longer tracks that external stream, and later AMReX global
  synchronization helpers are not guaranteed to wait for work already queued
  on it.  It is the user's responsibility to synchronize that external stream
  before any dependent teardown or finalization.

Example: wrap AMReX work inside an externally created CUDA stream:

.. code-block:: cpp

   #ifdef AMREX_USE_CUDA
     cudaStream_t external{};
     AMREX_CUDA_SAFE_CALL(cudaStreamCreateWithFlags(&external, cudaStreamNonBlocking));
   #endif
     {
       amrex::Gpu::ExternalGpuStreamRegion stream_scope(external);
       MultiFab mf(...);
       MFItInfo info;
       info.DisableDeviceSync();
       for (MFIter mfi(mf,info); mfi.isValid(); ++mfi) {
         auto const& box = mfi.tilebox();
         auto const arr = mf.array(mfi);
         amrex::ParallelFor(box, [=] AMReX_GPU_DEVICE (int i, int j, int k) {
           arr(i,j,k) = 0.0_rt;
         });
       }
       // Optional: launch non-AMReX CUDA kernels on 'external' here.
     }
   #ifdef AMREX_USE_CUDA
     AMREX_CUDA_SAFE_CALL(cudaStreamDestroy(external));
   #endif

The same pattern works for HIP streams and, in SYCL builds, with
:cpp:`sycl::queue` objects.

.. _sec:gpu:example:

An Example of Migrating to GPU
==============================

The nature of GPU programming poses difficulties for a number
of common AMReX patterns, such as the one below:

.. highlight:: c++

::

   // Given MultiFab uin and uout
   #ifdef AMREX_USE_OMP
   #pragma omp parallel
   #endif
   {
     FArrayBox q;
     for (MFIter mfi(uin,true); mfi.isValid(); ++mfi)
     {
       const Box& tbx = mfi.tilebox();
       const Box& gbx = amrex::grow(tbx,1);
       q.resize(gbx);

       // Do some work with uin[mfi] as input and q as output.
       // The output region is gbx;
       f1(gbx, q, uin[mfi]);

       // Then do more work with q as input and uout[mfi] as output.
       // The output region is tbx.
       f2(tbx, uout[mfi], q);
     }
   }

There are several issues in migrating this code to GPUs that need to
be addressed.  First, functions ``f1`` and ``f2`` have different
work regions (``tbx`` and ``gbx``, respectively) and there are data
dependencies between the two (``q``). This makes it difficult to put
them into a single GPU kernel, so two separate kernels will be
launched, one for each function.

As we have discussed, AMReX uses multiple CUDA streams or HIP streams
or SYCL queues for launching
kernels.  Because ``q`` is used inside :cpp:`MFIter` loops, multiple
GPU kernels on different streams are accessing its data.  This creates
a race condition.  One way to fix this is to move ``FArrayBox q``
inside the loop to make it local to each loop and use :cpp:`Elixir` to
make it async-safe (see Section :ref:`sec:gpu:classes:elixir`).  This
strategy works well for GPU.  However it is not optimal for OpenMP CPU
threads when the GPU is not used, because of the memory allocation inside
OpenMP parallel region.  It turns out it is actually unnecessary to
make ``FArrayBox q`` local to each iteration when :cpp:`Elixir` is
used to extend the life of its floating point data.  The code below
shows an example of how to rewrite the example in a performance
portable way.

.. highlight:: c++

::

   // Given MultiFab uin and uout
   #ifdef AMREX_USE_OMP
   #pragma omp parallel if (Gpu::notInLaunchRegion())
   #endif
   {
     FArrayBox q;
     for (MFIter mfi(uin,TilingIfNotGPU()); mfi.isValid(); ++mfi)
     {
       const Box& tbx = mfi.tilebox();
       const Box& gbx = amrex::grow(tbx,1);
       q.resize(gbx);
       Elixir eli = q.elixir();
       Array4<Real> const& qarr = q.array();

       Array4<Real const> const& uinarr = uin.const_array(mfi);
       Array4<Real> const& uoutarr = uout.array(mfi);

       amrex::launch(gbx,
       [=] AMREX_GPU_DEVICE (Box const& b)
       {
         f1(b, qarr, uinarr);
       });

       amrex::launch(tbx,
       [=] AMREX_GPU_DEVICE (Box const& b)
       {
         f2(b, uoutarr, qarr);
       });
     }
   }

.. ===================================================================

.. _sec:gpu:assertion:


Assertions and Error Checking
=============================

To help debugging, we often use :cpp:`amrex::Assert` and
:cpp:`amrex::Abort`.  These functions are GPU safe and can be used in
GPU kernels.  However, implementing these functions requires additional
GPU registers, which will reduce overall performance.  Therefore, by
default these functions and the macro ``AMREX_ALWAYS_ASSERT`` are no-ops
for optimized builds (e.g., ``DEBUG=FALSE`` using the GNU Make build
system) when called from kernels run on GPU. Calls to these functions from
GPU kernels are active for debug builds and can optionally be activated
at compile time for optimized builds (e.g., ``DEBUG=FALSE`` and
``USE_ASSERTION=TRUE`` using the GNU Make build system).

In CPU code, :cpp:`AMREX_GPU_ERROR_CHECK()` can be called
to check the health of previous GPU launches.  This call
looks up the return message from the most recently completed GPU
launch and aborts if it was not successful. Many kernel
launch macros as well as the :cpp:`MFIter` destructor include a call
to :cpp:`AMREX_GPU_ERROR_CHECK()`. This prevents additional launches
from being called if a previous launch caused an error and ensures
all GPU launches within an :cpp:`MFIter` loop completed successfully
before continuing work.

However, due to asynchronicity, determining the source of the error
can be difficult.  Even if GPU kernels launched earlier in the code
result in a CUDA error or HIP error, the error may not be output at
a nearby call to :cpp:`AMREX_GPU_ERROR_CHECK()` by the CPU.
When tracking down a CUDA launch error, :cpp:`Gpu::synchronize()`,
:cpp:`Gpu::streamSynchronize()`, or :cpp:`Gpu::streamSynchronizeAll()` can
be used to synchronize the device, the current GPU stream, or all GPU
streams, respectively, and track down the specific launch that causes the
error. This error-checking macro will not return any information for SYCL.

A common GPU bug is freeing memory while a kernel that uses it is still
running, for example when a temporary goes out of scope without a
:cpp:`Gpu::streamSynchronize()`. Such a bug often goes unnoticed, because
the memory usually still holds the old values. To find it, run with
``amrex.arena_nan_on_free=1`` or the environment variable
``AMREX_ARENA_NAN_ON_FREE=1``. Memory freed to AMReX's arenas is then
overwritten, so that floating-point values read as NaN. This makes runs
slower and is meant for debugging only.

.. ===================================================================


Particle Support
================

.. _sec:gpu:particle:

As with ``MultiFab``, particle data stored in AMReX ``ParticleContainer`` classes can be
stored in GPU-accessible memory when AMReX is compiled with GPU support.  The type of memory used by a given ``ParticleContainer`` can be controlled
by the ``Allocator`` template parameter. By default, when compiled with GPU support ``ParticleContainer`` uses ``The_Arena()``. This means that the :cpp:`dataPtr` associated with particle data
can be passed into GPU kernels. These kernels can be launched with a variety of approaches,
including AMReX's native kernel launching mechanisms as well OpenMP and OpenACC. Using AMReX's C++ syntax, a kernel launch involving particle data might look like:

.. highlight:: c++

::

   for(MyParIter pti(pc, lev); pti.isValid(); ++pti)
   {
       auto& ptile = pti.GetParticleTile();
       auto ptd = tile.getParticleTileData();
       const auto np = tile.numParticles();
       amrex::ParallelFor( np,
       [=] AMREX_GPU_DEVICE (const int ip) noexcept
       {
           ptd.id(i).make_invalid();
       });
   }

The above code simply invalidates all particle on all particle tiles. The ``ParticleTileData``
object is analogous to ``Array4`` in that it stores pointers to particle data and can be used
on either the host or the device. This is a convenient way to pass particle data into GPU kernels
because the same object can be used regardless of whether the data layout is AoS or SoA.

An example Fortran particle subroutine offloaded via OpenACC might look like the following:

.. highlight:: fortran

::

   subroutine push_position_boris(np, structs, uxp, uyp, uzp, gaminv, dt)

   use em_particle_module, only : particle_t
   use amrex_fort_module, only : amrex_real
   implicit none

   integer,          intent(in), value  :: np
   type(particle_t), intent(inout)      :: structs(np)
   real(amrex_real), intent(in)         :: uxp(np), uyp(np), uzp(np), gaminv(np)
   real(amrex_real), intent(in), value  :: dt

   integer                              :: ip

   !$acc parallel deviceptr(structs, uxp, uyp, uzp, gaminv)
   !$acc loop gang vector
   do ip = 1, np
       structs(ip)%pos(1) = structs(ip)%pos(1) + uxp(ip)*gaminv(ip)*dt
       structs(ip)%pos(2) = structs(ip)%pos(2) + uyp(ip)*gaminv(ip)*dt
       structs(ip)%pos(3) = structs(ip)%pos(3) + uzp(ip)*gaminv(ip)*dt
   end do
   !$acc end loop
   !$acc end parallel

   end subroutine push_position_boris

Note the use of the :fortran:`!$acc parallel deviceptr` clause to specify which data has been placed
in device memory. This instructs OpenACC to treat those variables as if they already live on
the device, bypassing the usual copies. For a complete example of a particle code that runs
on GPUs, please see the `ElectrostaticPIC`_ tutorial.

.. _`ElectrostaticPIC`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html#particles-electrostaticpic

GPU-aware implementations of many common particle operations are provided with AMReX, including neighbor list
construction and traversal, particle-mesh deposition and interpolation, parallel reductions of particle data,
and a set of transformation and filtering operations that are useful when operating on sets of particles. For
examples of these features in use, please see :cpp:`Tests/Particles/`.

Finally, the parallel communication of particle data has been ported and optimized for performance on GPU
platforms. This includes :cpp:`Redistribute()`, which moves particles back to the proper grids after their positions
have changed, as well as :cpp:`fillNeighbors()` and :cpp:`updateNeighbors()`, which are used to exchange halo particles.
As with :cpp:`MultiFab` data, these have been designed to minimize host / device traffic as much as possible, and can
take advantage of the GPU-aware MPI implementations available on platforms such as ORNL's Frontier.


.. _sec:gpu:profiling:

Profiling with GPUs
===================

When profiling for GPUs, AMReX recommends ``nvprof``, NVIDIA's visual
profiler.  ``nvprof`` returns data on how long each kernel launch lasted on
the GPU, the number of threads and registers used, the occupancy of the GPU
and recommendations for improving the code.  For more information on how to
use ``nvprof``, see NVIDIA's User's Guide as well as the help web pages of
your favorite supercomputing facility that uses NVIDIA GPUs.

AMReX's internal profilers do not hook into backend profiling information,
but TinyProfiler can measure selected GPU scopes by synchronizing the current
AMReX GPU stream at their timer boundaries.

Due to asynchronous GPU kernel launches, an ordinary host timer might finish
before the work launched inside it. Use :cpp:`BL_PROFILE_GPU_SYNC` (or its
variable and region variants) when a TinyProfiler timer must include work
launched on the current stream. With the full profiler (``PROFILE=TRUE``),
these macros are ordinary, unsynchronized timers. For example:

.. highlight:: cpp

::

    BL_PROFILE_VAR_GPU_SYNC("A_NAME", blp); // Synchronize, then start timing
    for (MFIter mfi(mf); mfi.isValid(); ++mfi)
    {
        // gpu works
    }
    BL_PROFILE_VAR_STOP(blp);           // Synchronize, then stop timing

The synchronized macros add synchronization points that are unnecessary for
correctness and may affect application performance. Once one executes, the
TinyProfiler report focuses on synchronized timers, synchronized regions, and
the outermost timer; see :ref:`sec:tiny:gpu_sync` for the complete behavior.
The runtime parameter ``tiny_profiler.device_synchronize_around_region``
instead synchronizes every TinyProfiler timer boundary and keeps the complete
report. For detailed kernel information, use a backend profiling tool.


.. _sec:gpu:device_selection:

Assigning GPUs to MPI Ranks
===========================

If each MPI rank sees only one GPU, AMReX uses it. If multiple GPUs are
visible, AMReX picks one for each rank based on the rank's position within
the node and, on some machines such as Perlmutter and Frontier, the machine's
CPU/GPU affinity.

Some GPU-aware MPI libraries, such as Cray MPICH and Open MPI, set up GPU
communication on the current GPU during MPI initialization. A process that switches to another
GPU afterwards may get much slower GPU-aware MPI communication. Recent Cray
MPICH versions report this as "This process is not using the same device it
did during gtl_init". To avoid it, the GPU must be selected before MPI is
initialized.

* If AMReX initializes MPI, it selects the GPU first, using the node-local
  rank provided by the job launcher (e.g., ``SLURM_LOCALID`` for ``srun`` and
  ``OMPI_COMM_WORLD_LOCAL_RANK`` for Open MPI's ``mpirun``). Nothing needs to
  be done.

* If the application initializes MPI itself, it should call
  :cpp:`amrex::Gpu::SelectDeviceBeforeMPIInit()` before ``MPI_Init``.
  :cpp:`amrex::Initialize` then uses the selected GPU.

.. highlight:: c++

::

    int main (int argc, char* argv[])
    {
        amrex::Gpu::SelectDeviceBeforeMPIInit();
        MPI_Init(&argc, &argv);
        amrex::Initialize(argc, argv, true, MPI_COMM_WORLD);
        ...
    }

* Alternatively, make only one GPU visible to each rank before the program
  starts. Slurm's GPU binding options (e.g., ``--gpus-per-task=1`` and
  ``--gpu-bind=closest``) do this and give each rank the GPU closest to its
  CPU cores. This is the recommended way to launch jobs on Frontier, for
  example. However, on systems where Slurm restricts device access with
  cgroups, these options can prevent GPU-aware MPI from transferring data
  directly between GPUs on the same node. On Perlmutter, this makes GPU-aware
  MPI hang, or run very slowly if the direct transfers are disabled. On such
  systems, use ``--gpu-bind=none`` and set ``CUDA_VISIBLE_DEVICES`` (CUDA) or
  ``ROCR_VISIBLE_DEVICES`` (HIP) in a wrapper script instead. On Perlmutter,
  with four ranks per node, the following wrapper script gives each rank the
  GPU closest to its CPU cores.

.. highlight:: bash

::

    #!/bin/bash
    # Usage: srun ... --cpu-bind=cores --gpu-bind=none ./wrapper.sh ./main3d.ex inputs
    export CUDA_VISIBLE_DEVICES=$((3-SLURM_LOCALID))
    exec "$@"

For HIP, set ``ROCR_VISIBLE_DEVICES`` instead. The order of the GPUs is
machine dependent; check the system's documentation. For example, with eight
ranks per node:

::

    #!/bin/bash
    # Usage: srun ... --gpu-bind=none ./wrapper.sh ./main3d.ex inputs
    gpu_order=(4 5 2 3 6 7 0 1)  # machine dependent
    export ROCR_VISIBLE_DEVICES=${gpu_order[$SLURM_LOCALID]}
    exec "$@"

GPU-aware MPI communication is slower if a rank can see more than one AMD
GPU, even when the GPU is selected before MPI initialization. On AMD systems,
making only one GPU visible to each rank is therefore the preferred setup,
whether or not AMReX initializes MPI.


Performance Tips
================

.. _sec:gpu:performance:

Here are some helpful performance tips to keep in mind when working with
AMReX for GPUs:

* To obtain the best performance when using CUDA kernel launches, all
  device functions called within the launch region should be inlined.
  Inlined functions use substantially fewer registers, freeing up GPU
  resources to perform other tasks. This increases parallel
  performance and greatly reduces runtime.  Functions are written
  inline by putting their definitions in the ``.H`` file and using
  the ``AMREX_FORCE_INLINE`` AMReX macro.  For example:

.. highlight:: cpp

::

    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void plusone_cudacpp (amrex::Box const& bx, amrex::FArrayBox& fab)
    {
        ...
    }

* Pay attention to what GPUs your job scheduler is assigning to each MPI
  rank. In most cases you'll achieve the best performance when a single
  MPI rank is assigned to each GPU, and has boxes large enough to saturate
  that GPU's compute capacity. While there are some cases where multiple
  MPI ranks per GPU can make sense (typically this would be when you have
  some portion of your code that is not GPU accelerated and want to have
  many MPI ranks to make that part faster), this is probably the minority
  of cases. For example, on OLCF Summit you would want to ensure that your
  resource sets contain one MPI rank and GPU each, using `jsrun -n N -a 1 -c 7 -g 1`,
  where `N` is the total number of MPI ranks/GPUs you want to use. (See the OLCF
  [job step viewer](https://jobstepviewer.olcf.ornl.gov/) for more information.)

  Conversely, if you choose to have multiple GPUs visible to each MPI rank,
  AMReX will attempt to do the best job it can assigning MPI ranks to GPUs by
  doing round robin assignment. This may be suboptimal because this assignment
  scheme would not be aware of locality benefits that come from having an MPI
  rank be on the same socket as the GPU it is managing. See
  :ref:`sec:gpu:device_selection` for how this interacts with GPU-aware MPI.


.. ===================================================================

Inputs Parameters
=================

.. _sec:gpu:parameters:

The following inputs parameters control the behavior of amrex when running on GPUs. They should be prefaced
by "amrex" in your :cpp:`inputs` file.

+----------------------------+-----------------------------------------------------------------------+-------------+----------------+
|                            | Description                                                           |   Type      | Default        |
+============================+=======================================================================+=============+================+
| use_gpu_aware_mpi          | Whether to use GPU memory for communication buffers during MPI calls. | Bool        | MPI-dependent  |
|                            | If true, the buffers will use device memory. If false (i.e., 0), they |             |                |
|                            | will use pinned memory. It will be activated if AMReX detects that    |             |                |
|                            | GPU-aware MPI is supported by the MPI library (MPICH, OpenMPI, and    |             |                |
|                            | derivative implementations).                                          |             |                |
+----------------------------+-----------------------------------------------------------------------+-------------+----------------+
| fb.on_arrival_min_bytes    | With GPU-aware MPI, :cpp:`FillBoundary` and :cpp:`SumBoundary` unpack | Long        | 65536          |
|                            | each message as soon as it arrives when a rank receives at least this |             |                |
|                            | many bytes in one call, overlapping the unpacking with the remaining  |             |                |
|                            | communication. With fewer bytes, the messages are unpacked together   |             |                |
|                            | after all of them have arrived.                                       |             |                |
+----------------------------+-----------------------------------------------------------------------+-------------+----------------+
| abort_on_out_of_gpu_memory | If the size of free memory on the GPU is less than the size of a      | Bool        | 0              |
|                            | requested allocation, AMReX will throw amrex::OutOfMemoryError with   |             |                |
|                            | an error describing how much free memory there is and what was        |             |                |
|                            | requested.                                                            |             |                |
+----------------------------+-----------------------------------------------------------------------+-------------+----------------+
| the_arena_is_managed       | Whether :cpp:`The_Arena()` allocates managed memory.                  | Bool        | 0              |
+----------------------------+-----------------------------------------------------------------------+-------------+----------------+
