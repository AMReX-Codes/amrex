.. role:: cpp(code)


Frequently Asked Questions
==========================


**Q.** Why am I getting a segmentation fault after my code runs?

**A.** Do you have :cpp:`amrex::Initialize(); {` and :cpp:`} amrex::Finalize();`
at the beginning and end of your code? For all AMReX commands to function
properly, including to release resources, they need to be contained
between these two curly braces or in a separate function. In the `Initialize
and Finalize`_ section, these commands are discussed in further detail.

.. _`Initialize and Finalize` : https://amrex-codes.github.io/amrex/docs_html/Basics.html#initialize-and-finalize

|

**Q.** I want to use a different compiler with GNU Make to compile AMReX. How do I do this?

**A.** In the file ``amrex/Tools/GNUMake/Make.local`` you can specify your own compile
commands by setting the variables ``CXX``, ``CC``, ``FC``, and ``F90``.
An example can be found at `Specifying your own compiler`_ . Additional
customizations are described in the file, ``amrex/Tools/GNUMake/Make.local.template``.
In the same directory, ``amrex/Tools/GNUMake/README.md`` contains detailed
information on compiler commands.

.. _`Specifying your own compiler` : https://amrex-codes.github.io/amrex/docs_html/BuildingAMReX.html#specifying-your-own-compiler

|

**Q.** I'm having trouble compiling my code.

**A.** AMReX developers have found that running the command ``make clean`` can resolve
many compilation issues.

If you are working in an environment that uses
a module system, please ensure you have the correct modules loaded. Typically, to do this,
type ``module list`` at the command prompt.

|

**Q.** When I profile my code that uses GPUs with ``TINY_PROFILE=TRUE`` or ``PROFILE=TRUE``
my timings are inconsistent.

**A.** Due to the asynchronous nature of GPU execution, profilers might only
measure the runtime on the CPU if there is no explicit synchronization.  For
``TINY_PROFILE``, use the GPU-synchronized macros such as
:cpp:`BL_PROFILE_GPU_SYNC` for selected timers (see :ref:`sec:tiny:gpu_sync`),
or the :cpp:`ParmParse` parameter
``tiny_profiler.device_synchronize_around_region=1`` to synchronize all timers.
Note that this may degrade performance.

|

**Q.** How do I know I am getting the right answer?

**A.** AMReX provides support for verifying output with several tools. To briefly mention a few:

- The :cpp:`print_state` function can be used to output the data of a single cell.
- :cpp:`VisMF::Write` can be used to write MultiFab data to disk that can be viewed with `Amrvis`_.
- :cpp:`amrex::Print()` and :cpp:`amrex::AllPrint()` are useful for printing
  output when using multiple processes or threads as it prevents messages
  from getting mixed up.
- `fcompare`_ compares two plotfiles and reports absolute and relative error.

Additional tools and discussion on this topic is contained
in the section `Debugging`_.

.. _`Debugging`: https://amrex-codes.github.io/amrex/docs_html/Basics.html#debugging

.. _`Amrvis`: https://amrex-codes.github.io/amrex/docs_html/Visualization.html#sec-amrvis

.. _`fcompare`: https://amrex-codes.github.io/amrex/docs_html/Post_Processing.html#fcompare

|

**Q.** What's the difference between :cpp:`Copy` and :cpp:`ParallelCopy` for
:cpp:`MultiFab` data?

**A.** :cpp:`MultiFab::Copy` is for two :cpp:`MultiFab`\ s built with the same
:cpp:`BoxArray` and :cpp:`DistributionMapping`, whereas :cpp:`ParallelCopy`
is for parallel communication of two :cpp:`MultiFab`\ s with different
:cpp:`BoxArray` and/or :cpp:`DistributionMapping`.

|

**Q.** How do I fill ghost cells?

**A.** See `Ghost Cells`_ in the AMReX Source Documentation.

.. _`Ghost Cells`: https://amrex-codes.github.io/amrex/docs_html/Basics.html#ghost-cells

|

**Q.** What's the difference between ``AmrCore`` and ``AmrLevel``? How do
I decide which to use?

**A.** The :cpp:`AmrLevel` class is an abstract base class that holds data
for a single AMR level.  A vector of :cpp:`AmrLevel` is stored in the
:cpp:`Amr` class, which is derived from :cpp:`AmrCore`.  An application code
can derive from :cpp:`AmrLevel` and override functions.  :cpp:`AmrCore`
contains the meta-data for the AMR hierarchy, but it does not contain any
floating point mesh data.  Instead of using :cpp:`Amr`/:cpp:`AmrLevel`, an
application can also derive from :cpp:`AmrCore`.  If you want flexibility,
you might choose the :cpp:`AmrCore` approach, otherwise the :cpp:`AmrLevel`
approach might be easier because it already has a lot of built-in
capabilities that are common for AMR applications.

|

**Q.** For GPU usage, how can I perform explicit host to device and
device to host copies without relying on managed memory?

**A.** Use ``The_Pinned_Arena()`` (See `Memory Allocation`_ in the AMReX
Source Documentation.) and

.. code-block::

 void htod_memcpy (void* p_d, const void* p_h, const std::size_t sz);
 void dtoh_memcpy (void* p_h, const void* p_d, const std::size_t sz);
 void dtoh_memcpy (FabArray<FAB>& dst, FabArray<FAB> const& src, int scomp, int dcomp, int ncomp);
 void htod_memcpy (FabArray<FAB>& dst, FabArray<FAB> const& src, int scomp, int dcomp, int ncomp);

.. _`Memory Allocation`: https://amrex-codes.github.io/amrex/docs_html/GPU.html#memory-allocation

|

**Q.** How do I generate random numbers with AMReX? Can I set the seed?
Are they thread safe with MPI and OpenMP?

**A.** (Thread safe) Yes, :cpp:`amrex::Random()` is thread safe. When OpenMP is on,
each thread will have its own dedicated Random Number Generator that
is totally independent of the others. See :ref:`sec:basics:random` for the
available generators, how to set the seed, and how to draw random numbers
inside a GPU kernel. Note in particular that :cpp:`amrex::Random()` returns a
value in ``[0,1)`` and can therefore return zero; use
:cpp:`amrex::RandomPositive()`, which returns a value in ``(0,1]``, whenever
the result is passed to something singular at zero such as ``std::log``.

|

**Q.** Is Dirichlet boundary condition data loaded into cell-centered, or
face-centered containers? How is it used in AMReX-based codes like MLMG and the
advection routines in AMReX-Hydro?

**A.** In the cell-centered MLMG solver, the Dirichlet boundary data are stored
in containers that have the information of the location of the data.

|

**Q.** How does coarse-grained OpenMP parallelism work in AMReX? How is it
different from the fine-grained approach?

**A.** Our OpenMP strategy is explained in this paper, https://arxiv.org/abs/1604.03570.

|

**Q.** How do I avoid running into the :cpp:`Formal parameter space overflowed` CUDA error
while building complex EB geometries using AMReX implicit functions and CSG functionality?

**A.** AMReX enables logical operations and transformations to assemble basic shapes `Implicit Functions`_
into complex geometries. Each operation results in a more complex type which can eventually overflow the
parameter space (4096 bytes on CUDA 11.4 for instance). To circumvent the problem, explicitly copy the object
to the device and pass a device pointer function object `DevicePtrIF` into the `EB2` function using:

.. code-block::

 using IF_t = decltype(myComplexIF);
 IF_t* dp = (IF_t*)The_Arena()->alloc(sizeof(myComplexIF));
 Gpu::htod_memcpy_async(dp, &myComplexIF, sizeof(IF_t));
 Gpu::streamSynchronize();
 EB2::DevicePtrIF<IF_t> dp_myComplexIF{dp};
 auto gshop = EB2::makeShop(dp_myComplexIF);

.. _`Implicit Functions`: https://amrex-codes.github.io/amrex/docs_html/EB.html#initializing-the-geometric-database

|
|

.. _faq:gpu_aware_mpi_errors:

**Q.** I'm getting errors when running with GPU-aware MPI

**A.** While other problems may exist, here are some things to check.

* If the machine is using Slurm, check the `cgroup.conf` file. If it contains `ConstrainDevices=yes`, then IPC can be impacted, which means bindings such as `--gpu-bind=closest` should not be used. Instead, try `--gpu-bind=none`. See :ref:`sec:gpu:device_selection` for how to assign GPUs to MPI ranks in that case.

* With Open MPI and UCX on AMD GPUs, a run may abort at its first MPI
  communication between two GPUs on the same node, with an error like

  .. code-block:: console

     rocm_ipc_ep.c:153  UCX  ERROR copy error

  followed by ``MPI_ERR_INTERN``. This has been seen on some systems when
  the MPI buffers are in AMReX's main GPU memory arena, which by default
  starts as one large block of GPU memory. Any of the following runtime
  parameters avoids it:

  - Keep the MPI buffers in a separate arena:
    ``amrex.use_separate_comms_arena=1 particles.use_comms_arena=1``.
    Consider also setting :py:data:`amrex.the_comms_arena_init_size` to a
    relatively large value (e.g., ``1e9``).

  - Start the main arena small, so that it grows as needed, e.g.,
    ``amrex.the_arena_init_size=1073741824`` (1 GiB).

  - Turn off GPU-aware MPI with ``amrex.use_gpu_aware_mpi=0``.

.. _`This Slurm issue provides more information`: https://support.schedmd.com/show_bug.cgi?id=17875


More Questions
--------------

If your question was not addressed here, you are encouraged to
search and ask for help on the `AMReX GitHub Discussions`_ page.

.. _`AMReX GitHub Discussions`: https://github.com/AMReX-Codes/amrex/discussions
