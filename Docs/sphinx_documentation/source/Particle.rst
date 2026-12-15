.. role:: cpp(code)
   :language: c++

.. role:: fortran(code)
   :language: fortran


.. _sec:Particles:Particle:

The Particle
============

The particle classes can be used by including the header AMReX_Particles.H. The
most basic particle data structure is the particle itself:

.. highlight:: c++

::

      Particle<3, 2> p;

This is a templated data type, designed to allow flexibility in the number and
type of components that the particles carry. The first template parameter is the
number of extra :cpp:`Real` variables this particle will have (either single or
double precision [1]_), while the second is the number of extra integer
variables.  It is important to note that this is the number of *extra* real and
integer variables; a particle will always have at least :cpp:`AMREX_SPACEDIM` real
components that store the particle's position and one 64-bit integer component that
stores a combination of the particle's unique `id` and `cpu` numbers.

The particle struct is stored such that the :cpp:`Real` components come first
and the integer component second. Additionally, the required particle variables
are stored before the optional ones, for both the real and the integer components.
For example, say we want to define a particle type that stores a mass, three velocity
components, and two extra integer flags. Our particle struct would be declared like:

::

      Particle<4, 2> p;

and the order of the particle components would be (assuming :cpp:`AMREX_SPACEDIM` is 3):
:cpp:`x y z m vx vy vz idcpu flag1 flag2`.  [2]_

The `idcpu` variable stores a combination of the MPI process a particle was generated on
(the `cpu`) and an identification number that is specific to that process (the `id`).
The combination of these numbers is unique across processes. This is done to facilitate
the creation of particle initial conditions in parallel. In storing these
identifying numbers, 39 bits are devoted to the `id`, allowing approximately 550 billion
possible *local* `id` numbers, and 24 bits are used to store the `cpu`, allowing about 16.8 million
unique (MPI) processes.

One bit is devoted to marking a particle valid or invalid. This is often used to remove particles from a
simulation. During :cpp:`Redistribute()`, particles with
invalid ids are removed from the simulation by default, although this behavior is customizable. Particles
with invalid ids are also not written out during plotfile writes or checkpoint / restart operations.
The allowed values for :cpp:`p.id()` are `0` to `2**39 - 1`, and the allowed values for :cpp:`p.cpu()` are
`0` to `2**24 - 1`.

To pack and unpack these numbers, one uses the following syntax:

::

       Particle <0, 0> p;
       p.id() = 1;
       p.cpu() = 0;
       amrex::Print() << p.m_idcpu << "\n"; // 9223372036871553024
       amrex::Print() << p.id() << " " << p.cpu() << "\n"; // 1 0

Setting Particle data
---------------------

The :cpp:`Particle` struct provides a number of methods for getting and setting
a particle's data. For the required particle components, there are special,
named methods. For the "extra" real and integer data, you can use the
:cpp:`rdata` and :cpp:`idata` methods, respectively.

.. highlight:: c++

::

      Particle<2, 2> p;

      p.pos(0) = 1.0;
      p.pos(1) = 2.0;
      p.pos(2) = 3.0;
      p.id() = 1;
      p.cpu()  = 0;

      // p.rdata(0) is the first extra real component, not the
      // first real component overall
      p.rdata(0) = 5.0;
      p.rdata(1) = 5.0;

      // and likewise for p.idata(0);
      p.idata(0) = 17;
      p.idata(1) = -64;

.. _sec:Particles:ParticleContainer:


The ParticleContainer
=====================

One particle by itself is not very useful. To do real calculations, a
collection of particles needs to be defined, and the location of the particles
within the AMR hierarchy (and the corresponding MPI process) needs to be
tracked as the particle positions change. To do this, we provide the
:cpp:`ParticleContainer` class:

::

      using MyParticleContainer = ParticleContainer<3, 2, 4, 4>;
      MyParticleContainer mypc;

Like the :cpp:`Particle` class itself, the :cpp:`ParticleContainer`
class is templated. The first two template parameters have the same meaning as
before: they define the number of each type of variables that the particles in
this container will store. Particles added to the container are stored in the
Array-of-Structs style. In addition, there are two more optional template
parameters that allow the user to specify additional particle variables that
will be stored in Struct-of-Arrays form.

Arrays-of-Structs and Structs-of-Arrays
---------------------------------------

The difference between Array-of-Structs (AoS) and Struct-of-Arrays (SoA) data
is in how the data is laid out in memory. For the AoS data, all the variables
associated with particle 1 are next to each other in memory, followed by all
the variables associated with particle 2, and so on. For variables stored in
SoA style, all the particle data for a given component is next to each other in
memory, and each component is stored in a separate array. For convenience, we
(arbitrarily) refer to the components in the particle struct as particle
*data*, and components stored in the Struct-of-Arrays as particle *attributes*.
See the figure :ref:`below<fig:particles:particle_arrays>` for an illustration.

.. raw:: latex

   \begin{center}

.. _fig:particles:particle_arrays:

.. figure:: ./Particle/particle_arrays.png

   An illustration of how the particle data for a single tile is arranged in
   memory. This particle container has been defined with ``NStructReal =
   1``, ``NStructInt = 2``, ``NArrayReal = 2``, and ``NArrayInt = 2``.
   In this case, each tile in the particle container has five arrays: one with
   the particle struct data, two additional real arrays, and two additional
   integer arrays.  In the tile shown, there are only 2 particles. We have
   labeled the extra real data member of the particle struct to be
   ``mass``, while the extra integer members of the particle struct are
   labeled ``p``, and ``s``, for "phase" and "state". The variables in
   the real and integer arrays are labeled ``foo``, ``bar``, ``l``,
   and ``n``, respectively. We have assumed that the particles are double
   precision.

.. raw:: latex

   \end{center}

.. attention::

   The ability to store particle data in AoS form is provided for backward
   compatibility and convenience; however, for performance reasons, whether
   targeting CPU or GPU execution, we recommend storing extra particle variables in SoA form.
   Additionally, starting in AMReX version 23.05, the ability to store *all* particle
   data, including the particle positions and `idcpu` numbers, is provided via the
   :cpp:`amrex::ParticleContainerPureSoA` class. Details on using pure SoA particles
   are provided in the section on :ref:`sec:Particles:PureSoA`.

Constructing ParticleContainers
-------------------------------

A particle container is always associated with a particular set of AMR grids
and a particular set of DistributionMaps that describes which MPI processes
those grids live on.  For example, if you only have one level, you can define a
:cpp:`ParticleContainer` to store particles on that level using the following
constructor:

.. highlight:: c++

::

        ParticleContainer (const Geometry            & geom,
                           const DistributionMapping & dmap,
                           const BoxArray            & ba);

Or, if you have multiple levels, you can use following constructor instead:

.. highlight:: c++

::

        ParticleContainer (const Vector<Geometry>            & geom,
                           const Vector<DistributionMapping> & dmap,
                           const Vector<BoxArray>            & ba,
                           const Vector<int>                 & rr);

The `MultiLevel`_ tutorial uses this constructor on a two-level hierarchy.
It initializes and redistributes particles across the levels, deposits them
on every level with the multi-level :cpp:`ParticleToMesh` from
``AMReX_AmrParticles.H``, and regrids a level.

.. _`MultiLevel`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html#particles-multilevel

Note the set of grids used to define the :cpp:`ParticleContainer` doesn't have
to be the same set used to define the simulation's mesh data. However, it is
often desirable to have the two hierarchies track each other. If you are using
an :cpp:`AmrCore` class in your simulation (see the Chapter on
:ref:`Chap:AmrCore`), you can achieve this by using the
:cpp:`AmrParticleContainer` class. The constructor for this class takes a
pointer to your AmrCore derived class, instead:

.. highlight:: c++

::

      AmrTracerParticleContainer (AmrCore* amr_core);

In this case, the :cpp:`Vector<BoxArray>` and :cpp:`Vector<DistributionMap>`
used by your :cpp:`ParticleContainer` will be updated automatically to match
those in your :cpp:`AmrCore`.

The ParticleTile
----------------

The :cpp:`ParticleContainer` stores the particle data in a manner prescribed by
the set of AMR grids used to define it. Local particle data is always stored in
a data structure called a :cpp:`ParticleTile`, which contains a mixture of AoS
and SoA components as described above. The tiling behavior of :cpp:`ParticleTile`
is determined by the parameter ``particles.do_tiling``:

-  If ``particles.do_tiling=0``, then there is always exactly one
   :cpp:`ParticleTile` per grid. This is equivalent to setting a very large
   ``particles.tile_size`` in each direction.

-  If ``particles.do_tiling=1``, then each grid can have multiple
   :cpp:`ParticleTile` objects associated with it based on the
   ``particles.tile_size`` parameter.

The AMR grid to which a particle is assigned is determined by examining its
position and binning it, using the domain left edge as an offset. By default,
a particle is assigned to
the finest level that contains its position, although this behavior can be
tweaked if desired.


.. note::

   :cpp:`ParticleTile` data tiling with :ref:`MFIter<sec:basics:mfiter>` behaves differently than mesh
   data. With mesh data, the tiling is strictly logical; the data is laid out in
   memory the same way whether tiling is turned on or off.
   With particle data, however, the particles are actually stored in different
   arrays when tiling is enabled. As with mesh data, the particle tile size can be
   tuned so that an entire tile's worth of particles will fit into a cache line at
   once.


Redistribute
------------

Once the particles move, their data may no longer be in the right place in the
container. They can be reassigned by calling the :cpp:`Redistribute()` method
of :cpp:`ParticleContainer`.  After calling this method, all the particles will
be moved to their proper places in the container, and all invalid particles
(particles with id set to :cpp:`-1`) will be removed. All the MPI communication
needed to do this happens automatically.

For short-range particle motion, :cpp:`Redistribute` can use a local communication
algorithm. The overload with a boolean local flag accepts :cpp:`IntVect` values
for both :cpp:`nGrow` and the maximum number of cells a particle may have moved.
Set the local flag to :cpp:`true` only when every particle has moved no more than
the supplied cell count in each direction since the last :cpp:`Redistribute()`
call. Use the global algorithm after initialization, regridding, load balancing,
or any update that may send particles arbitrarily far.

On CPU builds, local :cpp:`Redistribute()` can use a level-0 mask to speed up
particle-to-grid lookup for short moves. AMReX bypasses this mask for multi-level
redistribution and when the estimated mask storage is too large; in those cases,
the local MPI communication algorithm can still be used while particle lookup
falls back to a box search. The mask policy can be controlled with
``particles.redistribute_use_mask``, ``particles.redistribute_mask_max_ratio``,
and ``particles.redistribute_mask_max_bytes``.

On a single process with a single level, box and tile, no particle can move to
another box. :cpp:`Redistribute()` then works in place: it shifts particles
periodically and removes those that left the domain, together with the invalid
ones (unless :cpp:`remove_negative` is :cpp:`false`), without building
communication buffers. The result is the same as that of the full algorithm.
This can be turned off with ``particles.redistribute_early_out = 0``.

Application codes will likely want to create their own derived
ParticleContainer class that specializes the template parameters and adds
additional functionality, like setting the initial conditions, moving the
particles, etc. See the `particle tutorials`_ for examples of this.
.. _`particle tutorials`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html

.. _sec:Particles:Initializing:

Initializing Particle Data
==========================

In the following code snippet, we demonstrate how to set particle initial
conditions for both SoA and AoS data. We loop over all the tiles using
:cpp:`MFIter`, and add as many particles as we want to each one. We get each
tile with :cpp:`DefineAndReturnParticleTile`, which creates the tile if it
does not exist yet and sets it up for every component of the container,
including any :ref:`components added at runtime <sec:Particles:Runtime>`.
Indexing the map of tiles returned by :cpp:`GetParticles`, for example
:cpp:`GetParticles(lev)[std::make_pair(mfi.index(), mfi.LocalTileIndex())]`,
creates and sets up a tile in the same way.

.. highlight:: c++

::


    for (MFIter mfi = MakeMFIter(lev); mfi.isValid(); ++mfi) {

        // ``particles'' starts off empty
        auto& particles = DefineAndReturnParticleTile(lev, mfi);

        ParticleType p;
        p.id()   = ParticleType::NextID();
        p.cpu()  = ParallelDescriptor::MyProc();
        p.pos(0) = ...
        etc...

        // AoS real data
        p.rdata(0) = ...
        p.rdata(1)  = ...

        // AoS int data
        p.idata(0) = ...
        p.idata(1) = ...

        // Particle real attributes (SoA)
        std::array<double, 2> real_attribs;
        real_attribs[0] = ...
        real_attribs[1] = ...

        // Particle int attributes (SoA)
        std::array<int, 2> int_attribs;
        int_attribs[0] = ...
        int_attribs[1]  = ...

        particles.push_back(p);
        particles.push_back_real(real_attribs);
        particles.push_back_int(int_attribs);

        // ... add more particles if desired ...
      }

Often, it makes sense to have each process only generate particles that it
owns, so that the particles are already in the right place in the container.
In general, however, users may need to call :cpp:`Redistribute()` after adding
particles, if the processes generate particles they don't own (for example, if
the particle positions are perturbed from the cell centers and thus end up
outside their parent grid).

.. note::

   The above code snippet, which successively calls :cpp:`push_back` on the particle
   vectors, assumes you have compiled AMReX for CPU execution.
   For GPU codes, one can either generate particles on the host and copy them
   to the device, or generate the particles directly on the GPU. For the first
   approach, please see the sample code `here <https://github.com/AMReX-Codes/amrex/blob/development/Tests/Particles/Redistribute/main.cpp#L81>`__.
   For an example of generating particles in each cell directly on the GPU,
   please see the `ElectrostaticPIC`_ tutorial.

.. _sec:Particles:Runtime:

Adding particle components at runtime
=====================================

In addition to the components specified as template parameters, you can also
add additional :cpp:`Real` and :cpp:`int` components at runtime. These components
will be stored in Struct-of-Array style. To add a runtime component, use the
:cpp:`AddRealComp` and :cpp:`AddIntComp` methods of :cpp:`ParticleContainer`, like so:

.. highlight:: c++

::


    const bool communicate_this_comp = true;
    for (int i = 0; i < num_runtime_real; ++i)
    {
        AddRealComp(communicate_this_comp);
    }
    for (int i = 0; i < num_runtime_int; ++i)
    {
        AddIntComp(communicate_this_comp);
    }

Runtime-added components can be accessed like regular Struct-of-Array data.
The new components will be added at the end of the compile-time defined ones.

You can also set the number of runtime components directly with
:cpp:`ResizeRuntimeRealComp(new_size, communicate)` and
:cpp:`ResizeRuntimeIntComp(new_size, communicate)`. Components added this way
get the same default names as :cpp:`AddRealComp()` and :cpp:`AddIntComp()`
(``real_compN`` and ``int_compN``), and an exception is thrown if one of these
names is already in use. Shrinking removes the last runtime components together
with their names.

A tile created with :cpp:`DefineAndReturnParticleTile`, or by indexing the map
returned by :cpp:`GetParticles` (for example,
:cpp:`GetParticles(lev)[std::make_pair(grid, tile)]`, or
:cpp:`GetParticles(lev).try_emplace(key)`), has storage for all the runtime
components that have been added to the container, as in the section on
:ref:`initializing particle data <sec:Particles:Initializing>`. A tile added to
that map from an existing tile, for example with :cpp:`insert` or
:cpp:`emplace`, is added as it is given.

The map of tiles of a level is a :cpp:`std::map` with an allocator that sets up
the tiles it creates. Its type is :cpp:`ParticleContainer::ParticleLevel`. Refer
to it by that name or with :cpp:`auto`, not as
:cpp:`std::map<std::pair<int,int>, ParticleTileType>`, which is a different
type.

The map of a level belongs to its container. You can swap or assign it with a
map of the same container, or with a temporary, for example to set its tiles
aside and put them back later:

.. highlight:: c++

::

    using ParticleLevel = MyParticleContainer::ParticleLevel;

    ParticleLevel tmp;
    std::swap(tmp, pc.GetParticles(lev)); // tmp now holds the tiles
    // ...
    pc.GetParticles(lev) = std::move(tmp); // put them back

Tiles created afterwards in the map of :cpp:`pc` still have all of the
components of :cpp:`pc`. Do not swap or assign the maps of two different
containers, even if they have the same components: the tiles would not match the
container they end up in, and would refer to the component names of the other
container. Debug builds abort if this is tried. To move particles from one
container to another, use :cpp:`addParticles` or :cpp:`copyParticles` instead. To
make a container with the same components as an existing one, for example
with a different allocator or memory arena, use :cpp:`make_alike`:

::

    auto tmp = pc.make_alike<amrex::PolymorphicArenaAllocator>();
    tmp.SetArena(amrex::The_Pinned_Arena());
    tmp.copyParticles(pc, true);

For a container with a :cpp:`PolymorphicArenaAllocator`, a tile created by
indexing the map before :cpp:`SetArena` has been called gets its components,
but uses the container's arena only once it is defined with it, for example by
:cpp:`DefineAndReturnParticleTile` or :cpp:`Redistribute`. The exception is a
:cpp:`ParticleContainerRTSoA`: a tile created by indexing its map before
:cpp:`SetArena` has been called has no components at all, so call
:cpp:`SetArena` before creating any tiles.

Every component of a tile must hold one value per particle. :cpp:`push_back(p)`
and the array overloads of :cpp:`push_back_real` and :cpp:`push_back_int` only
add the components given as template parameters, so also add a value for each
runtime component, or resize the tile once you are done adding particles:

.. highlight:: c++

::


   for(MFIter mfi = MakeMFIter(lev); mfi.isValid(); ++mfi)
   {
       auto& particle_tile = DefineAndReturnParticleTile(lev, mfi);

       // for each particle you add...
       for (...) {
           // add the particle as above...
           particle_tile.push_back(p);
           particle_tile.push_back_real(real_attribs);
           particle_tile.push_back_int(int_attribs);
           // ... then add one value for each of its runtime components
           for (int i = 0; i < NumRuntimeRealComps(); ++i) {
               particle_tile.push_back_real(NArrayReal + i, 0.0);
           }
           for (int i = 0; i < NumRuntimeIntComps(); ++i) {
               particle_tile.push_back_int(NArrayInt + i, 0);
           }
       }

       // ... or, instead of the two inner loops over runtime components,
       // size all components once after the particles are added
       // (the new runtime values are not initialized)
       // particle_tile.resize(particle_tile.numParticles());
   }

The built-in initialization routines of :cpp:`ParticleContainer`, such as
:cpp:`InitRandom`, :cpp:`InitOnePerCell` and :cpp:`InitFromAsciiFile`, set the
runtime components of the particles they create to zero.

.. _sec:Particles:Iterating:

Iterating over Particles
========================

To iterate over the particles on a given level in your container, you can use
the :cpp:`ParIter` class, which comes in both const and non-const flavors. For
example, to iterate over all the AoS data:

.. highlight:: c++

::


    using MyParConstIter = MyParticleContainer::ParConstIterType;
    for (MyParConstIter pti(pc, lev); pti.isValid(); ++pti) {
        const auto& particles = pti.GetArrayOfStructs();
        for (const auto& p : particles) {
            // do stuff with p...
        }
    }

The outer loop will execute once every grid (or tile, if tiling is enabled)
*that contains particles*; grids or tiles that don't have any particles will be
skipped. You can also access the SoA data using the :math:`ParIter` as follows:

.. highlight:: c++

::


    using MyParIter = MyParticleContainer::ParIterType;
    for (MyParIter pti(pc, lev); pti.isValid(); ++pti) {
        auto& particle_attributes = pti.GetStructOfArrays();
        RealVector& real_comp0 = particle_attributes.GetRealData(0);
        IntVector&  int_comp1  = particle_attributes.GetIntData(1);
        for (int i = 0; i < pti.numParticles; ++i) {
            // do stuff with your SoA data...
        }
    }


.. _sec:Particles:Fortran:

Passing particle data into Fortran routines
===========================================

Because the AMReX particle struct is a Plain-Old-Data type, it is interoperable
with Fortran when the :fortran:`bind(C)` attribute is used. It is therefore
possible to pass a grid or tile worth of particles into fortran routines for
processing, instead of iterating over them in C++. You can also define a
Fortran derived type that is equivalent to C struct used for the particles. For
example:

.. highlight:: fortran

::


        use amrex_fort_module, only: amrex_particle_real
        use iso_c_binding ,    only: c_int

        type, bind(C)  :: particle_t
           real(amrex_particle_real) :: pos(3)
           real(amrex_particle_real) :: vel(3)
           real(amrex_particle_real) :: acc(3)
           integer(c_int64_t) :: idcpu
        end type particle_t

is equivalent to a particle struct you get with :cpp:`Particle<6, 0>`. Here,
:fortran:`amrex_particle_real` is either single or doubled precision, depending
on whether ``USE_SINGLE_PRECISION_PARTICLES`` is ``TRUE`` or not. We recommend
always using this type in Fortran routines that work on particle data to avoid
hard-to-debug incompatibilities between floating point types.

.. _sec:Particles:PureSoA:

Pure Struct-of-Array Particles
------------------------------

Beginning with AMReX version 24.05, the requirement that the particle positions
and ids be stored in AoS form has been lifted. Users can now use the class
:cpp:`amrex::ParticleContainerPureSoA`, which stores all components in SoA form.
When using data layout, it is assumed that the first :cpp:`AMREX_SPACEDIM` :cpp:`Real`
components store the particle position variables, which are used internally to map
particle coordinates to grids and cells.

For the most part, functions that work on the standard :cpp:`ParticleContainer` will
also work on :cpp:`ParticleContainerPureSoA`. :cpp:`ParticleTile` can be used to access
the underlying :cpp:`StructOfArrays`, which can be used as before. However, it is
particularly convenient to use the :cpp:`[]` operator of :cpp:`ParticleTileData`, which
allows the same code to work with both AoS and pure SoA particles. For example, within
a ``ParIter`` loop, one can do:

.. highlight:: c++

::

    // Iterating over SoA Particles
    ParticleTileDataType ptd = pti.GetParticleTile().getParticleTileData();

    ParallelFor( np, [=] AMREX_GPU_DEVICE (long ip)
    {
        ParticleType p = ptd[ip];  // p will be a different type for AoS and pure SoA
        // use p.pos(0), p.id(), etc.
    }

In this way, code can be written that is agnostic as to the data layout. For more examples
of pure SoA particles, please see the SOA tests in :cpp:`amrex/Tests/Particles/`, or refer
to `WarpX <https://github.com/BLAST-WarpX/warpx>`_, `Hipace++ <https://github.com/Hi-PACE/hipace>`_, or `ImpactX <https://github.com/BLAST-ImpactX/impactx>`_, which use this type of particle container.

.. _sec:Particles:Reductions:

Particle Reductions
===================

AMReX provides functions to compute reductions (sums, minima, maxima, and
logical and/or) over the particles in a :cpp:`ParticleContainer`, on CPUs and
GPUs alike. The simple entry points :cpp:`amrex::ReduceSum`,
:cpp:`amrex::ReduceMin`, :cpp:`amrex::ReduceMax`,
:cpp:`amrex::ReduceLogicalAnd` and :cpp:`amrex::ReduceLogicalOr` reduce a
single quantity computed per particle by a user-provided callable. The general
:cpp:`amrex::ParticleReduce` computes many reductions in a single pass over
the particles, combining :cpp:`amrex::ReduceOps` (e.g., several sums, minima
and maxima at once) into one :cpp:`amrex::ReduceData` result tuple.

The per-particle callable can take the particle in several forms: the most
efficient one takes a :cpp:`ConstParticleTileData` and the particle index,
which reads the particle components directly from the underlying (SoA) arrays:

.. highlight:: c++

::

    using ConstPTDType = typename PC::ConstPTDType;
    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpMin, amrex::ReduceOpMax> reduce_ops;
    auto r = amrex::ParticleReduce<amrex::ReduceData<amrex::Real, amrex::Real, int>> (
                 pc, [=] AMREX_GPU_DEVICE (const ConstPTDType& ptd, const int i) noexcept
                               -> amrex::GpuTuple<amrex::Real, amrex::Real, int>
             {
                 const amrex::Real a = ptd.rdata(1)[i];
                 const amrex::Real b = ptd.rdata(2)[i];
                 const int c = ptd.idata(1)[i];
                 return {a, b, c};
             }, reduce_ops);

On CPUs, the particles of a tile are reduced into several partial results, so
that the loop over the particles vectorizes. Floating-point sums can therefore
differ in the last bits from a sequential sum. The logical reductions may not
call the callable for all particles once their result is known.

Note that no MPI reduction is performed at the end of these operations. Call
the reductions in :cpp:`ParallelDescriptor` manually if you want that behavior.

.. _sec:Particles:SIMDReductions:

SIMD-Vectorized Particle Reductions
-----------------------------------

When AMReX is compiled with SIMD support (CMake option ``AMReX_SIMD=ON``, see
:ref:`sec:build:cmake`), the entry points :cpp:`amrex::ParticleReduceSIMD`,
:cpp:`amrex::ReduceSumSIMD`, :cpp:`amrex::ReduceMinSIMD` and
:cpp:`amrex::ReduceMaxSIMD` evaluate the reduction vectorized over ``WIDTH``
particles at a time, using SIMD registers as accumulators. The same user code
compiles and runs unchanged in every configuration:

* ``AMReX_SIMD=ON`` (CPU): vectorized main loop plus a scalar remainder loop,
* ``AMReX_SIMD=OFF`` (CPU): a scalar loop, semantically identical to
  :cpp:`amrex::ParticleReduce`,
* GPU builds: the regular device reduction.

The callable is invoked as :cpp:`f(ptd, si)` where ``si`` is an
:cpp:`amrex::SIMDindex`. Write it generically over the index type and load
particle components with :cpp:`amrex::simd::load_1d`, which returns a SIMD
register in the vectorized main loop and a scalar value otherwise:

.. highlight:: c++

::

    #include <AMReX_ParticleReduceSIMD.H>

    using ConstPTDType = typename PC::ConstPTDType;
    amrex::ReduceOps<amrex::ReduceOpSum, amrex::ReduceOpMin> reduce_ops;
    auto r = amrex::ParticleReduceSIMD<amrex::ReduceData<amrex::ParticleReal, amrex::ParticleReal>> (
                 pc, [=] AMREX_GPU_DEVICE (const ConstPTDType& ptd, auto si) noexcept
             {
                 auto const a = amrex::simd::load_1d(ptd.rdata(1), si);
                 auto const w = amrex::simd::load_1d(ptd.rdata(2), si);
                 return amrex::makeTuple(a * w, a);
             }, reduce_ops);

For CUDA builds, note that extended device lambdas have nvcc-version
dependent restrictions on generic (``auto``) parameters and a small functor with
a templated :cpp:`operator()` is the most portable form of the kernel.

The SIMD width can be chosen explicitly via the ``WIDTH`` template parameter
(e.g., :cpp:`ParticleReduceSIMD<RD, 8>`). It defaults to the native SIMD
register width for :cpp:`amrex::ParticleReal`, which is a good default in
practice, in particular for kernels with many reduction components.

Two differences from :cpp:`amrex::ParticleReduce` to be aware of:

* Only :cpp:`ReduceOpSum`, :cpp:`ReduceOpMin` and :cpp:`ReduceOpMax` are
  supported (enforced at compile time).
* SIMD sum reductions reassociate floating-point additions (per-lane partial
  sums plus a final horizontal fold), so results can differ from the scalar
  evaluation order by rounding. In particular,
  :cpp:`amrex::system::regtest_reduction` is not honored by the SIMD path,
  use the scalar entry points when bitwise reproducible regression data is
  required.

Under the hood, :cpp:`amrex::ParticleReduceSIMD` evaluates each particle tile
with :cpp:`amrex::evalReduceSIMD<WIDTH>(n, reduce_data, f, reduce_ops)`, the
SIMD analogue of the element loop in :cpp:`ReduceOps::eval`. This engine is
not particle-specific: it can be used directly to reduce over any indexed
range on the host, with the same single-source callable contract (``f(si)``
with an :cpp:`amrex::SIMDindex`, provided by ``AMReX_ReduceSIMD.H``). See
``Tests/SIMD`` for a small stand-alone example with a mixed-type tuple.

For a complete example, including a benchmark against the scalar entry
points, see ``Tests/Particles/ParticleReduceSIMD``.

.. _sec:Particles:Interacting:

Interacting with Mesh Data
==========================

It is common to want to have the mesh communicate information to the particles
and vice versa. For example, in Particle-in-Cell calculations, the particles
deposit their charges onto the mesh, and later, the electric fields computed on
the mesh are interpolated back to the particles.

To help perform these sorts of operations, we provide the :cpp:`ParticleToMesh`
and :cpp:`MeshToParticles` functions. These functions operate on an entire
:cpp:`ParticleContainer` at once, interpolating data back and forth between
an input :cpp:`MultiFab`. A user-provided lambda function is passed in that
specifies the kind of interpolation to perform. Any needed parallel communication
(from particles that contribute some of their weight to guard cells, for example)
is performed internally. Additionally, these methods support both a single-grid
(the particles and the mesh use the same boxes and distribution mappings) and dual-grid
(the particles and mesh have different layouts) formalism. In the latter case,
the needed parallel communication is also performed internally.

We show examples of these types of operations below. The first snippet shows
how to deposit a particle quantity from the first real component of the particle
data to the first component of a :cpp:`MultiFab` using linear interpolation.

.. highlight:: c++

::


  const auto plo = geom.ProbLoArray();
  const auto dxi = geom.InvCellSizeArray();
  amrex::ParticleToMesh(myPC, partMF, 0,
                        [=] AMREX_GPU_DEVICE (const MyParticleContainer::ParticleTileType::ConstParticleTileDataType& ptd, int i,
                                              amrex::Array4<amrex::Real> const& rho)
      {
          auto p = ptd[i];
          ParticleInterpolator::Linear interp(p, plo, dxi);

          interp.ParticleToMesh(p, rho, 0, 0, 1,
                      [=] AMREX_GPU_DEVICE (const MyParticleContainer::ParticleType& part, int comp)
                      {
                          return part.rdata(comp);
                      });
      });

The inverse operation, in which the particles communicate data *to* the mesh,
is quite similar:

.. highlight:: c++

::


  amrex::MeshToParticle(myPC, acceleration, 0,
      [=] AMREX_GPU_DEVICE (MyParticleContainer::ParticleType& p,
                            amrex::Array4<const amrex::Real> const& acc)
      {
          ParticleInterpolator::Linear interp(p, plo, dxi);

          interp.MeshToParticle(p, acc, 0, 1+AMREX_SPACEDIM, AMREX_SPACEDIM,
                  [=] AMREX_GPU_DEVICE (amrex::Array4<const amrex::Real> const& arr,
                                        int i, int j, int k, int comp)
                  {
                      return arr(i, j, k, comp);  // no weighting
                  },
                  [=] AMREX_GPU_DEVICE (MyParticleContainer::ParticleType& part,
                                        int comp, amrex::Real val)
                  {
                      part.rdata(comp) += ParticleReal(val);
                  });
      });

In this case, we linearly interpolate `AMREX_SPACEDIM` values starting from the 0th
component of the input :cpp:`MultiFab` to the particles, writing them starting at
particle component 1. Note that :cpp:`ParticleInterpolator::MeshToParticle` takes *two*
lambda functions, one that generates the particle quantity to interpolate and another
that shows how to update the mesh value.

Finally, the snippet below shows how to use this function to simply count the number
of particles in each cell (i.e. to deposit using "nearest neighbor" interpolation)

.. highlight:: c++

::

     amrex::ParticleToMesh(myPC, partiMF, 0,
      [=] AMREX_GPU_DEVICE (const MyParticleContainer::SuperParticleType& p,
                            amrex::Array4<int> const& count)
      {
          ParticleInterpolator::Nearest interp(p, plo, dxi);

          interp.ParticleToMesh(p, count, 0, 0, 1,
              [=] AMREX_GPU_DEVICE (const MyParticleContainer::ParticleType& /*p*/, int /*comp*/) -> int
              {
                  return 1;  // just count the particles per cell
              });
      });

For more examples of interacting with mesh data, we refer readers to
the `ParticleMesh`_ tutorial, or, for a complete example of an electrostatic
PIC calculation, to the `ElectrostaticPIC`_ tutorial.

.. _`ParticleMesh`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html#particles-particlemesh

.. _`ElectrostaticPIC`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html#particles-electrostaticpic

.. _sec:Particles:ShortRange:

Short Range Forces
==================

In a PIC calculation, the particles don't interact with each other directly;
they only see each other through the mesh. An alternative use case is particles
that exert short-range forces on each other. In this case, beyond some cut-off
distance, the particles don't interact with each other and therefore don't need
to be included in the force calculation. Our approach to these kind of
particles is to fill "neighbor buffers" on each tile that contain copies of the
particles on neighboring tiles that are within some number of cells :math:`N_g`
of the tile boundaries. See :numref:`fig:particles:neighbor_particles`, below
for an illustration. By choosing the number of ghost cells to match the
interaction radius of the particles, you can capture all of the neighbors that
can possibly influence the particles in the valid region of the tile. The
forces on the particles on different tiles can then be computed independently
of each other using a variety of methods.

.. raw:: latex

   \begin{center}

.. _fig:particles:neighbor_particles:

.. figure:: ./Particle/neighbor_particles.png
   :width: 75.0%

   An illustration of filling neighbor particles for short-range force
   calculations. Here, we have a domain consisting of one :math:`32 \times 32`
   grid, broken up into :math:`8 \times 8` tiles. The number of ghost cells is
   taken to be :math:`1`.  For the tile in green, particles on other tiles in
   the entire shaded region will be copied and packed into the green tile's
   neighbor buffer. These particles can then be included in the force
   calculation. If the domain is periodic, particles in the grown region for
   the blue tile that lie on the other side of the domain will also be copied,
   and their positions will be modified so that a naive distance calculation
   between valid particles and neighbors will be correct.

.. raw:: latex

   \end{center}

For a :cpp:`ParticleContainer` that does this neighbor finding, please see
:cpp:`NeighborParticleContainer` in
``amrex/Src/Particle/AMReX_NeighborParticles.H``. The
:cpp:`NeighborParticleContainer` has additional methods called :cpp:`fillNeighbors()`
and :cpp:`clearNeighbors()` that fill the :cpp:`neighbors` data structure with
copies of the proper particles. A tutorial that uses these features is
available at `NeighborList`_. For example, a function
:cpp:`void MDParticleContainer:computeForces()` can compute the forces on a
given tile via direct summation over the real and neighbor particles, as
follows:

.. _`NeighborList`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html#particles-neighborlist

.. highlight:: c++

::


    void MDParticleContainer::computeForces()
    {
        BL_PROFILE("MDParticleContainer::computeForces");

        const int lev = 0;
        const Geometry& geom = Geom(lev);
        auto& plev  = GetParticles(lev);

        for(MFIter mfi = MakeMFIter(lev); mfi.isValid(); ++mfi)
        {
            int gid = mfi.index();
            int tid = mfi.LocalTileIndex();
            auto index = std::make_pair(gid, tid);

            auto& ptile = plev[index];
            auto& aos   = ptile.GetArrayOfStructs();
            const size_t np = aos.numParticles();

            auto nbor_data = m_neighbor_list[lev][index].data();
            ParticleType* pstruct = aos().dataPtr();

           // now we loop over the neighbor list and compute the forces
            AMREX_FOR_1D ( np, i,
            {
                ParticleType& p1 = pstruct[i];
                p1.rdata(PIdx::ax) = 0.0;
                p1.rdata(PIdx::ay) = 0.0;
                p1.rdata(PIdx::az) = 0.0;

                for (const auto& p2 : nbor_data.getNeighbors(i))
                {
                    Real dx = p1.pos(0) - p2.pos(0);
                    Real dy = p1.pos(1) - p2.pos(1);
                    Real dz = p1.pos(2) - p2.pos(2);

                    Real r2 = dx*dx + dy*dy + dz*dz;
                    r2 = amrex::max(r2, Params::min_r*Params::min_r);

                    if (r2 > Params::cutoff*Params::cutoff) return;

                    Real r = sqrt(r2);

                    Real coef = (1.0 - Params::cutoff / r) / r2;
                    p1.rdata(PIdx::ax) += coef * dx;
                    p1.rdata(PIdx::ay) += coef * dy;
                    p1.rdata(PIdx::az) += coef * dz;
                }
            });
        }
    }


Doing a direct :math:`N^2` summation over the
particles on a tile is avoided by binning the particles by cell and building a neighbor
list.  The data structure used to represent
the neighbor lists is illustrated in :numref:`fig:particles:neighbor_list`.

.. raw:: latex

   \begin{center}

.. _fig:particles:neighbor_list:

.. figure:: ./Particle/neighbor_list.png

   : An illustration of the neighbor list data structure used by AMReX. The
   list for each tile is represented by an array of integers. The first number
   in the array is the number of real (i.e., not in the neighbor buffers)
   collision partners for the first particle on this tile, while the second is
   the number of collision partners from nearby tiles in the neighbor buffer.
   Based on the number of collision partners, the next several entries are the
   indices of the collision partners in the real and neighbor particle arrays,
   respectively. This pattern continues for all the particles on this tile.

.. raw:: latex

   \end{center}

This array can then be used to compute the forces on all the particles in one
scan. Users can define their own :cpp:`NeighborParticleContainer` subclasses
that have their own collision criteria by overloading the virtual
:cpp:`check_pair` function.

After the particles have moved, :cpp:`updateNeighbors()` refreshes the neighbor
buffers. On the CPU, the refresh of a ghost that stays on the same rank copies
every component by default, including the runtime components that are not
flagged for ghost communication with :cpp:`setRealCommComp()` and
:cpp:`setIntCommComp()`, whereas the MPI path sends only the flagged ones.
:cpp:`setGhostCopyMasked(true)` makes the same-rank refresh copy only the
flagged components too. If the particles carry per-body slot arrays, such as
the contact history of a discrete element code, :cpp:`setGhostSlotGroup()`
declares them (the number of slots, the runtime components that hold the keys,
and the blocks of payload) so that only the occupied slots are copied. A slot
is empty when both of its keys are -1. The default is to copy everything.

Several more options make the rest of the exchange lighter on the CPU. None of
them changes which ghosts there are, their values or their order, they are all
off by default, and a change takes effect at the next :cpp:`fillNeighbors()`.
An option that cannot be used for the particles at hand is ignored.
:cpp:`setGhostMpiMasked(true)` makes the MPI path skip the payload of the empty
slots when it packs and unpacks a ghost (it needs the masked copy and a slot
group). :cpp:`setGhostBatched(true)` packs and unpacks one component at a time
for all the ghosts of a message, instead of one ghost at a time (it needs the
masked MPI path, particles stored as an array of structures without extra
compile-time components, and one thread per rank). :cpp:`setGhostCompact(true)`
sends a ghost as a head of fixed size followed by the payload of its occupied
slots only, and sends only the used part of each message (it needs the batched
records, one thread per rank and no inverse tags).
:cpp:`setGhostPersistentRecv(true)` keeps the receive buffer and the lists of
components between the updates that follow a rebuild,
:cpp:`setGhostDirect(true)` writes the ghosts of an update straight into the
particle tiles instead of through the staging tiles (not with inverse tags),
and :cpp:`setGhostIsend(true)` posts the sends without blocking and waits for
them together with the receives.

.. _`Neighbor List`: https://amrex-codes.github.io/amrex/tutorials_html/Particles.html#particles-neighborlist

.. _sec:Particles:IO:

Particle I/O
============

AMReX provides routines for writing particle data to disk for analysis,
visualization, and for checkpoint / restart. The most important methods are the
:cpp:`WritePlotFile`, :cpp:`Checkpoint`, and :cpp:`Restart` methods of
:cpp:`ParticleContainer`, which all use a parallel-aware binary file format for
reading and writing particle data on a grid-by-grid basis. These methods are
designed to complement the functions in AMReX_PlotFileUtil.H for performing
mesh data I/O. For example:

.. highlight:: c++

::

    WriteMultiLevelPlotfile("plt00000", output_levs, GetVecOfConstPtrs(output),
                            varnames, geom, 0.0, level_steps, outputRR);
    pc.Checkpoint("plt00000", "particle0");


will create a plotfile called "plt00000" and write the mesh data in :cpp:`output` to it, and then write the particle data in a subdirectory called "particle0". There is also the :cpp:`WriteAsciiFile` method, which writes the particles in a human-readable text format. This is mainly useful for testing and debugging.

The binary file format is readable by either :cpp:`yt` or :cpp:`ParaView`. See the chapter on :ref:`Chap:Visualization` for more information on visualizing AMReX datasets, including those with particles.

Input parameters
================

.. _sec:Particles:parameters:

There are several runtime parameters users can set in their :cpp:`inputs` files that control the
behavior of the AMReX particle classes. These are summarized below. They should be preceded by
"particles" in your inputs deck.

The first set of parameters concerns the tiling capability of the ParticleContainer. If you are seeing poor performance
with OpenMP, the first thing to look at is whether there are enough tiles available for each thread to work on.

+-------------------+-----------------------------------------------------------------------+-------------+-------------+
|                   | Description                                                           |   Type      | Default     |
+===================+=======================================================================+=============+=============+
| do_tiling         | Whether to use tiling for particles. Should be on when using OpenMP,  | Bool        | false       |
|                   | and off when running on GPUs.                                         |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+
| tile_size         | If tiling is on, the maximum tile_size in each direction              | Ints        | 1024000,8,8 |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+

The next set concerns runtime parameters that control particle I/O. Parallel file systems tend not to like it when
too many MPI tasks touch the disk at once. Additionally, performance can degrade if all MPI tasks try writing to the
same file, or if too many small files are created. In general, the "correct" values of these parameters will depend on the
size of your problem (i.e., number of boxes, number of MPI tasks), as well as the system you are using. If you are experiencing
problems with particle I/O, you could try varying some or all of these parameters.

+-------------------+-----------------------------------------------------------------------+-------------+-------------+
|                   | Description                                                           |   Type      | Default     |
+===================+=======================================================================+=============+=============+
| particles_nfiles  | How many files to use when writing particle data to plt directories   | Int         | 1024        |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+
| nreaders          | How many MPI tasks to use as readers when initializing particles      | Ints        | 64          |
|                   | from binary files.                                                    |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+
| nparts_per_read   | How many particles each task should read from said files before       | Ints        | 100000      |
|                   | calling Redistribute                                                  |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+
| datadigits_read   | This is for backward compatibility; do not use it unless you need     | Int         | 5           |
|                   | to read an old (pre-mid-2017) AMReX dataset.                          |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+
| use_prepost       | This is an optimization for large particle datasets that groups MPI   | Bool        | false       |
|                   | calls needed during the I/O together. Try it if you are seeing poor   |             |             |
|                   | I/O speeds on large problems.                                         |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+

The following runtime parameters affect the behavior of virtual particles in Nyx.

+-------------------+-----------------------------------------------------------------------+-------------+-------------+
|                   | Description                                                           |   Type      | Default     |
+===================+=======================================================================+=============+=============+
| aggregation_type  | How to create virtual particles from finer levels. The options are:   | String      | "None"      |
|                   |                                                                       |             |             |
|                   | "None" - don't do any aggregation.                                    |             |             |
|                   | "Cell" - when creating virtuals, combine all particles that are       |             |             |
|                   | in the same cell.                                                     |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+
| aggregation_buffer| If aggregation is on, the number of cells around the coarse/fine      | Int         | 2           |
|                   | boundary in which no aggregation should be performed.                 |             |             |
+-------------------+-----------------------------------------------------------------------+-------------+-------------+

.. [1]
   Particles default to double precision for their real data. To use single precision, compile your code with ``USE_SINGLE_PRECISION_PARTICLES=TRUE``.

.. [2]
   Note that for the extra particle components, which component refers to which
   variable is an application-specific convention - the particles have 4 extra real comps, but which one is "mass" is up
   to the user. We suggest using an :cpp:`enum` to keep these indices straight; please
   see ``amrex-tutorials/Particles/ElectrostaticPIC/PICParticleContainer.H`` for an example of this.
