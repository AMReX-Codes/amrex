.. role:: cpp(code)
   :language: c++

.. role:: fortran(code)
   :language: fortran


MLMG and Linear Operator Classes
================================

Multi-Level Multi-Grid or ``MLMG`` is a class for solving the linear
system using the geometric multigrid method.  The constructor of
``MLMG`` takes the reference to :cpp:`MLLinOp`, an abstract base
class of various linear operator
classes, :cpp:`MLABecLaplacian`, :cpp:`MLPoisson`,
:cpp:`MLNodeLaplacian`, etc.  We choose the type of linear operator
class according to the type of linear system to solve. Examples of the
linear operators include

- :cpp:`MLABecLaplacian` for cell-centered canonical form (equation :eq:`eqn::abeclap`).

- :cpp:`MLPoisson` for cell-centered constant coefficient Poisson's
  equation :math:`\nabla^2 \phi = f`.

- :cpp:`MLNodeLaplacian` for nodal variable coefficient Poisson's
  equation :math:`\nabla \cdot (\sigma \nabla \phi) = f`.

- :cpp:`MLEBNodeFDLaplacian` for the same equation with a nodal
  finite-difference stencil and Dirichlet embedded boundaries, optionally with
  a Helmholtz term, :math:`\nabla \cdot (\sigma \nabla \phi) - a \phi = f`
  (section :ref:`sec:linearsolver:nodehelmholtz`).

- :cpp:`MLTerrainPoisson` for cell-centered Poisson's equation on a
  terrain-following mesh (section :ref:`sec:linearsolver:terrain`).

The constructors of these linear operator classes are in the form like
below

.. highlight:: c++

::

    MLABecLaplacian (const Vector<Geometry>& a_geom,
                     const Vector<BoxArray>& a_grids,
                     const Vector<DistributionMapping>& a_dmap,
                     const LPInfo& a_info = LPInfo(),
                     const Vector<FabFactory<FArrayBox> const*>& a_factory = {},
                     const int a_ncomp = 1);

It takes :cpp:`Vectors` of :cpp:`Geometry`, :cpp:`BoxArray` and
:cpp:`DistributionMapping`.  The arguments are :cpp:`Vectors` because MLMG can
do multi-level composite solves.  If you are using it for single-level,
you can do

.. highlight:: c++

::

    // Given Geometry geom, BoxArray grids, and DistributionMapping dmap on single level
    MLABecLaplacian mlabeclaplacian({geom}, {grids}, {dmap});

to let the compiler construct :cpp:`Vectors` for you.  Recall that the
classes :cpp:`Vector`, :cpp:`Geometry`, :cpp:`BoxArray`, and
:cpp:`DistributionMapping` are defined in chapter :ref:`Chap:Basics`.  There are
two new classes that are optional parameters.  :cpp:`LPInfo` is a
class for passing parameters.  :cpp:`FabFactory` is used in problems
with embedded boundaries (chapter :ref:`Chap:EB`).

After the linear operator is built, we need to set up boundary
conditions.  This will be discussed later in section
:ref:`sec:linearsolver:bc`.

Coefficients
------------

Next, we consider the coefficients for equation :eq:`eqn::abeclap`.
For :cpp:`MLPoisson`, there are no coefficients to set so nothing needs to be done.
For :cpp:`MLABecLaplacian`, we need to call member functions :cpp:`setScalars`,
:cpp:`setACoeffs`, and :cpp:`setBCoeffs`.
The :cpp:`setScalars` function sets the scalar constants :math:`A` and :math:`B`

.. code-block::

    void setScalars (Real a, Real b) noexcept;


For the general case where
:math:`\alpha` and :math:`\beta` are scalar fields, we use

  .. code-block::

      void setACoeffs (int amrlev, const MultiFab& alpha);
      void setBCoeffs (int amrlev, const Array<MultiFab const*,AMREX_SPACEDIM>& beta);

For the case where :math:`\alpha` and/or :math:`\beta` are scalar constants,
there is the option to use

  .. code-block::

      void setACoeffs (int amrlev, Real alpha);
      void setBCoeffs (int amrlev, Real beta);
      void setBCoeffs (int amrlev, Vector<Real> const& beta);

Note, however, that the solver behavior is the same regardless of which functions you
use to set the coefficients. These functions solely copy the constant value(s) to a MultiFab
internal to ``MLMG`` and so no appreciable efficiency gains can be expected.

:cpp:`MLABecLapDrift` (header ``AMReX_MLABecLapDrift.H``) is an
:cpp:`MLABecLaplacian` with an upwind drift term,

.. math::

   (A \alpha - B \nabla \cdot \beta \nabla - C \nabla \cdot \vec{c}) \phi = f,

where :math:`\vec{c}` holds face velocities. This is, for example, the
drift-diffusion operator of the electrons in a plasma. The flux through a face
is :math:`\vec{c}` times the cell value upwind of it. Through a Dirichlet face
the drift brings in the boundary value, and through a coarse/fine face the
coarse value (first-order upwind from the coarse cell), so that upwinding
holds at any cell Péclet number. Set the three scalars and the face velocities
on every AMR level:

  .. code-block::

      void setScalars (Real a, Real b, Real c) noexcept;
      void setDriftCoeffs (int amrlev, const Array<MultiFab const*,AMREX_SPACEDIM>& c);
      void setDriftRelaxation (Real omega) noexcept; // optional, default 1

The term is stable when :math:`C` has the sign opposite to :math:`B`'s.
:math:`\vec{c}` must not enter through a Neumann face (of the domain, or the
coarse/fine boundary of a level 0 that does not cover it), where the ghost cell
is the cell itself and the inflow would be a source proportional to
:math:`\phi`; the solver aborts if it does. Use a Dirichlet face or
:math:`\vec{c} = 0` there. :cpp:`setScalars(a, b)` keeps :math:`C`, and
:cpp:`setScalars(a, b, 0)` turns the term off; with :math:`C = 0` (the
default) the operator matches :cpp:`MLABecLaplacian`. :cpp:`define` also keeps
the scalars and removes the face velocities, so after a regrid call
:cpp:`setDriftCoeffs` again on every level; the solver aborts if a level is
missing. A cell with :math:`a = 0` and :math:`\beta = 0` on all its faces
needs the drift to flow out of it through at least one face; otherwise its
equation has no diagonal term and the smoother cannot update it.

The operator is not symmetric: the smoother relaxes the whole operator
(Gauss-Seidel or Jacobi, damped by :cpp:`setDriftRelaxation`), and BiCGStab,
the default, is the bottom solver to use; the CG bottom solvers are allowed but
may not converge. The hypre, PETSc and AlgMG bottom solvers, semi-coarsening,
a hidden dimension, and Robin or inhomogeneous Neumann boundary conditions are
not available with drift, and mixed precision, overset masks and NSolve are
not available with this operator at all. Without Dirichlet boundaries and with
:math:`A = 0`, the operator is singular when no drift crosses the boundary of
the level, and MLMG then makes the right-hand side solvable as without drift;
with several components, the drift of either all or none of them must cross
it.
:cpp:`getFluxes` includes the drift flux, divided by :math:`B` like the
diffusive flux unless :math:`B = 0`.

Multigrid cycles rebuild the operator on each coarser level, where the cell
Péclet number :math:`|C \vec{c}| h / |B \beta|` doubles. When the drift
dominates there, for example where it flows towards walls or stagnation
points, the cycles alone can stall or diverge ("MLMG failing so lets stop
here"). Then solve with :cpp:`GMRESMLMG` (section
:ref:`sec:linearsolver:gmres`), which uses MLMG as its preconditioner and
converges in a few tens of iterations in such cases, or limit the coarsening
with :cpp:`LPInfo::setMaxCoarseningLevel`.

The relaxation factor of :cpp:`setDriftRelaxation` is 1 by default. Unlike the
1.15 of :cpp:`MLABecLaplacian`'s 3D Gauss-Seidel, over-relaxation with drift
helps only while the drift is weak: in 3D tests, 1.15 took 10-20% fewer
iterations when the cell Péclet number was below about 4, but more beyond
about 10, until the solve diverged, while 1 stayed robust. With weak drift
throughout, :cpp:`setDriftRelaxation(1.15)` can be worth setting.

For :cpp:`MLNodeLaplacian`,
one can set the variable :cpp:`sigma` with the member function

.. highlight:: c++

::

    void setSigma (int amrlev, const MultiFab& a_sigma);

or a constant :cpp:`sigma` during declaration or definition

.. highlight:: c++

::

    MLNodeLaplacian (const Vector<Geometry>& a_geom,
                     const Vector<BoxArray>& a_grids,
                     const Vector<DistributionMapping>& a_dmap,
                     const LPInfo& a_info = LPInfo(),
                     const Vector<FabFactory<FArrayBox> const*>& a_factory = {},
                     Real  a_const_sigma = Real(0.0));

    void define (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info = LPInfo(),
                 const Vector<FabFactory<FArrayBox> const*>& a_factory = {},
                 Real  a_const_sigma = Real(0.0));

Here, setting a constant :cpp:`sigma` alters the internal behavior of the solver making it more
efficient for this special case.

The :cpp:`int amrlev` parameter should be zero for single-level
solves.  For multi-level solves, each level needs to be provided with
``alpha`` and ``beta``, or ``sigma``.  For composite solves, :cpp:`amrlev` 0 will
mean the lowest level for the solver, which is not necessarily the lowest
level in the AMR hierarchy. This is so solves can be done on different sections
of the AMR hierarchy, e.g. on AMR levels 3 to 5.

After boundary conditions and coefficients are prescribed, the linear
operator is ready for an MLMG object like below.

.. highlight:: C++

::

    MLMG mlmg(mlabeclaplacian);

Optional parameters can be set (see section :ref:`sec:linearsolver:pars`),
and then we can use the ``MLMG`` member function

.. highlight:: C++

::

    Real solve (const Vector<MultiFab*>& a_sol,
                const Vector<MultiFab const*>& a_rhs,
                Real a_tol_rel, Real a_tol_abs);

to solve the problem given an initial guess and a right-hand side.
Zero is a perfectly fine initial guess.  The two :cpp:`Reals` in the argument
list are the targeted relative and absolute error tolerances. The relative
error tolerance is hard-coded to be at least :math:`10^{-16}`.
Given the linear system :math:`Ax = b`, the solver will terminate when the
max-norm of the residual (:math:`b - Ax`) is less than
:cpp:`std::max(a_tol_abs, a_tol_rel * max_norm)`. By default, :cpp:`max_norm` is
equal to the greater of rhs max-norm and residual max-norm. This behavior can
be modified using the ``MLMG`` member function :cpp:`setConvergenceNormType (MLMGNormType norm)`,
where the available options are

- :cpp:`MLMGNormType::greater`: The default.

- :cpp:`MLMGNormType::bnorm`: :cpp:`max_norm` is set to rhs max-norm.

- :cpp:`MLMGNormType::resnorm`: :cpp:`max_norm` is set to residual max-norm.

Set the absolute tolerance to zero if one does not have a
good value for it.  The return value of :cpp:`solve` is the max-norm error.

After the solver returns successfully, if needed, we can call

.. highlight:: c++

::

    void compResidual (const Vector<MultiFab*>& a_res,
                       const Vector<MultiFab*>& a_sol,
                       const Vector<MultiFab const*>& a_rhs);

to compute the residual (i.e., :math:`f - L(\phi)`) given the solution and
the right-hand side.  As in the solve, :math:`f` includes the contributions of
inhomogeneous Neumann and Robin boundary conditions.  For cell-centered solvers, we can also call the
following functions to compute gradient :math:`\nabla \phi` and fluxes
:math:`-\beta \nabla \phi`.

.. highlight:: c++

::

    void getGradSolution (const Vector<Array<MultiFab*,AMREX_SPACEDIM> >& a_grad_sol);
    void getFluxes       (const Vector<Array<MultiFab*,AMREX_SPACEDIM> >& a_fluxes);

For the cell-centered ABecLaplacian operators, :cpp:`getFluxes` returns the
fluxes divided by :math:`B`, that is :math:`-\beta \nabla \phi`, unless
:math:`B = 0`, where they are not scaled.


.. _sec:linearsolver:bc:

Boundary Conditions
===================

We now discuss how to set up boundary conditions for linear operators.
In the following, physical domain boundaries refer to the boundaries
of the physical domain, whereas coarse/fine boundaries refer to the
boundaries between AMR levels. The following steps must be
followed in the exact order.

1) For any type of solver, we first need to set physical domain boundary types via the :cpp:`MLLinOp` member
function

.. highlight:: c++

::

    void setDomainBC (const Array<LinOpBCType,AMREX_SPACEDIM>& lobc,  // for lower ends
                      const Array<LinOpBCType,AMREX_SPACEDIM>& hibc); // for higher ends

The supported BC types at the physical domain boundaries are

- :cpp:`LinOpBCType::Periodic` for periodic boundary.

- :cpp:`LinOpBCType::Dirichlet` for Dirichlet boundary condition.

- :cpp:`LinOpBCType::Neumann` for homogeneous Neumann boundary condition.

- :cpp:`LinOpBCType::inhomogNeumann` for inhomogeneous Neumann boundary condition.

- :cpp:`LinOpBCType::Robin` for Robin boundary conditions, :math:`a\phi + b\frac{\partial\phi}{\partial n} = f`.

- :cpp:`LinOpBCType::reflect_odd` for reflection with sign changed.

2) Cell-centered solvers only:
if we want to do a linear solve where the boundary conditions on the
coarsest AMR level of the solve come from a coarser level (e.g. the
base AMR level of the solve is > 0 and does not cover the entire domain),
we must explicitly provide the coarser data.  Boundary conditions from a
coarser level are Dirichlet by default and can be changed to homogeneous
Neumann (i.e., :cpp:`LinOpBCType::Neumann`).

Note that this step, if needed, must be performed before the step below.
The :cpp:`MLLinOp` member function for this step is

.. highlight:: c++

::

    void setCoarseFineBC (const MultiFab* crse, int crse_ratio,
                          LinOpBCType bc_type = LinOpBCType::Dirichlet);

    void setCoarseFineBC (const MultiFab* crse, IntVect const& crse_ratio,
                          LinOpBCType bc_type = LinOpBCType::Dirichlet);

Here :cpp:`const MultiFab* crse` contains the Dirichlet boundary
values at the coarse resolution, and :cpp:`int crse_ratio` (e.g., 2)
is the refinement ratio between the coarsest solver level and the AMR
level below it.  The MultiFab :cpp:`crse` does not need to have ghost cells
itself. If the coarse-grid BCs for the solve are identically zero,
:cpp:`nullptr` can be passed instead of :cpp:`crse`.

3) Cell-centered solvers only:
before the solve one must always call the :cpp:`MLLinOp` member function

.. highlight:: c++

::

    virtual void setLevelBC (int amrlev, const MultiFab* levelbcdata,
                             const MultiFab* robinbc_a = nullptr,
                             const MultiFab* robinbc_b = nullptr,
                             const MultiFab* robinbc_f = nullptr) = 0;

If we want to supply an inhomogeneous Dirichlet or inhomogeneous Neumann
boundary condition at the domain boundaries, we must supply those values
in ``MultiFab* levelbcdata``, which must have at least one ghost cell.
Note that the argument :cpp:`amrlev` is relative to the solve, not
necessarily the full AMR hierarchy; amrlev = 0 refers to the coarsest
level of the solve.

If the boundary condition is Dirichlet the ghost cells outside the
domain boundary of ``levelbcdata`` must hold the value of the solution
at the domain boundary;
if the boundary condition is Neumann those ghost cells must hold
the value of the gradient of the solution normal to the boundary
(e.g. it would hold dphi/dx on both the low and high faces in the x-direction).

If the boundary conditions contain no inhomogeneous Dirichlet or Neumann boundaries,
we can pass :cpp:`nullptr` instead of a MultiFab.

We can use the solution array itself to hold these values;
the values are copied to internal arrays and will not be overwritten
when the solution array itself is being updated by the solver.
Note, however, that this call does not provide an initial guess for the solve.

It should be emphasized that the data in ``levelbcdata`` for
Dirichlet or Neumann boundaries are assumed to be exactly on the face
of the physical domain; storing these values in the ghost cell of
a cell-centered array is a convenience of implementation.

For Robin boundary conditions, the ghost cells in
``MultiFab* robinbc_a``, ``MultiFab* robinbc_b``, and ``MultiFab* robinbc_f``
store the numerical values in the condition,
:math:`a\phi + b\frac{\partial\phi}{\partial n} = f`.

4) Nodal solver provides the option to use an overset mask:

.. highlight:: c++

::

   // omask is either 0 or 1. 1 means the node is an unknown. 0 means it's known.
   void setOversetMask (int amrlev, const iMultiFab& a_dmask);

Note this is an integer (not bool) MultiFab, so the values must be only either 0 or 1.

5) Cell-centered solvers :cpp:`MLABecLaplacian`, :cpp:`MLPoisson`,
:cpp:`MLTensorOp` and :cpp:`MLEBABecLap` also accept an overset mask,
passed to the constructor or :cpp:`define` with one mask per AMR level:

.. highlight:: c++

::

   // 1 means the cell is an unknown. 0 means it's known.
   MLABecLaplacian (const Vector<Geometry>& a_geom,
                    const Vector<BoxArray>& a_grids,
                    const Vector<DistributionMapping>& a_dmap,
                    const Vector<iMultiFab const*>& a_overset_mask,
                    const LPInfo& a_info = LPInfo());

The solver does not change the solution in known cells. Their values come
from the solution MultiFab passed to :cpp:`MLMG::solve`, and the right-hand
side there is ignored. The mask needs no ghost cells. Multi-level composite
solves are supported. Convergence is best when the edges of the masked
region on each fine level fall on faces of the next coarser level's cells.
With an overset mask, :cpp:`MLPoisson` does not support metric terms; use
:cpp:`MLABecLaplacian` instead.


.. _sec:linearsolver:pars:

Parameters
==========

There are many parameters that can be set.  Here we discuss some
commonly used ones.

:cpp:`MLLinOp::setVerbose(int)`, :cpp:`MLMG::setVerbose(int)` and
:cpp:`MLMG::setBottomVerbose(int)` control the verbosity of the
linear operator, multigrid solver and the bottom solver, respectively.

The multigrid solver is an iterative solver.  The maximal number of
iterations can be changed with :cpp:`MLMG::setMaxIter(int)`.  We can
also do a fixed number of iterations with
:cpp:`MLMG::setFixedIter(int)`.  By default, V-cycle is used.  We can
use :cpp:`MLMG::setMaxFmgIter(int)` to control how many full multigrid
cycles can be done before switching to V-cycle.

:cpp:`LPInfo::setMaxCoarseningLevel(int)` can be used to control the
maximal number of multigrid levels.  We usually should not call this
function.  However, we sometimes build the solver to simply apply the
operator (e.g., :math:`L(\phi)`) without needing to solve the system.
We can do something as follows to avoid the cost of building coarsened
operators for the multigrid.

.. highlight:: c++

::

    MLABecLaplacian mlabeclap({geom}, {grids}, {dmap}, LPInfo().setMaxCoarseningLevel(0));
    // set up BC
    // set up coefficients
    MLMG mlmg(mlabeclap);
    // out = L(in)
    mlmg.apply(out, in);  // here both in and out are const Vector<MultiFab*>&

:cpp:`LPInfo::setMixedPrecision(bool)` makes :cpp:`MLMG` run the multigrid
cycles in single precision while the solution, the right-hand side and the
residual it converges on stay in double precision.  The solver still reaches
the requested tolerance.  This is available for :cpp:`MLPoisson`,
:cpp:`MLABecLaplacian`, :cpp:`MLALaplacian`, :cpp:`MLTensorOp` and
:cpp:`MLNodeLaplacian` without embedded boundaries.  With mixed precision,
:cpp:`MLNodeLaplacian` uses the sigma coarsening strategy.
The bottom solver must be the smoother, CG or BiCGStab, and it runs with
the single precision default tolerance unless one is set with
:cpp:`MLMG::setBottomTolerance`.  A mixed precision :cpp:`MLMG` used as a
preconditioner needs a flexible Krylov method; :cpp:`GMRESMLMG` switches to
flexible GMRES by itself.  If :cpp:`define` is called again on an operator,
build a new :cpp:`MLMG` for it.  A mixed precision :cpp:`MLMG` aborts if it
is used again after its operator is re-defined.

At the bottom of the multigrid cycles, we use a ``bottom solver`` which may be
different than the relaxation used at the other levels. The default bottom solver is the
biconjugate gradient stabilized method, but can easily be changed with the :cpp:`MLMG` member method

.. highlight:: c++

::

    void setBottomSolver (BottomSolver s);

Available choices of the bottom solver are

- :cpp:`MLMG::BottomSolver::bicgstab`: The default for most operators.

- :cpp:`MLMG::BottomSolver::cg`: The conjugate gradient method.  The
  matrix must be symmetric.

- :cpp:`MLMG::BottomSolver::smoother`: Smoother such as Gauss-Seidel.

- :cpp:`MLMG::BottomSolver::bicgcg`: Start with bicgstab. Switch to cg
  if bicgstab fails.  The matrix must be symmetric.

- :cpp:`MLMG::BottomSolver::cgbicg`: Start with cg. Switch to bicgstab
  if cg fails.  The matrix must be symmetric.

- :cpp:`MLMG::BottomSolver::hypre`: One of the solvers available through HYPRE;
  see the section below on External Solvers

- :cpp:`MLMG::BottomSolver::petsc`: Currently for cell-centered only.

- :cpp:`MLMG::BottomSolver::algmg`: AMReX's own algebraic multigrid
  (see :ref:`sec:linearsolver:algmg`), available in every build for the
  operators that hypre supports.

- :cpp:`MLMG::BottomSolver::custom`: A solver provided by the linear operator
  itself, for operators that ship one.  :cpp:`MLEBNodeFDLaplacian` is currently
  the only such operator, and it uses this by default.  Its custom solver is a
  BiCGStab that runs entirely on the GPU when the bottom level has a single
  Box.  This is currently available for CUDA and HIP only; other builds fall
  back to the standard BiCGStab solver.  It has no Helmholtz term, so an
  operator with :cpp:`setACoeffs` (section
  :ref:`sec:linearsolver:nodehelmholtz`) uses the standard BiCGStab solver
  instead.

The :cpp:`LPInfo` class can be used to control the agglomeration and
consolidation strategy for multigrid coarsening.

- :cpp:`LPInfo::setAgglomeration(bool)` (by default true) can be used
  to copy the current level of multigrid data to fewer, larger
  boxes. Two advantages of using this option are that the bottom solver will become
  smaller, and communication overhead is reduced.

- :cpp:`LPInfo::setAgglomerationGridSize(int)` controls the grid-length
  threshold used for agglomeration. By default, the threshold length is set
  to 32 for GPU builds, and 8, 16 and 32 for CPU builds in 1D, 2D and 3D,
  respectively. The corresponding volume threshold is :math:`L^D`, where
  :math:`L` is the length threshold and :math:`D` is
  :cpp:`AMREX_SPACEDIM`. When the average box volume falls below this volume
  threshold, boxes are agglomerated until this is no longer the case. Note
  that this action is recursive and can happen at several different levels
  in the multigrid hierarchy.

- :cpp:`LPInfo::setConsolidation(bool)` (by default true) can be used
  to continue to transfer a multigrid problem to fewer MPI ranks.
  There are more setting such as :cpp:`LPInfo::setConsolidationGridSize(int)`,
  :cpp:`LPInfo::setConsolidationRatio(int)`, and
  :cpp:`LPInfo::setConsolidationStrategy(int)`, to give control over how this
  process works.  If agglomeration is used, consolidation is ignored.

- :cpp:`LPInfo::setSemicoarsening(bool)` (by default false) allows multigrid
  to coarsen in only some of the directions when a direction can no longer be
  coarsened.  :cpp:`LPInfo::setMaxSemicoarseningLevel(int)` caps how many such
  levels are built, and :cpp:`LPInfo::setSemicoarseningDirection(int)` pins the
  direction that is left uncoarsened.  On semi-coarsened levels the
  cell-centered solvers smooth with a line solve along the uncoarsened
  direction.  That smoother runs on the CPU only, so cell-centered
  semi-coarsening is not supported in GPU builds and will abort.

:cpp:`MLMG::setThrowException(bool)` controls whether multigrid failure results
in aborting (default) or throwing an exception, whereby control will return to the calling
application. This includes failures of the hypre IJ and AlgMG bottom solvers. The
application code must catch the exception:

.. highlight:: c++

::

    try {
        mlmg.solve(...);
    } catch (const MLMG::error& e) {
        Print()<<e.what()<<std::endl; //Prints description of error

        // Do something else...
    }

Note that exceptions that are not caught are passed up the calling chain so that
application codes using specialized solvers relying on MLMG can still catch the exception.
For example, using AMReX-Hydro's :cpp:`NodalProjector`

.. highlight:: c++

::

    try {
        nodal_projector.project(...);
    } catch (const MLMG::error& e) {
        // Do something else...
    }

On GPUs, calling :cpp:`MLMG::setNoGpuSync(true)` makes :cpp:`MLMG::solve`
run in a single-stream region without the implicit stream synchronizations
that :cpp:`MFIter` and many AMReX functions normally perform (see
:ref:`sec:gpu:stream`).  This is off by default.  When it is on, the GPU
streams are synchronized once when :cpp:`solve` returns, so the solution is
complete when control comes back to the application, unless the application
itself is inside a :cpp:`Gpu::NoSyncRegion`.  Whether this is faster depends
on the problem.  Avoiding the many small synchronizations of a multigrid
cycle helps small problems with few boxes per process, but running on a
single stream removes the concurrency between the per-box kernels that some
solvers (e.g., the nodal and EB solvers) launch, which can make solves with
many small boxes slower.  Users are encouraged to time their solves with and
without :cpp:`setNoGpuSync(true)` and use whichever is faster.


Multigrid Type
--------------

By default, the coarsest AMR level is solved with geometric multigrid
V-cycles down to the bottom solver.  For problems where geometric
coarsening converges slowly or not at all, such as strongly varying or
anisotropic coefficients, :cpp:`MLMG::setMultigridType` selects how that
level is solved:

- :cpp:`MultigridType::geometric`: the default described above.

- :cpp:`MultigridType::algebraic`: AlgMG (:ref:`sec:linearsolver:algmg`)
  solves the whole coarsest AMR level in every MLMG iteration, using the
  bottom solver's tolerance, iteration limit and verbosity.  The
  geometric levels of that AMR level are then unused, so
  :cpp:`LPInfo::setMaxCoarseningLevel(0)` avoids building them.

- :cpp:`MultigridType::hybrid`: geometric multigrid first.  If the residual
  stalls, grows or becomes NaN, MLMG switches to the algebraic solver and
  restarts from the best iterate it has seen.  The switch is reported at
  verbosity 1.  :cpp:`MLMG::setHybridStallCriterion(window, rate)` (defaults
  4 and 0.8) declares a stall when the residual has not dropped by
  ``rate`` per iteration on average over the last ``window`` iterations,
  and :cpp:`MLMG::setHybridDivergenceFactor` (default 10) declares
  divergence when the residual exceeds that multiple of the best residual.
  After the switch, the algebraic phase gets its own :cpp:`setMaxIter`
  budget.

Finer AMR levels always use the geometric cycles.  The algebraic types
support the same operators as the hypre bottom solver, for single
component :cpp:`MultiFab` problems.  When MLMG serves as a preconditioner
(for example in :cpp:`GMRESMLMG`), the algebraic type applies one AlgMG
V-cycle on the coarsest AMR level, so the preconditioner stays a fixed
linear operation; the hybrid type needs a convergence test and is not
available there or with :cpp:`setFixedIter`.  :cpp:`MLMG::setAlgMGOptions` takes a
callback that receives the :cpp:`AlgMG` solver so that its multigrid
parameters, such as the Krylov acceleration (BiCGStab by default when driven
by MLMG), can be changed; the tolerances, iteration limit and verbosity come
from the bottom-solver settings.  The callback runs once per assembled matrix.
Code that calls :cpp:`AlgMG` members in the callback includes
``AMReX_AlgMG.H``.  The type can also be read from an inputs file:

.. highlight:: c++

::

    MultigridType mg_type = MultigridType::geometric;
    ParmParse pp("mlmg");
    pp.query_enum_case_insensitive("multigrid_type", mg_type); // geometric, algebraic, hybrid
    mlmg.setMultigridType(mg_type);

Boundary Stencils for Cell-Centered Solvers
===========================================

We have the option using the :cpp:`MLMG` member method

.. highlight:: c++

::

    void setMaxOrder (int maxorder);

to set the order of the cell-centered linear operator stencil at physical boundaries
with Dirichlet boundary conditions and at coarse-fine boundaries.  In both of these
cases, the boundary value is not defined at the center of the ghost cell.
The order determines the number of interior cells that are used in the extrapolation
of the boundary value from the cell face to the center of the ghost cell, where
the extrapolated value is then used in the regular stencil.  For example,
:cpp:`maxorder = 2` uses the boundary value and the first interior value to extrapolate
to the ghost cell center; :cpp:`maxorder = 3` uses the boundary value and the first two interior values;
:cpp:`maxorder = 4` uses the boundary value and the first three interior values.
At coarse-fine boundaries with a refinement ratio of 4 or more, at most order 3 is used,
so that :cpp:`maxorder = 4` solves still converge.
The hypre, PETSc and AlgMG bottom solvers and the algebraic and hybrid multigrid
types assemble the operator into a matrix. AlgMG, PETSc and hypre's IJ interface
support orders up to 4, and hypre's structured and semi-structured interfaces up
to 3. With embedded boundaries, AlgMG, PETSc and hypre's IJ interface support
orders up to 3. MLMG lowers a higher order to what the solver supports, and the
operator keeps that order afterwards.

With :cpp:`MLEBTensorOp`, use :cpp:`maxorder = 2`.  With higher orders the
viscous terms can be wrong in cut cells where the embedded boundary meets a
domain boundary or a coarse-fine boundary, and solves may fail to converge.

Bound-Preserving Coarse-Fine Boundaries
---------------------------------------

With :cpp:`maxorder` > 2 the extrapolated ghost value at a coarse-fine boundary can
lie outside the range of the coarse value :math:`c` and the first fine value
:math:`f_0`.  Next to a steep fine profile (e.g., a sharp front two or three fine
cells inside the coarse-fine boundary) the face flux then has the wrong sign: it
drains coarse cells that hold almost nothing, and a non-negative field, such as a
mass fraction in an implicit diffusion step, turns negative.  The cell-centered
operators (e.g., :cpp:`MLABecLaplacian` and :cpp:`MLPoisson`) have an opt-in limiter,

.. highlight:: c++

::

    void setCFLimiter (bool flag);
    Long computeCFLimiter (const Vector<MF const*>& sol);
    Long tightenCFLimiter (const Vector<MF const*>& sol);
    void resetCFLimiter ();

With it, each coarse-fine ghost value (per cell and component) is
:math:`\theta g_{high} + (1-\theta) g_{linear}`, with a weight
:math:`\theta \in [0,1]` held by the operator.  The weights are 1, and the operator
is the same as without the limiter, until one of the following calls sets them from
a solution (after :cpp:`setLevelBC` has been called on every level):

* :cpp:`computeCFLimiter` sets each weight to the largest :math:`\theta` that keeps
  the ghost value of the given solution in :math:`[\min(c,f_0), \max(c,f_0)]`, and
  returns the number of ghost values with :math:`\theta < 1`.  Where the solution
  is smooth, :math:`\theta = 1`.

* :cpp:`tightenCFLimiter` sets each weight to the smaller of its current value and
  the one :cpp:`computeCFLimiter` would give, and returns the number of weights
  that decreased (by more than :math:`10^{-6}`).  A return value of 0 means that the
  operator is unchanged and that its weights bound the ghost values of the given
  solution.

* :cpp:`resetCFLimiter` sets the weights back to 1.

Nothing else changes the weights.  :cpp:`MLMG::solve`, :cpp:`MLMG::apply`,
:cpp:`MLMG::compResidual`, :cpp:`MLMG::getFluxes` and :cpp:`GMRESMLMG` all use the
weights the operator holds, so each solve is linear and the fluxes are those of the
operator that was solved.  The bound then holds for the ghost values of the
solution the weights were computed from, not necessarily for the solution of the
next solve.  The iteration that makes it hold for the solution is left to the
application, which can choose how to update the weights and when to stop, e.g.,

.. highlight:: c++

::

    op.setCFLimiter(true);
    mlmg.solve(sol, rhs, tol_rel, tol_abs);
    for (int it = 0; it < max_outer; ++it) {
        if (op.tightenCFLimiter(GetVecOfConstPtrs(sol)) == 0) { break; }
        mlmg.solve(sol, rhs, tol_rel, tol_abs); // from the current solution
    }

The limiter is meant for bounded fields; it is not supported with EB, for tensor
operators or with mixed precision (:cpp:`LPInfo::setMixedPrecision`), and only the
extrapolation normal to the boundary is limited.  See
``amrex/Tests/LinearSolvers/CFLimiter``.

Nodal Divergence at Domain Boundaries
=====================================

At nodes on a domain face with a :cpp:`Neumann` or :cpp:`inflow` boundary condition, such as a
wall or an inflow face, :cpp:`MLNodeLaplacian::compRHS` computes the divergence of the
cell-centered velocity, and the optional cell-centered source, to first order. After a
projection, the normal velocity in the cells next to the face is then off by :math:`O(h^2)`.
That is harmless by itself, but a cell-centered viscous operator such as :cpp:`MLABecLaplacian`
or :cpp:`MLTensorOp` with a Dirichlet condition on the same face divides it by :math:`h^2`. The
two default treatments together give an :math:`O(1)` error in the normal component of the
viscous term next to the face, which a projection method passes on to the pressure gradient.
For such flows, call

.. highlight:: c++

::

    void setBoundaryDivuCorrection (bool on);

with ``true`` on the :cpp:`MLNodeLaplacian` object to make the divergence second order at those
nodes, and use :cpp:`maxorder = 3` (see above) for the viscous operator, whose default stencil
has an :math:`O(1)` error of its own next to a Dirichlet boundary. The default is ``false``.
The correction is not supported with RZ coordinates, and it is not applied at nodes on the
coarse/fine boundary or next to cut cells. With a cell-centered source, the corrected
right-hand side no longer sums exactly to the integral of the source; the difference is
:math:`O(h^2)`. For details, we refer the reader to
``amrex/Tests/LinearSolvers/NodalProjectionWall``.

For example, with AMReX-Hydro's :cpp:`NodalProjector`, call it on the projector's operator
before projecting:

::

    nodal_projector.getLinOp().setBoundaryDivuCorrection(true);
    nodal_projector.project(...);


Curvilinear Coordinates
=======================

Some of the linear solvers support curvilinear coordinates including 1D
spherical and 2d cylindrical :math:`(r,z)`.  In those cases, the
divergence operator has extra metric terms.  If one does not want the
solver to include the metric terms because they have been handled in
other ways, one can turn them off with a setter function. For
the cell-centered linear solvers `MLABecLaplacian` and `MLPoisson`, one
can call :cpp:`setMetricTerm(bool)` with :cpp:`false`
on the :cpp:`LPInfo` object passed to the constructor of linear
operators.
For the node-based `MLNodeLaplacian`, one can call :cpp:`setRZCorrection (bool)`
with :cpp:`false` on the `MLNodeLaplacian` object.

`MLABecLaplacian` and `MLPoisson` support both spherical and cylindrical
coordinates, while `MLNodeLaplacian` supports only cylindrical at this
time. Note that to use cylindrical coordinates with `MLNodeLaplacian`,
the application code must scale ``sigma`` by the radial coordinate
before calling :cpp:`setSigma()`.

Embedded Boundaries
===================

AMReX supports multi-level solvers for use with embedded boundaries.
These include
1) cell-centered solvers with homogeneous Neumann, inhomogeneous Neumann,
homogeneous Dirichlet, or inhomogeneous Dirichlet boundary conditions on
the EB faces, and
2) nodal solvers with homogeneous Neumann boundary conditions,
or inflow velocity conditions on the EB faces.

To use a cell-centered solver with EB, one builds a linear operator
:cpp:`MLEBABecLap` with :cpp:`EBFArrayBoxFactory` (instead of a :cpp:`MLABecLaplacian`)

.. highlight:: c++

::

    MLEBABecLap (const Vector<Geometry>& a_geom,
                 const Vector<BoxArray>& a_grids,
                 const Vector<DistributionMapping>& a_dmap,
                 const LPInfo& a_info,
                 const Vector<EBFArrayBoxFactory const*>& a_factory);

The usage of this EB-specific class is essentially the same as
:cpp:`MLABecLaplacian`.

The default boundary condition on EB faces is homogeneous Neumann.

To set homogeneous Dirichlet boundary conditions, call

.. highlight:: c++

::

    ml_ebabeclap->setEBHomogDirichlet(lev, coeff);

where coeff can be a real number (i.e., the value is the same at every cell)
or a MultiFab holding the coefficient of the gradient at each cell with an EB face.
In other words, coeff is :math:`\beta` in the canonical form given in equation :eq:`eqn::abeclap`
located at the EB surface centroid.

To set inhomogeneous Dirichlet boundary conditions, call

.. highlight:: c++

::

    ml_ebabeclap->setEBDirichlet(lev, phi_on_eb, coeff);

where phi_on_eb is the MultiFab holding the Dirichlet values in every cut cell,
and coeff again is a real number
or a MultiFab holding the coefficient of the gradient at each cell with an EB face,
i.e., :math:`\beta` in equation :eq:`eqn::abeclap` located at the EB surface centroid.

To set inhomogeneous Neumann boundary conditions, call

.. highlight:: c++

::

    ml_ebabeclap->setEBNeumann(lev, dphidn_on_eb, coeff);

where dphidn_on_eb is the MultiFab holding the normal derivative
:math:`\partial\phi/\partial n` at the EB surface centroid of every cut cell,
with :math:`n` the unit normal pointing out of the fluid and into the body,
and coeff is as above. The EB flux is then :math:`-\beta\,\partial\phi/\partial n`.
Call it on every AMR level; it cannot be combined with
:cpp:`setEBDirichlet` or :cpp:`setEBHomogDirichlet`.
The prescribed flux is added to the right-hand side before the solve, so if
the problem is singular (no Dirichlet boundary and no :math:`a` term) the
solver makes it solvable with the EB flux included, as it does for
:cpp:`LinOpBCType::inhomogNeumann` on the domain boundary.
:cpp:`getEBFluxes` returns :math:`-\beta\,\partial\phi/\partial n` (without the scalar :math:`B`).

Currently there are options to define the face-based coefficients on
face centers vs face centroids, and to interpret the solution variable
as being defined on cell centers vs cell centroids.

The default is for the solution variable to be defined at cell centers;
to tell the solver to interpret the solution variable as living
at cell centroids, you must set

.. highlight:: c++

::

    ml_ebabeclap->setPhiOnCentroid();

The default is for the face-based coefficients to be defined at face centers;
to tell the solver that the face-based coefficients should be interpreted
as living at face centroids, modify the setBCoeffs command to be

.. highlight:: c++

::

    ml_ebabeclap->setBCoeffs(lev, beta, MLMG::Location::FaceCentroid);

The nodal finite-difference operator :cpp:`MLEBNodeFDLaplacian` takes an
:cpp:`EBFArrayBoxFactory` only on the finest AMR level.  It builds the EB
information it needs on the multigrid levels from that factory by itself, so
multigrid can coarsen as far as the grids allow, regardless of the
``max_coarsening_level`` given to :cpp:`EB2::Build`.  The operator drops
coarse multigrid levels on its own when they have too few unknowns, or when
a level would no longer see the embedded boundary or part of it.  Setting
the MLMG verbosity to 2 or higher prints the resulting number of levels.

:cpp:`MLEBNodeFDLaplacian` applies semicoarsening automatically on stretched
cells.  When some directions have cells at least 1.5 times as long as the
shortest, those directions are left uncoarsened until the cells are nearly
cubic.  No setting is needed, and a direction fixed with
:cpp:`LPInfo::setSemicoarseningDirection` takes precedence.  A constant
:cpp:`sigma` set with :cpp:`setSigma` before the first solve is accounted
for: a direction with smaller :cpp:`sigma` counts as having longer cells.
The coarse multigrid levels are built at the first solve, so their number is
known only after it.

.. _sec:linearsolver:nodehelmholtz:

Nodal Helmholtz Term
====================

:cpp:`MLEBNodeFDLaplacian` has an optional Helmholtz term with a nodal
coefficient :math:`a \ge 0`.  It works with or without embedded boundaries,
also in RZ coordinates:

.. math:: \nabla \cdot (\sigma \nabla \phi) - a \phi = f.

The coefficient is set with

.. highlight:: c++

::

    linop.setACoeffs(0, a);  // nodal MultiFab with one component

The equation keeps the sign convention of the Laplacian,
:math:`\nabla \cdot (\sigma \nabla \phi) = f`, so adding the term does not
change the sign of the right-hand side.  In the canonical form
:eq:`eqn::abeclap`, it has :math:`A = B = -1`, :math:`\alpha = a` and
:math:`\beta = \sigma`.  Compared with the canonical form with positive
scalars :math:`A` and :math:`B`, e.g., :math:`A = B = 1` in
:cpp:`MLABecLaplacian` or :cpp:`MLNodeABecLaplacian`, :math:`f` has the
opposite sign; for :math:`A = B = 1`, :math:`a` has the same meaning as
:math:`\alpha`.  With :math:`a \ge 0`, the equation is
also known as the screened Poisson or modified Helmholtz equation.  The
opposite sign of the term, as in the Helmholtz equation
:math:`\nabla^2 \phi + k^2 \phi = f`, is not supported.

A typical use is the Newton iteration for a nonlinear Poisson equation
:math:`\nabla \cdot (\sigma \nabla \phi) = g(\phi)`, e.g., for a plasma with
a Boltzmann-like electron density.  Each Newton step solves for the new
:math:`\phi` with :math:`a = g'(\phi_\mathrm{old})` and
:math:`f = g(\phi_\mathrm{old}) - a \phi_\mathrm{old}`, keeping the boundary
conditions of the nonlinear problem.  For a Boltzmann electron density,
:math:`g` grows with :math:`\phi`, so that :math:`a > 0`.

The coefficient :math:`a` must be finite and non-negative at the nodes that
are neither covered by the EB nor Dirichlet nodes, which is checked at the
next solve; its values at covered and Dirichlet nodes are not used.  It can be
set again between solves, and the MLMG object that solves with the operator
picks up the new values; with the AlgMG or hypre bottom solver, or algebraic
or hybrid multigrid, use one MLMG object per operator.  Once set, the term
stays part of the operator, also after a new ``define`` on the same grids with
another EB or other boundary conditions (after a ``define`` on other grids,
set :math:`a` again), and the custom bottom solver is replaced by the standard
BiCGStab solver.  The AlgMG and hypre bottom solvers include the term.

External Solvers
================

AMReX provides interfaces to the `HYPRE <https://computing.llnl.gov/projects/hypre-scalable-linear-solvers-multigrid-methods>`_ preconditioners and solvers, including BoomerAMG, GMRES (all variants), PCG, and BICGStab as
solvers, and BoomerAMG and Euclid as preconditioners.  These can be called as
as bottom solvers for both cell-centered and node-based problems.

If it is built with HYPRE support, AMReX initializes HYPRE by default in
`amrex::Initialize`.  If it is built with CUDA, AMReX will also set up HYPRE
to run on device by default.  The user can choose to disable the HYPRE
initialization by AMReX with :cpp:`ParmParse` parameter
``amrex.init_hypre=[0|1]``.

By default the AMReX linear solver code always tries to geometrically coarsen the
problem as much as possible.  However, as we have mentioned, we can
call :cpp:`setMaxCoarseningLevel(0)` on the :cpp:`LPInfo` object
passed to the constructor of a linear operator to disable the
coarsening completely.  In that case the bottom solver is solving the
residual correction form of the original problem.

As of March 2025, AMReX supports and is tested with HYPRE version 2.32.0 (check
``amrex/.github/workflows/hypre.yml`` so see what versions are currently tested).
To build HYPRE, follow the next steps:

.. highlight:: console

::

    1.- git clone https://github.com/hypre-space/hypre.git
    2.- cd hypre/src
    3.- git checkout v2.32.0
    4.- ./configure
        (if you want to build HYPRE with long long int, do ./configure --enable-bigint )
    5.- make install
    6.- Create an environment variable with the HYPRE directory --
        HYPRE_DIR=/hypre_path/hypre/src/hypre

The ``--enable-bigint`` option is for CPU builds of HYPRE.  It is not
currently compatible with HYPRE's CUDA build, so it should not be combined with
``--with-cuda``.  CUDA users who encounter a HYPRE 32-bit integer overflow do
not currently have a bigint HYPRE configuration available as a fallback.

To use HYPRE with CUDA, the `nvcc` compiler is needed along with all other requirements for the CPU build (e.g., `gcc`, `mpicc`). It is very important that the GPU architecture for HYPRE matches that of AMReX. By default, HYPRE assumes its architecture number to be 70, and it is best to build HYPRE for multiple architectures by specifying multiple compute capability numbers (e.g., 80 and 90). If you see a runtime error similar to
``terminate called after throwing an instance of 'thrust::system::system_error'``, you likely did not build for the correct architecture.

::

    1.- git clone https://github.com/hypre-space/hypre.git
    2.- cd hypre/src
    3.- git checkout v2.32.0
    4.- ./configure --with-cuda --with-gpu-arch='80 90' --enable-unified-memory
        (you can determine the GPU architecture from the command line using
        nvidia-smi --query-gpu=compute_cap --format=csv; if it gives 9.0, gpu-arch is 90)
    5.- make install
    6.- Create an environment variable with the HYPRE directory --
        HYPRE_DIR=/hypre_path/hypre/src/hypre

To use HYPRE, one must include ``amrex/Src/Extern/HYPRE`` in the build system.
For examples of using HYPRE, we refer the reader to
``amrex/Tests/LinearSolvers/ABecLaplacian_C`` and
``amrex/Tests/LinearSolvers/NodeTensorLap``.

The following parameter should be set to true if the problem to be solved has a singular matrix.
In this case, the solution is only defined to within a constant.  Setting this parameter to true
replaces one row in the matrix sent to HYPRE from AMReX by a row that sets the value at one cell to 0.

- :cpp:`hypre.adjust_singular_matrix`:   Default is false.


The following parameters can be set in the inputs file to control the choice of preconditioner and smoother:

- :cpp:`hypre.hypre_solver`:   Default is BoomerAMG.

- :cpp:`hypre.hypre_preconditioner`: Default is none;  otherwise the type must be specified.

- :cpp:`hypre.recompute_preconditioner`: Option to redo the solver and preconditioner setup on every solve.  AMReX's own hypre solvers default to false, because they redo the setup whenever the matrix changes; :cpp:`HypreIJIface` used directly defaults to true.

- :cpp:`hypre.write_matrix_files`: Default false.   Option to write the matrix to text files.

- :cpp:`hypre.overwrite_existing_matrix_files`: Default false.   Option to overwrite existing matrix files.


The following parameters can be set in the inputs file to control the BoomerAMG solver specifically:

- :cpp:`hypre.bamg_verbose`: Verbosity of the BoomerAMG preconditioner. Default 0. See `HYPRE_BoomerAMGSetPrintLevel`

- :cpp:`hypre.bamg_logging`: Default 0. See `HYPRE_BoomerAMGSetLogging`

- :cpp:`hypre.bamg_coarsen_type`: Default 6 (8 on GPUs).  See `HYPRE_BoomerAMGSetCoarsenType`

- :cpp:`hypre.bamg_cycle_type`: Default 1.  See `HYPRE_BoomerAMGSetCycleType`

- :cpp:`hypre.bamg_relax_type`: Default 6 (18 on GPUs).  See `HYPRE_BoomerAMGSetRelaxType`

- :cpp:`hypre.bamg_relax_order`: Default 1 (0 on GPUs).  See `HYPRE_BoomerAMGSetRelaxOrder`

- :cpp:`hypre.bamg_num_sweeps`: Default 2.  See `HYPRE_BoomerAMGSetNumSweeps`

- :cpp:`hypre.bamg_max_levels`: Default 20.  See `HYPRE_BoomerAMGSetMaxLevels`

- :cpp:`hypre.bamg_strong_threshold`: Default 0.25 for 2D, 0.57 for 3D.  See `HYPRE_BoomerAMGSetStrongThreshold`

- :cpp:`hypre.bamg_interp_type`:  Default 0 (6 on GPUs).  See `HYPRE_BoomerAMGSetInterpType`

- :cpp:`hypre.bamg_use_old_default`: Default true (false on GPUs).  Only used when BoomerAMG is the solver.
  See `HYPRE_BoomerAMGSetOldDefault`

With a GPU build of HYPRE, the defaults above switch to HYPRE's recommended GPU options
(PMIS coarsening, extended+i interpolation with :cpp:`hypre.bamg_pmax_elmts` 4, l1-Jacobi
relaxation in natural order, and :cpp:`hypre.bamg_keep_transpose` 1).  For symmetric problems,
Chebyshev relaxation (:cpp:`hypre.bamg_relax_type` 16) often needs half as many iterations.

When BoomerAMG is the solver, :cpp:`hypre.bamg_max_levels` defaults to HYPRE's own default.
The defaults of :cpp:`hypre.bamg_coarsen_type`, :cpp:`hypre.bamg_interp_type` and
:cpp:`hypre.bamg_pmax_elmts` come from `HYPRE_BoomerAMGSetOldDefault` if
:cpp:`hypre.bamg_use_old_default` is true, and from HYPRE's own defaults otherwise.

Other BoomerAMG parameters: :cpp:`hypre.bamg_pmax_elmts`, :cpp:`hypre.bamg_trunc_factor`,
:cpp:`hypre.bamg_agg_num_levels`, :cpp:`hypre.bamg_agg_interp_type`,
:cpp:`hypre.bamg_agg_pmax_elmts`, :cpp:`hypre.bamg_agg_trunc_factor`, :cpp:`hypre.bamg_num_paths`,
:cpp:`hypre.bamg_keep_transpose`, :cpp:`hypre.bamg_rap2`, :cpp:`hypre.bamg_mod_rap2`,
:cpp:`hypre.bamg_min_coarse_size`, :cpp:`hypre.bamg_max_coarse_size`, :cpp:`hypre.bamg_variant`,
:cpp:`hypre.bamg_set_restriction`, :cpp:`hypre.bamg_cheby_order`, :cpp:`hypre.bamg_cheby_fraction`,
:cpp:`hypre.bamg_cheby_eig_est`, :cpp:`hypre.bamg_cheby_variant` and :cpp:`hypre.bamg_cheby_scale`.
See the corresponding `HYPRE_BoomerAMGSet...` function.

The user is referred to the
`HYPRE <https://computing.llnl.gov/projects/hypre-scalable-linear-solvers-multigrid-methods>`_ HYPRE Reference Manual for full details on the usage of the parameters described briefly above.

AMReX can also use `PETSc <https://www.mcs.anl.gov/petsc/>`_ as a bottom solver for cell-centered
problems. To build PETSc, follow the next steps:

.. highlight:: console

::

    1.- git clone https://github.com/petsc/petsc.git
    2.- cd petsc
    3.- ./configure --prefix=build_dir
    4.- Invoke the ``make all'' command given at the end of the previous command output
    5.- Invoke the ``make install'' command given at the end of the previous command output
    6.- Create an environment variable with the PETSC directory --
        PETSC_DIR=/petsc_path/petsc/build_dir

To use PETSc, one must include ``amrex/Src/Extern/PETSc``
in the build system.  For an example of using PETSc, we refer the
reader to ``amrex/Tests/LinearSolvers/ABecLaplacian_C``.

Composite multi-level solves with HypreMLABecLap
------------------------------------------------

:cpp:`HypreMLABecLap` solves a cell-centered ABecLaplacian on all AMR levels
at once as a single composite system, rather than as an MLMG bottom solver
(for example AMReX-Hydro's MAC projection with ``mac_proj.use_mlhypre``).  By
default it assembles a semi-structured hypre matrix and solves it with
BoomerAMG.  The following parameters, under the ParmParse prefix given to the
constructor (default ``hypre_mlabeclap``), select and control the IJ mode, in
which the composite matrix is assembled on the device into one distributed
sparse matrix:

- :cpp:`hypre_mlabeclap.hypre_solver`: if given, use the IJ mode and solve with
  :cpp:`HypreIJIface` configured from the same keys as above (e.g.
  ``hypre_solver = FlexGMRES``, ``hypre_preconditioner = BoomerAMG``,
  ``bamg_*``), with the prefix ``hypre_mlabeclap``.

- :cpp:`hypre_mlabeclap.backend`: ``hypre`` (default) or ``algmg``.  With
  ``algmg`` the assembled IJ system is solved by AMReX's AlgMG
  (:ref:`sec:linearsolver:algmg`), which implies the IJ mode and does not need
  ``hypre_solver``.  AlgMG is configured with
  ``hypre_mlabeclap.algmg.krylov`` (``none``, ``bicgstab``, ``gmres``,
  ``pcg``; default ``gmres``, since V-cycles alone can stall on composite
  systems), ``.smoother``, ``.interp_type``, ``.bottom_solver``,
  ``.strong_threshold``, ``.max_levels``, ``.max_coarse_size``,
  ``.agg_num_levels``, ``.pmax_elmts``, ``.trunc_factor``, ``.pre_smooth``,
  ``.post_smooth``, ``.cheby_degree`` and ``.verbose``.

- :cpp:`HypreMLABecLap::setReuseSolverSetup(true)`: a repeated :cpp:`setup`
  with new coefficients (on the same grids) updates the matrix values in
  place and keeps the solver setup (with the AlgMG backend, the hierarchy:
  :cpp:`AlgMG::updateMatrix`) until :cpp:`resetSolverSetup()`.  It can be
  turned on before or after the first :cpp:`setup`.  The kept setup stays
  exact under a uniform change of the coefficients (by a time step, say) and
  only approximates the operator otherwise.  A solve with a reused setup
  that does not converge redoes the setup and continues once before failing;
  :cpp:`hypre_mlabeclap.reuse_setup_max_iter` (or
  :cpp:`setReuseSetupMaxIter`) also redoes it at the next solve when a solve
  with a reused setup needed more iterations, and
  :cpp:`hypre_mlabeclap.reuse_setup_max_change` (or
  :cpp:`setReuseSetupMaxChange`) at the next :cpp:`setup` whose matrix has
  changed by more than that fraction since the setup (relative 2-norm, with
  a uniform change factored out), at the cost of a copy of the matrix
  values.

- In both modes, :cpp:`getNumIters()` and :cpp:`getFinalResidualNorm()`
  report the last solve; when a solve redid a reused setup and continued,
  the iterations of both attempts are counted, so it can take up to twice
  the maximum number of iterations.  With :cpp:`setThrowException(true)` a solve that
  does not converge, or whose solver fails (a hypre error, a non-finite
  residual, AlgMG diverging), throws :cpp:`std::runtime_error` instead of
  aborting.  The absolute tolerance of :cpp:`solve` must be 0.

- :cpp:`hypre_mlabeclap.dump_matrix`: default 0.  Write the systems of the
  first N solves with the same dump prefix, counted over all
  :cpp:`HypreMLABecLap` objects of the run, in Matrix Market format for
  analysis outside AMReX: for solve ``k``, ``<dump_prefix>_<k>_A.mtx``
  (matrix), ``_b.mtx`` (right-hand side), ``_x.mtx`` (solution) and
  ``_rows.txt`` (AMR level and cell of each row).
  :cpp:`hypre_mlabeclap.dump_prefix` defaults to the ParmParse prefix.  Files
  with more than :cpp:`hypre_mlabeclap.dump_gather_max` values (default
  ``5e7``) are written one per rank, as ``<file>.<rank>`` (on one rank, always
  one file).

In EB builds, the constructor that takes per-level factories assembles
:cpp:`MLEBABecLap`'s composite operator when a factory has cut cells (IJ mode
only).  The rows are weighted by the volume fraction, the fluxes across
coarse/fine faces are the area-weighted fine fluxes, and the coarse cells
under a finer level hold the EB average of their fine cells.
:cpp:`setEBDirichlet` and :cpp:`setEBHomogDirichlet` set the boundary
condition on the EB (homogeneous Neumann without them), and
:cpp:`setBCoeffsOnCentroids(true)` takes the ``b`` coefficients at the face
centroids, as :cpp:`MLEBABecLap::setBCoeffs` with ``Location::FaceCentroid``
(by default they are at the face centers).  ``hypre_mlabeclap.eb_scaling``
(default 1) scales the unknowns by the inverse square root of the volume
fraction, so that the rows of small cut cells count in the residual norm.

The number of rows of the composite system must fit in ``HYPRE_Int``, so
systems with more than about :math:`2^{31}` cells need HYPRE built with
``--enable-bigint``.  Like the default mode, the IJ mode runs on the
communicator of the current :cpp:`ParallelContext` frame, which must be the
same for the construction, :cpp:`setup` and :cpp:`solve`.

Composite multi-level nodal solves with HypreMLNodeLap
------------------------------------------------------

:cpp:`HypreMLNodeLap` is the nodal counterpart: it assembles the composite
system of a prepared :cpp:`MLNodeLaplacian` (all AMR levels) into one
distributed sparse matrix and solves it with hypre or AlgMG.  It is meant for
problems where MLMG's geometric coarsening fails, such as strongly stretched
mapped meshes or EB geometries with very small cut cells.  The solution equals
MLMG's composite solution up to the solver tolerance, except at coarse/fine
nodes next to cut cells (where MLMG's coarse/fine treatment ignores the cut
cells) and, for singular problems whose composite right-hand side is not
exactly consistent, by the effect of a different consistency correction.
Singular problems are made consistent by subtracting the nodal-volume
weighted mean of the right-hand side, and one unknown is pinned.

.. highlight:: c++

::

    // linop: MLNodeLaplacian with sigma set and masks built
    // (after MLMG::prepareForSolve, or a solve)
    HypreMLNodeLap hyp(linop, "hypre_mlnodelap", verbose);
    hyp.solve(GetVecOfPtrs(phi), GetVecOfConstPtrs(rhs), reltol, abstol, maxiter);
    mlmg.getFluxes(GetVecOfPtrs(fluxes), GetVecOfPtrs(phi));

As with MLMG, the values of :cpp:`phi` on Dirichlet domain boundaries are the
boundary values.  It supports scalar, constant and anisotropic (mapped) sigma,
refinement ratios 2 and 4, and in EB builds the cut cells; RZ is not
supported.  The parameters, under the prefix given to the constructor
(default ``hypre_mlnodelap``), are the :cpp:`HypreIJIface` keys above, and
``backend``, ``algmg.*`` (with ``algmg.krylov`` defaulting to ``pcg``, as the
assembled system is symmetric), ``dump_matrix``, ``dump_prefix`` and
``dump_gather_max`` as for :cpp:`HypreMLABecLap`.  The dumped system is the
one solved, :math:`S' x' = b'` with :math:`S' = s S s` and :math:`x = s x'`,
where the scaling :math:`s` of each unknown is listed in the row map (it is 1
except next to small cut cells, see ``eb_scaling``).

- :cpp:`hypre_mlnodelap.eb_scaling`: default true.  In EB builds, scale the
  unknowns by :math:`1/\sqrt{\text{nodal fluid fraction}}` so that the rows
  of nodes next to small cut cells count in the residual norm.

- :cpp:`HypreMLNodeLap::updateMatrix()`: assemble the matrix again from the
  operator's current ``sigma`` (the same grids, boundary conditions and
  masks), for example for a projection whose coefficient changes every time
  step; the solver setup is redone at the next solve.  With
  :cpp:`setReuseSolverSetup(true)` the values are updated in place and the
  hypre solver setup, or the AlgMG hierarchy, is kept, as for
  :cpp:`HypreMLABecLap`: :cpp:`resetSolverSetup()`,
  :cpp:`setReuseSetupMaxIter()`, ``hypre_mlnodelap.reuse_setup_max_iter``,
  :cpp:`setReuseSetupMaxChange()` and ``hypre_mlnodelap.reuse_setup_max_change``
  work the same way, and a solve with a reused setup that does not converge
  redoes the setup and continues once before failing.  Turned on after a
  solve, the next :cpp:`updateMatrix()` keeps that solve's setup (the hypre
  backend assembles the matrix once more; later updates are in place).

:cpp:`getNumIters()`, :cpp:`getFinalResidualNorm()` and
:cpp:`setThrowException()` work as for :cpp:`HypreMLABecLap`, and so does the
use on a sub-communicator (the communicator of the :cpp:`MLNodeLaplacian`).

Tensor Solve
============

Application codes that solve the Navier-Stokes equations need to evaluate
the viscous term;  solving for this term implicitly requires a multi-component
solve with cross terms.  Because this is a commonly used motif, we provide
a tensor solve for cell-centered velocity components.

Consider a velocity field :math:`U = (u,v,w)` with all
components co-located on cell centers.  The viscous term can be written in vector form as

.. math::

 \nabla \cdot (\eta \nabla U) + \nabla \cdot (\eta (\nabla U)^T ) + \nabla \cdot ( (\kappa - \frac{2}{3} \eta) (\nabla \cdot U) )

and in 3-d Cartesian component form as

.. math::

 ( (\eta u_x)_x + (\eta u_y)_y + (\eta u_z)_z ) + ( (\eta u_x)_x + (\eta v_x)_y + (\eta w_x)_z ) +  ( (\kappa - \frac{2}{3} \eta) (u_x+v_y+w_z) )_x

 ( (\eta v_x)_x + (\eta v_y)_y + (\eta v_z)_z ) + ( (\eta u_y)_x + (\eta v_y)_y + (\eta w_y)_z ) +  ( (\kappa - \frac{2}{3} \eta) (u_x+v_y+w_z) )_y

 ( (\eta w_x)_x + (\eta w_y)_y + (\eta w_z)_z ) + ( (\eta u_z)_x + (\eta v_z)_y + (\eta w_z)_z ) +  ( (\kappa - \frac{2}{3} \eta) (u_x+v_y+w_z) )_z


Here :math:`\eta` is the dynamic viscosity and :math:`\kappa` is the bulk viscosity.

We evaluate the following terms from the above using the ``MLABecLaplacian`` and ``MLEBABecLaplacian`` operators;

.. math::

   ( (\frac{4}{3} \eta + \kappa) u_x)_x + (              \eta           u_y)_y + (\eta u_z)_z

                 (\eta           v_x)_x + ( (\frac{4}{3} \eta + \kappa) v_y)_y + (\eta v_z)_z

    (\eta w_x)_x                        + (              \eta           w_y)_y + ( (\frac{4}{3} \eta + \kappa) w_z)_z

the following cross-terms are evaluated separately using the ``MLTensorOp`` and ``MLEBTensorOp`` operators.

.. math::

    ( (\kappa - \frac{2}{3} \eta) (v_y + w_z) )_x + (\eta v_x)_y  + (\eta w_x)_z

    (\eta u_y)_x + ( (\kappa - \frac{2}{3} \eta) (u_x + w_z) )_y  + (\eta w_y)_z

    (\eta u_z)_x + (\eta v_z)_y + ( (\kappa - \frac{2}{3} \eta) (u_x + v_y) )_z

The code below is an example of how to set up the solver to compute the
viscous term `divtau` explicitly:

.. highlight:: c++

::

   Box domain(geom[0].Domain());

   // Set BCs for Poisson solver in bc_lo, bc_hi
   ...

   //
   // First define the operator "ebtensorop"
   // Note we call LPInfo().setMaxCoarseningLevel(0) because we are only applying the operator,
   //      not doing an implicit solve
   //
   //       (alpha * a - beta * (del dot b grad)) sol
   //
   // LPInfo                       info;
   MLEBTensorOp ebtensorop(geom, grids, dmap, LPInfo().setMaxCoarseningLevel(0),
                           amrex::GetVecOfConstPtrs(ebfactory));

   // It is essential that we set MaxOrder of the solver to 2
   // if we want to use the standard sol(i)-sol(i-1) approximation
   // for the gradient at Dirichlet boundaries.
   // The solver's default order is 3 and this uses three points for the
   // gradient at a Dirichlet boundary.
   ebtensorop.setMaxOrder(2);

   // LinOpBCType Definitions are in amrex/Src/Boundary/AMReX_LO_BCTYPES.H
   ebtensorop.setDomainBC ( {(LinOpBCType)bc_lo[0], (LinOpBCType)bc_lo[1], (LinOpBCType)bc_lo[2]},
                            {(LinOpBCType)bc_hi[0], (LinOpBCType)bc_hi[1], (LinOpBCType)bc_hi[2]} );

   // Return div (eta grad)) phi
   ebtensorop.setScalars(0.0, -1.0);

   amrex::Vector<amrex::Array<std::unique_ptr<amrex::MultiFab>, AMREX_SPACEDIM>> b;
   b.resize(max_level + 1);

   // Compute the coefficients
   for (int lev = 0; lev < nlev; lev++)
   {
       // We average eta onto faces
       for(int dir = 0; dir < AMREX_SPACEDIM; dir++)
       {
           BoxArray edge_ba = grids[lev];
           edge_ba.surroundingNodes(dir);
           b[lev][dir] = std::make_unique<MultiFab>(edge_ba, dmap[lev], 1, nghost, MFInfo(), *ebfactory[lev]);
       }

       average_cellcenter_to_face( GetArrOfPtrs(b[lev]), *etan[lev], geom[lev] );

       b[lev][0] -> FillBoundary(geom[lev].periodicity());
       b[lev][1] -> FillBoundary(geom[lev].periodicity());
       b[lev][2] -> FillBoundary(geom[lev].periodicity());

       ebtensorop.setShearViscosity  (lev, GetArrOfConstPtrs(b[lev]));
       ebtensorop.setEBShearViscosity(lev, (*eta[lev]));

       ebtensorop.setLevelBC ( lev, GetVecOfConstPtrs(vel)[lev] );
   }

   MLMG solver(ebtensorop);

   solver.apply(GetVecOfPtrs(divtau), GetVecOfPtrs(vel));

A tensor operator and the :cpp:`MLMG` object built on it may be reused for any
number of ``solve`` and ``apply`` calls, provided the coefficients are left
untouched after the first call.  Unlike the other operators, the tensor
operators do not support updating coefficients in place: calling
``setShearViscosity``, ``setBulkViscosity``, ``setACoeffs``, or their EB
counterparts on an operator that has already been used will abort on the next
call.  Build a new operator when the viscosities change.

Multi-Component Operators
=========================

This section discusses solving linear systems in which the solution variable :math:`\mathbf{\phi}` has multiple components.
An example (implemented in the `CustomLinOp`_ tutorial) might be:

.. math::

   D(\mathbf{\phi})_i = \sum_{i=1}^N \alpha_{ij} \nabla^2 \phi_j

(Note: only operators of the form :math:`D:\mathbb{R}^n\to\mathbb{R}^n` are currently allowed.)

- To implement a multi-component *cell-based* operator, inherit from the ``MLCellLinOp`` class.
  Override the ``getNComp`` function to return the number of components (``N``) that the operator will use.
  The solution and rhs fabs must also have at least one ghost node.
  ``Fapply``, ``Fsmooth``, ``Fflux`` must be implemented such that the solution and rhs fabs all have ``N`` components.

- Implementing a multi-component *node-based* operator is slightly different.
  An MC nodal operator must specify that the reflux-free coarse/fine strategy is being used by the solver.

  .. code::

     solver.setCFStrategy(MLMG::CFStrategy::ghostnodes);

  The reflux-free method circumvents the need to implement a special ``reflux`` at the coarse-fine boundary.
  This is accomplished by using ghost nodes.
  Each AMR level must have 2 layers of ghost nodes.
  The second (outermost) layer of nodes is treated as constant by the relaxation, essentially acting as a Dirichlet boundary.
  The first layer of nodes is evolved using the relaxation, in the same manner as the rest of the solution.
  When the residual is restricted onto the coarse level (in ``reflux``) this allows the residual at the coarse-fine boundary to be interpolated using the first layer of ghost nodes.
  :numref:`fig::refluxfreecoarsefine` illustrates how the coarse-fine update takes place.

  .. _fig::refluxfreecoarsefine:

  .. figure:: ./LinearSolvers/refluxfreecoarsefine.png
     :height: 4cm
     :align: center

     Reflux-free coarse-fine boundary update.
     Level 2 ghost nodes (small dark blue) are interpolated from coarse boundary.
     Level 1 ghost nodes are updated during the relaxation along with all the other interior fine nodes.
     Coarse nodes (large blue) on the coarse/fine boundary are updated by restricting with interior nodes
     and the first level of ghost nodes.
     Coarse nodes underneath level 2 ghost nodes are not updated.
     The remaining coarse nodes are updated by restriction.

  The MC nodal operator can inherit from the ``MLNodeLinOp`` class.
  ``Fapply``, ``Fsmooth``, and ``Fflux`` must update level 1 ghost nodes that are inside the domain.
  `interpolation` and `restriction` can be implemented as usual.
  `reflux` is a straightforward restriction from fine to coarse, using level 1 ghost nodes for restriction as described above.

See the `CustomLinOp`_ tutorial for a complete working example of a
single-level multi-component nodal operator.

.. _`CustomLinOp`: https://amrex-codes.github.io/amrex/tutorials_html/LinearSolvers.html#linearsolvers-customlinop


Curl-Curl
=========

The curl-curl solver supports solving the linear system arising from the
discretized form of

.. math:: \nabla \times (\alpha \nabla \times \vec{E}) + \beta \vec{E} = \vec{f},

where :math:`\vec{E}` and :math:`\vec{f}` are defined on cell edges.  The
coefficient :math:`\alpha` may be supplied either as a single positive
scalar through :cpp:`MLCurlCurl::setScalars`, or as a nodal :cpp:`MultiFab`
by calling :cpp:`MLCurlCurl::setAlpha` with one entry per AMR level. The
:math:`\beta` term can be a non-negative scalar or an edge-centered field
set via :cpp:`setBeta`. An :cpp:`Array` of three :cpp:`MultiFab`\ s is used
to store the components of :math:`\vec{E}` and :math:`\vec{f}`. It is the
user's responsibility to ensure that the right-hand-side data are consistent
on edges shared by multiple :cpp:`Box`\ es.  If needed, you can call
:cpp:`MLCurlCurl::prepareRHS` to perform this synchronization.

The solver supports 1D, 2D and 3D. Note that even in the 1D and 2D cases,
:math:`\vec{E}` still has three components, one for each spatial
direction. See the `CurlCurl`_ tutorial for an example.

.. _`CurlCurl`: https://amrex-codes.github.io/amrex/tutorials_html/LinearSolvers.html#linearsolvers-curlcurl

.. _sec:linearsolver:terrain:

Terrain-Following Poisson
=========================

:cpp:`MLTerrainPoisson` solves the cell-centered Poisson equation on a 3D
terrain-following mesh, i.e., a mesh that is uniform in computational space
but whose cell corners are at physical heights :math:`z(x,y,\zeta)`.  The
operator is

.. math:: L(\phi) = \frac{1}{J} \nabla \cdot (A \nabla \phi),

where :math:`\nabla` is the physical gradient, :math:`A` holds the face
area factors and :math:`J` is the cell volume factor.  :cpp:`MLMG` solves
the scaled system :math:`\nabla \cdot (A \nabla \phi) = J f` for the
right-hand side :math:`f`, so :cpp:`MLMG::apply` and the residuals refer to
this scaled system and are not divided by :math:`J`.  The data are set with

.. highlight:: c++

::

    // Physical height of the cell corners, with at least one filled ghost node
    void setZPhys (int amrlev, MultiFab const& z_phys_nd);

    // Face area factors in x, y and z (required)
    void setAreas (int amrlev, Array<MultiFab const*,AMREX_SPACEDIM> const& area);

    // Cell volume factor J (optional; 1 if not set)
    void setDetJ (int amrlev, MultiFab const& detJ);

The supported domain boundary conditions are :cpp:`LinOpBCType::Periodic`,
:cpp:`LinOpBCType::Neumann` and :cpp:`LinOpBCType::Dirichlet`, all
homogeneous, so the level boundary condition is set with
:cpp:`setLevelBC(0, nullptr)`.  The flux through a Neumann face is zero.
On a Neumann z-face of the domain (e.g., the ground), zero normal flux
does not make :math:`\partial \phi / \partial z` zero where the face
slopes.  The slope term of the x- and y-gradients in the row of cells next
to such a face therefore takes :math:`\partial \phi / \partial \zeta` at
the face from the two cells inside, rather than from an even reflection,
and divides it by the distance between the centers of those two cells, so
that a mesh stretched in z is treated correctly.  The solution does not
depend on the ghost nodes of the heights beyond a Neumann z-face: the
metric terms on that face are computed from them, but never used, since
the flux through the face is zero.  A domain one cell tall keeps the even
reflection.
On a Neumann x- or y-face, the gradient at constant height is zero as a
whole, so that face contributes nothing to the z-face fluxes of the cells
next to it either.
Only a single AMR level is supported, and its grids must cover the domain.
Boxes that span the whole domain in the z-direction are fastest, but boxes
split in z are also supported.

The operator is not symmetric, so the bottom solver can be BiCGStab or the
smoother.  By default, :cpp:`MLMG` with this operator uses the smoother
when multigrid can coarsen the grids to a few cells in x and y, and
BiCGStab otherwise.
Multigrid can coarsen that far when the x and y sizes of the domain have
no prime factors other than 2, 3 and 5 (e.g., :math:`200 = 2^3 \cdot 5^2`)
and the boxes can be coarsened at least once in x and y (e.g., their sizes
are even).  The problem can be solved with :cpp:`MLMG`, as below, or with
:cpp:`GMRESMLMG` (section :ref:`sec:linearsolver:gmres`), which always uses
the smoother as the bottom solver.

::

    MLTerrainPoisson linop({geom}, {grids}, {dmap});
    linop.setDomainBC(lobc, hibc);
    linop.setLevelBC(0, nullptr);
    linop.setZPhys(0, z_phys_nd);
    linop.setAreas(0, {&ax, &ay, &az});
    linop.setDetJ(0, detJ);

    MLMG mlmg(linop);
    mlmg.solve({&phi}, {&rhs}, reltol, abstol);

:cpp:`MLMG::getFluxes` returns the fluxes without the area factors
:math:`A`: :math:`-\partial \phi / \partial x` and
:math:`-\partial \phi / \partial y` on the x- and y-faces, and
:math:`-(\partial \phi / \partial z - z_\xi \, \partial \phi / \partial x
- z_\eta \, \partial \phi / \partial y)` on the z-faces, where
:math:`z_\xi` and :math:`z_\eta` are the slopes of the coordinate
surfaces.  :cpp:`MLMG::getGradSolution` returns the same with the opposite
sign.

Open Boundary Poisson Solver
============================

To solve Poisson's equation for isolated sources (i.e., no sources outside
the boundary), there are several options. One option is to use :cpp:`MLMG`
and :cpp:`MLPoisson` with Dirichlet boundary conditions. The Dirichlet
boundary values can be computed using the multipole method, as done in the
Castro code (see e.g.,
https://amrex-astro.github.io/Castro/docs/file/Gravity_8H.html#_CPPv49multipole).
Another option is to use the FFT-based solver
:cpp:`amrex::FFT::PoissonOpenBC` (see chapter :ref:`Chap:FFT`). A third
option is :cpp:`amrex::OpenBCSolver`, which implements James's method
("The Solution of Poisson's Equation for Isolated Source
Distributions", R. A. James, 1977, Journal of Computational Physics, 25,
71). Below are some of the member functions of :cpp:`OpenBCSolver`.

.. highlight:: c++

::

    OpenBCSolver (const Vector<Geometry>& a_geom,
                  const Vector<BoxArray>& a_grids,
                  const Vector<DistributionMapping>& a_dmap,
                  const LPInfo& a_info = LPInfo());

    Real solve (const Vector<MultiFab*>& a_sol,
                const Vector<MultiFab const*>& a_rhs,
                 Real a_tol_rel, Real a_tol_abs);


.. _sec:linearsolver:crossproj:

Cross-Stencil Projection
========================

:cpp:`amrex::GMG::CrossProj` computes the same projection as
:cpp:`FFT::CrossProj` (see section :ref:`sec:FFT:crossproj`), with
geometric multigrid instead of FFT. It projects a cell-centered velocity
field onto fields that are divergence free with respect to the
node-centered divergence computed from the 4 cells around each node. The
class is available in 2D only, and it currently only supports periodic
boundary conditions. The domain must start at index 0 and have an even
number of cells (at least 4) in each direction, and the boxes must have
even lengths. The first two components of the :cpp:`MultiFab` are the
velocity. The input and output must have the same :cpp:`BoxArray` and
:cpp:`DistributionMapping`, and they can be the same :cpp:`MultiFab`. If
the output has ghost cells, one layer of them is filled. The header is
:cpp:`AMReX_CrossProj.H`.

.. highlight:: c++

::

    Geometry geom(...);   // periodic in all directions
    MultiFab vel(...);    // cell-centered, AMREX_SPACEDIM components
    MultiFab vel_proj(...);

    GMG::CrossProj proj(geom);
    proj.setRelTol(1.e-10); // optional; see also setAbsTol, setMaxIter, setVerbose
    proj.solve(vel_proj, vel); // vel_proj and vel can be the same MultiFab
    int niters = proj.getNumIters();

The object should be cached for reuse, since it sets up the multigrid
hierarchy on the first solve and whenever the grids change.

.. _sec:linearsolver:gmres:

GMRES
=====

AMReX provides a template implementation of the generalized minimal residual
method (GMRES). The class template parameters are :cpp:`V` for a linear
algebra vector class and :cpp:`M` for a linear operator class. The linear
algebra vector class can contain one or several :cpp:`MultiFab`\ s, or your
own data container. The linear operator class represents a matrix
conceptually. Although it does not need to store the matrix explicitly, it
must be able to apply the matrix vector product for a given vector. It also
must provide some basic operations such as dot product and linear
combination. For the full set of requirements on the operator class, see
https://amrex-codes.github.io/amrex/doxygen/classamrex_1_1GMRES.html#details.

By default, :cpp:`GMRES<V,M>::solve` starts from a zero initial guess and
overwrites the solution vector passed in. Call
:cpp:`setInitialGuessNonzero(true)` to use the solution vector passed in as
the initial guess instead. The relative tolerance is relative to the initial
residual norm, which is the norm of the right-hand side only for a zero
initial guess. BiCGStab and PCG below behave the same way.

GMRES is right-preconditioned and assumes the preconditioner is the same
linear operator in every iteration. If it is not, for example an inner
iterative solve stopped by a tolerance, call :cpp:`setFlexible(true)` to use
flexible GMRES (FGMRES). It stores one more vector per iteration.

An example of using GMRES with a user-defined operator and a multigrid
preconditioner can be found in the `GMRES tutorial`_.

.. _`GMRES tutorial`: https://amrex-codes.github.io/amrex/tutorials_html/LinearSolvers.html#linearsolvers-gmres

AMReX also provides :cpp:`GMRESMLMGT`, a class template that solves the
linear system in :cpp:`MLMG` using GMRES with :cpp:`MLMG` itself serving as
the preconditioner. Like :cpp:`MLMG`, its :cpp:`solve` uses the solution
passed in as the initial guess. The `GMRES tutorial`_ also shows its usage.

BiCGStab
========

:cpp:`BiCGStab<V,M>` in ``AMReX_BiCGStab.H`` is a right-preconditioned
BiCGStab solver with the same template parameters and operator requirements
as :cpp:`GMRES<V,M>`, so an operator class written for GMRES can be used
with BiCGStab without changes. Compared with GMRES, it needs a fixed number
of vectors and performs a fixed number of dot products per iteration. Use
:cpp:`getStatus` to check for a breakdown.

PCG
===

:cpp:`PCG<V,M>` in ``AMReX_PCG.H`` is the preconditioned conjugate gradient
method with the same operator requirements as :cpp:`GMRES<V,M>`. It needs a
symmetric definite operator and preconditioner of the same sign (positive
or negative definite), and is then the cheapest of the three: one operator
and one preconditioner application and three global reductions per
iteration. :cpp:`getStatus` reports a loss of definiteness.

Sparse Linear Algebra
=====================

AMReX provides distributed sparse matrices and vectors in
``AMReX_Algebra.H``. An :cpp:`AlgPartition` describes how global row indices
are divided among MPI processes: each process owns a contiguous range of
rows. :cpp:`AlgVector<T>` is a vector distributed with such a partition, and
:cpp:`SpMatrix<T>` is a sparse matrix in compressed sparse row (CSR) format
whose rows are distributed with a partition. The data live in GPU memory in
GPU builds.

A matrix can be built with a fixed number of nonzeros per row and filled
with a functor that sets the global column indices and values of each row,
or from existing CSR arrays with :cpp:`define`.

.. highlight:: c++

::

    // 1D Laplacian with n global rows, 3 nonzeros per row
    AlgPartition partition(n);
    SpMatrix<Real> A(partition, 3);
    A.setVal([=] AMREX_GPU_DEVICE (Long row, Long* col, Real* val)
    {
        col[0] = (row+n-1) % n; val[0] = Real(-1);
        col[1] = row;           val[1] = Real(2);
        col[2] = (row+1) % n;   val[2] = Real(-1);
    }, CsrSorted{false});

The following operations are available.

- :cpp:`SpMV(y, A, x)` computes :math:`y = A x`.
- :cpp:`transpose(A, col_partition)` returns :math:`A^T`, where
  ``col_partition`` is the column partition of ``A`` and becomes the row
  partition of the result.
- :cpp:`SpGEMM(A, B, col_partition)` returns the product :math:`A B`. Its
  rows are partitioned like ``A``, and ``col_partition`` is the column
  partition of ``B`` and of the product. The rows of ``B`` needed by other
  processes are exchanged with MPI, and the local product uses cuSPARSE,
  rocSPARSE or oneMKL on GPUs and an OpenMP-parallel kernel on CPUs.

Column partitions are set on first use. Since a matrix keeps its column
partition, a given matrix must always be used with the same column
partition; for example, the same ``col_partition`` must be passed every time
a matrix appears on the right-hand side of :cpp:`SpGEMM`. The first use in
:cpp:`SpMV`, :cpp:`SpGEMM`, :cpp:`transpose` or a smoother also ends the
setup of a matrix, in serial builds too: afterwards its entries can no longer be
changed with :cpp:`setVal`, :cpp:`sortCSR` or the pointers from
:cpp:`data`, :cpp:`columnIndex` and :cpp:`rowOffset`.

After that, :cpp:`updateValues(mat)` gives the matrix new values without
changing its sparsity pattern, e.g., for a Jacobian reassembled in every
Newton iteration. Here ``mat`` points to one value per entry of the local
rows, row by row and sorted by column within each row; it must be in GPU
memory in GPU builds. Call it on all processes. It is not available for a
matrix defined with ``CsrValid{false}``. Smoothers on the matrix use the new
values from their next application on, and an :cpp:`AlgMG` solver on it
keeps its hierarchy as it does after :cpp:`updateMatrix`.

Utilities in ``AMReX_SpMatUtil.H`` include :cpp:`IdentityMatrix`,
:cpp:`RandomMatrix` and :cpp:`almostEqual` for tests. See
``Tests/Algebra`` for examples.

The following Krylov solvers work with :cpp:`SpMatrix` systems. Each of
them accepts a preconditioner functor.

- :cpp:`GMRES_MV<T>` in ``AMReX_GMRES_MV.H``: GMRES.
- :cpp:`BiCGStab_MV<T>` in ``AMReX_BiCGStab_MV.H``: BiCGStab.
- :cpp:`PCG_MV<T>` in ``AMReX_PCG_MV.H``: preconditioned conjugate
  gradient, for symmetric definite systems.

All three are aliases of :cpp:`KrylovMV<S,T>` in ``AMReX_KrylovMV.H``. Use
:cpp:`getSolver` to reach the underlying solver, e.g., to call
:cpp:`setInitialGuessNonzero` or :cpp:`getStatus`.

The smoothers in ``AMReX_Smoother_MV.H`` can be used as preconditioners and
as multigrid smoothers. All of them work with MPI, and all of them build
their scaling on first use, so the first application, and
:cpp:`ChebyshevSmoother::lambdaMax`, must be called on all processes.

- :cpp:`JacobiSmoother<T>`: weighted Jacobi, or l1-Jacobi with the l1
  option. Works on CPUs and GPUs.
- :cpp:`ChebyshevSmoother<T>`: Chebyshev polynomial smoother. Works on
  CPUs and GPUs.
- :cpp:`L1GaussSeidelSmoother<T>`: hybrid Gauss-Seidel with l1
  correction. CPU builds only.

The algebraic multigrid solver :cpp:`AlgMG<T>` in ``AMReX_AlgMG.H`` is
described below.

.. _sec:linearsolver:algmg:

Algebraic Multigrid
-------------------

:cpp:`AlgMG<T>` solves :math:`A x = b` for a square :cpp:`SpMatrix<T>` with
V-cycles. The setup selects coarse points with PMIS coarsening
[DeSterck2006]_ based on the classical strength of connection [Ruge1987]_,
builds the interpolation :math:`P`, and forms the coarse operator
:math:`A_c = P^T A P`. By default, the interpolation is extended+i
[DeSterck2008]_ [Li2021]_, the smoother is Chebyshev [Adams2003]_, and the
coarsest level is solved directly. The coarse point selection is
deterministic: the same matrix with the same row distribution always gives
the same hierarchy.

.. highlight:: c++

::

    AlgMG<Real> amg(A);   // A must outlive amg
    amg.setVerbose(1);
    amg.setRelTol(1.e-10);
    amg.setBottomSolver(AlgMG<Real>::BottomSolver::bicgstab);
    amg.solve(x, b);    // x holds the initial guess

The iteration stops when the residual 2-norm is below :cpp:`setRelTol` times
the norm of the right-hand side; ``x`` holds the initial guess. The V-cycle
is also available on its own as :cpp:`precond(x, b)` for use in other
solvers. The setup is done on the first call to :cpp:`solve`. Parameters are
set per solver object, so several solvers with different settings can
coexist. :cpp:`updateMatrix(A2)` replaces the matrix by one with the same
row partition but keeps the hierarchy of the last setup: only the smoothers
are rebuilt, and the V-cycle then approximates the new matrix. That is much
cheaper than a new setup when the matrix changes little between solves.
The solver runs on CPUs and GPUs with any number of MPI processes.
:cpp:`MLMG` can use it on the coarsest AMR level or as its bottom solver
(see :ref:`sec:linearsolver:pars`). The `AlgMG tutorial`_ uses it on its own and in :cpp:`MLMG`.
The enumerations below are ``AMREX_ENUM`` types, so they can be read from an
inputs file with :cpp:`ParmParse::query_enum_case_insensitive`.
The following can be tuned:

- :cpp:`setInterpType`: extended+i (``mm_ext_i``, the default), extended
  (``mm_ext``) or classical direct (``direct``) [Ruge1987]_ interpolation.
- :cpp:`setSmoother`: Chebyshev (``chebyshev``, the default), l1-Jacobi
  (``l1_jacobi``) [Baker2011]_, weighted Jacobi (``jacobi``) or, in CPU
  builds, l1 hybrid Gauss-Seidel (``l1_gauss_seidel``) [Baker2011]_. In the
  Poisson tests l1 hybrid Gauss-Seidel needs fewer cycles than the other
  smoothers, but each sweep is sequential within a process or OpenMP thread.
- :cpp:`setChebyshevDegree` and :cpp:`setChebyshevRatio`: the Chebyshev
  smoother is a polynomial of the given degree (2) in the l1-scaled
  operator that damps its eigenvalues between one divided by the given
  ratio (6) and one, the upper bound of its spectrum.
- :cpp:`setRelaxWeight`: weight of the l1-Jacobi (4/3) and weighted Jacobi
  (2/3) smoothers.
- :cpp:`setPreSmooth` and :cpp:`setPostSmooth`: number of smoother sweeps
  before and after the coarse correction (1 for Chebyshev, 2 for the other
  smoothers).
- :cpp:`setBottomSolver`: a direct solve of the coarsest level (``direct``,
  the default, for up to 1024 rows), smoother sweeps (``jacobi``), or
  BiCGStab (``bicgstab``) or GMRES
  (``gmres``) preconditioned by l1-Jacobi (weighted Jacobi when the smoother
  is ``jacobi``).
- :cpp:`setBottomTol`: relative tolerance of the BiCGStab or GMRES bottom
  solver (:math:`10^{-4}`).
- :cpp:`setKrylovSolver`: use one V-cycle as the preconditioner of an outer
  BiCGStab (``bicgstab``), GMRES (``gmres``) or conjugate gradient (``pcg``)
  solver instead of iterating it on its own (``none``, the default). In the
  tests in ``Tests/Algebra/AlgMG`` this roughly halved the number of V-cycles.
  The coarse operators are Galerkin products with :math:`R = P^T`, so the
  matrix should be symmetric or nearly so (solve row-scaled systems in
  their unscaled form); PCG also requires definiteness (either sign). With PCG
  or GMRES, use the direct bottom solver or smoother sweeps (not a Krylov
  bottom solver), and with PCG also the same number of pre- and
  post-smoothing sweeps.
- :cpp:`setSingular(true)`: for singular matrices whose null space is the
  constant vector, such as the Poisson operator with periodic or Neumann
  boundaries. As in MLMG, the mean of the right-hand side is removed, but
  the caller's right-hand side is not modified, and the solution is returned
  with zero mean.
- :cpp:`setStrongThreshold`: threshold of the strength of connection,
  typically between 0.1 and 0.5 (0.25 by default). It trades performance
  for robustness: a smaller value gives a cheaper hierarchy, with less
  memory and less work per cycle, but is less robust for anisotropic or
  strongly varying coefficients, where the solver may need many more
  cycles. A larger value might be more robust, at the price of a more
  expensive hierarchy.
- :cpp:`setPMaxElmts` and :cpp:`setTruncFactor`: rows of :math:`P` are
  truncated to at most four entries by default (0 disables the limit, 32 is
  the largest allowed, a negative value restores the default), and entries
  below the given fraction of the row maximum are dropped (0 by default).
- :cpp:`setMaxCoarseSize` and :cpp:`setMaxLevels`: coarsening stops when a
  level has at most this many rows (9) or this many levels (25) have been
  built.
- :cpp:`setAggressiveNumLevels(n)`: the first ``n`` levels use aggressive
  coarsening [Yang2010]_ (0 by default). In the tests this roughly halved
  the operator complexity at the price of more cycles.
- :cpp:`setAggressiveDirectInterp(true)`: makes the setup of the aggressive
  levels cheaper but costs further cycles, so it is off by default.

.. _`AlgMG tutorial`: https://amrex-codes.github.io/amrex/tutorials_html/LinearSolvers.html#linearsolvers-algmg

.. [Ruge1987] J. W. Ruge and K. Stüben, Algebraic multigrid, in
   *Multigrid Methods*, S. F. McCormick, ed., SIAM, Philadelphia, 1987,
   pp. 73-130, https://doi.org/10.1137/1.9781611971057.ch4.
.. [DeSterck2006] H. De Sterck, U. M. Yang and J. J. Heys, Reducing
   complexity in parallel algebraic multigrid preconditioners, *SIAM J.
   Matrix Anal. Appl.* 27 (2006), pp. 1019-1039,
   https://doi.org/10.1137/040615729.
.. [DeSterck2008] H. De Sterck, R. D. Falgout, J. W. Nolting and
   U. M. Yang, Distance-two interpolation for parallel algebraic multigrid,
   *Numer. Linear Algebra Appl.* 15 (2008), pp. 115-139,
   https://doi.org/10.1002/nla.559.
.. [Li2021] R. Li, B. Sjögreen and U. M. Yang, A new class of AMG
   interpolation methods based on matrix-matrix multiplications, *SIAM J.
   Sci. Comput.* 43 (2021), pp. S540-S564,
   https://doi.org/10.1137/20M134931X.
.. [Adams2003] M. Adams, M. Brezina, J. Hu and R. Tuminaro, Parallel
   multigrid smoothing: polynomial versus Gauss-Seidel, *J. Comput. Phys.*
   188 (2003), pp. 593-610, https://doi.org/10.1016/S0021-9991(03)00194-3.
.. [Baker2011] A. H. Baker, R. D. Falgout, T. V. Kolev and U. M. Yang,
   Multigrid smoothers for ultraparallel computing, *SIAM J. Sci. Comput.*
   33 (2011), pp. 2864-2887, https://doi.org/10.1137/100798806.
.. [Yang2010] U. M. Yang, On long-range interpolation operators for
   aggressive coarsening, *Numer. Linear Algebra Appl.* 17 (2010),
   pp. 453-472, https://doi.org/10.1002/nla.689.
