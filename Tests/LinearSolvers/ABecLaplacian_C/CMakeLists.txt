foreach(D IN LISTS AMReX_SPACEDIM)
    if (D EQUAL 1)
       continue()
    endif ()

    set(_sources
       main.cpp
       MyTest.cpp
       initProb.cpp
       MyTestPlotfile.cpp
       MyTest.H
       initProb_K.H)

    set(_input_files  inputs-rt-poisson-lev )

    # A smaller 3D problem keeps the ctest short.
    if (D EQUAL 3)
        set(_ctest_params n_cell=48 max_grid_size=24)
        set(_mixed_max_error 2.5e-3)
        set(_robin_max_error 4.e-3)
        set(_com_max_error 5.5e-3)
    else ()
        set(_mixed_max_error 5.e-4)
        set(_robin_max_error 7.e-4)
        set(_com_max_error 8.e-4)
    endif ()

    setup_test(${D} _sources _input_files
       CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params})

    # The same multi-level Poisson problem with single precision multigrid
    # cycles; the error must match the double precision run.
    setup_test(${D} _sources _input_files
       BASE_NAME LinearSolvers_ABecLaplacian_C_mixed
       RUNTIME_SUBDIR mixed
       CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params} multigrid_types=geometric
                                   use_algmg_bottom=0 mixed_precision=1 max_error=${_mixed_max_error})

    # Robin BC with single precision multigrid cycles.
    set(_input_files  inputs-robin )

    setup_test(${D} _sources _input_files
       BASE_NAME LinearSolvers_ABecLaplacian_C_robin
       RUNTIME_SUBDIR robin
       CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params} mixed_precision=1 max_error=${_robin_max_error})

    # Two-level composite solve with inhomogeneous Neumann BC; checks that
    # compResidual includes the boundary terms on both levels.
    set(_input_files  inputs-inhomNeumann )

    setup_test(${D} _sources _input_files
       BASE_NAME LinearSolvers_ABecLaplacian_C_inhomNeumann
       RUNTIME_SUBDIR inhomNeumann
       CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params} max_level=1 verbose=1)

    # A composite solve with variable coefficients and single precision
    # multigrid cycles.  The error bound is for double precision.
    if (NOT AMReX_PRECISION STREQUAL "SINGLE")
        set(_input_files  inputs-rt-abeclap-com )

        setup_test(${D} _sources _input_files
           BASE_NAME LinearSolvers_ABecLaplacian_C_com_mixed
           RUNTIME_SUBDIR com_mixed
           CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params} multigrid_types=geometric
                                       use_algmg_bottom=0 mixed_precision=1 max_error=${_com_max_error})

        # The same composite problem with the fine levels extended to the
        # low y face (Neumann).  The interpolated correction must respect the
        # Neumann face: V-cycles then converge as fast as with the fine levels
        # in the middle (7 iterations), and max_iter makes MLMG abort if not.
        setup_test(${D} _sources _input_files
           BASE_NAME LinearSolvers_ABecLaplacian_C_neumann_face
           RUNTIME_SUBDIR neumann_face
           CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params} fine_lo_face=1 max_fmg_iter=0
                                       max_iter=9 max_error=${_com_max_error})
    endif ()

    # A composite solve with ref_ratio 4 and maxorder 4.  A single precision
    # composite solve does not reach the tolerance.
    if (NOT AMReX_PRECISION STREQUAL "SINGLE")
        if (D EQUAL 3)
            set(_ratio4_params n_cell=16 max_grid_size=16 max_level=1)
        else ()
            set(_ratio4_params n_cell=64 max_grid_size=32)
        endif ()
        set(_input_files  inputs-rt-poisson-lev )

        setup_test(${D} _sources _input_files
           BASE_NAME LinearSolvers_ABecLaplacian_C_ratio4
           RUNTIME_SUBDIR ratio4
           CMDLINE_PARAMS_AFTER_INPUTS ${_ratio4_params} ref_ratio=4 linop_maxorder=4 composite_solve=1)
        unset(_ratio4_params)
    endif ()

    # Semi-coarsening exercises the line-solve smoother, which is CPU only.
    set(_input_files  inputs-rt-abeclap-semicoarsening )

    if (AMReX_GPU_BACKEND STREQUAL NONE)
        set(_no_ctest)
    else ()
        set(_no_ctest NO_CTEST)
    endif ()

    setup_test(${D} _sources _input_files
       BASE_NAME LinearSolvers_ABecLaplacian_C_semicoarsening
       RUNTIME_SUBDIR semicoarsening ${_no_ctest})

    # A three-level composite solve with a hidden direction (double precision:
    # single precision composite solves do not reach the tolerance).
    if ((D EQUAL 3) AND (NOT AMReX_PRECISION STREQUAL "SINGLE"))
        set(_input_files  inputs-rt-poisson-lev )
        setup_test(${D} _sources _input_files
           BASE_NAME LinearSolvers_ABecLaplacian_C_hidden
           RUNTIME_SUBDIR hidden
           CMDLINE_PARAMS_AFTER_INPUTS "n_cell=1 32 32" max_grid_size=16 composite_solve=1
                                       hidden_direction=0 multigrid_types=geometric)
    endif ()

    unset(_no_ctest)
    unset(_sources)
    unset(_ctest_params)
    unset(_mixed_max_error)
    unset(_robin_max_error)
    unset(_com_max_error)
    unset(_input_files)
endforeach()
