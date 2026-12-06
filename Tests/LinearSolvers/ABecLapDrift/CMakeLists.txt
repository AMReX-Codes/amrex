foreach(D IN LISTS AMReX_SPACEDIM)
    if (D EQUAL 1)
       continue()
    endif ()

    set(_sources main.cpp)
    set(_input_files inputs)

    if (D EQUAL 3)
        set(_ctest_params n_cell=24 max_grid_size=12)
    endif ()

    # One level: apply against the operator written out, and the solve
    setup_test(${D} _sources _input_files
       CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params})

    # More cases on the same executable: a composite solve over two levels
    # with Jacobi smoothing, the conservation of the composite apply over two
    # levels, and without drift (MLABecLaplacian)
    set(_exe_dir ${CMAKE_CURRENT_BINARY_DIR}/${D}d)
    foreach (_case IN ITEMS amr conservation nodrift)
        set(_name LinearSolvers_ABecLapDrift_${_case}_${D}d)
        if (_case STREQUAL "amr")
            set(_args max_level=1 use_gauss_seidel=0)
        elseif (_case STREQUAL "conservation")
            set(_args max_level=1 conservation=1)
        else ()
            set(_args cscalar=0)
        endif ()
        # Launched as setup_test does
        set(_cmd ${_exe_dir}/Test_LinearSolvers_ABecLapDrift_${D}d inputs ${_ctest_params} ${_args})
        if (AMReX_MPI AND NOT AMReX_OMP)
            list(PREPEND _cmd mpiexec -n 2)
        endif ()
        add_test(NAME ${_name} COMMAND ${_cmd} WORKING_DIRECTORY ${_exe_dir})
        if (AMReX_OMP)
            set_tests_properties(${_name} PROPERTIES ENVIRONMENT OMP_NUM_THREADS=2)
        endif ()
    endforeach ()

    unset(_exe_dir)
    unset(_name)
    unset(_args)
    unset(_cmd)
    unset(_sources)
    unset(_input_files)
    unset(_ctest_params)
endforeach()
