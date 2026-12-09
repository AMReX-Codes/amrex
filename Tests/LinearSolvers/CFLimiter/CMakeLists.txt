foreach(D IN LISTS AMReX_SPACEDIM)
    if (D EQUAL 1)
       continue()
    endif ()

    set(_sources main.cpp)
    set(_input_files inputs)

    if (D EQUAL 3)
        set(_ctest_params n_cell=16 max_grid_size=8)
    endif ()

    # steep: the limited solution must be non-negative
    setup_test(${D} _sources _input_files
       CMDLINE_PARAMS_AFTER_INPUTS ${_ctest_params})

    # smooth: the limiter must not change the solution
    set(_exe_dir ${CMAKE_CURRENT_BINARY_DIR}/${D}d)
    set(_name LinearSolvers_CFLimiter_smooth_${D}d)
    set(_cmd ${_exe_dir}/Test_LinearSolvers_CFLimiter_${D}d inputs ${_ctest_params} steep=0)
    if (AMReX_MPI AND NOT AMReX_OMP)
        list(PREPEND _cmd mpiexec -n 2)
    endif ()
    add_test(NAME ${_name} COMMAND ${_cmd} WORKING_DIRECTORY ${_exe_dir})
    if (AMReX_OMP)
        set_tests_properties(${_name} PROPERTIES ENVIRONMENT OMP_NUM_THREADS=2)
    endif ()

    unset(_exe_dir)
    unset(_name)
    unset(_cmd)
    unset(_sources)
    unset(_input_files)
    unset(_ctest_params)
endforeach()
