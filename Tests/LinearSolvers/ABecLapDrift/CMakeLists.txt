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

    # More cases on the same executable:
    # - amr: a composite solve over two levels with Jacobi smoothing;
    # - amr_ratio4, amr_maxorder4, bcloc: strong drift into the fine level
    #   through coarse/fine faces at refinement ratio 4, or with maxorder 4,
    #   and through Dirichlet faces moved out of the domain;
    # - redefine: one box, with the operator used periodic in x, then defined
    #   again through MLABecLaplacian's define (release builds);
    # - onecell, smallbox: boxes one cell wide, and two cells wide split into
    #   tiles one cell wide, so that tiles end inside the boxes in every
    #   direction (the default tile size never splits a box in x);
    # - conservation: the conservation of the composite apply over two levels;
    # - gmres: drift towards walls, which plain MLMG does not solve, with
    #   GMRESMLMG;
    # - nodrift: without drift (MLABecLaplacian).
    set(_exe_dir ${CMAKE_CURRENT_BINARY_DIR}/${D}d)
    foreach (_case IN ITEMS amr amr_ratio4 amr_maxorder4 bcloc conservation gmres nodrift onecell redefine smallbox)
        set(_name LinearSolvers_ABecLapDrift_${_case}_${D}d)
        if (_case STREQUAL "amr")
            set(_args max_level=1 use_gauss_seidel=0)
        elseif (_case STREQUAL "amr_ratio4")
            set(_args max_level=1 ref_ratio=4 cscalar=-10000)
        elseif (_case STREQUAL "amr_maxorder4")
            set(_args max_level=1 maxorder=4 cscalar=-1000)
        elseif (_case STREQUAL "onecell")
            set(_args n_cell=8 max_grid_size=1)
        elseif (_case STREQUAL "redefine")
            set(_args max_grid_size=1024 redefine=1)
        elseif (_case STREQUAL "smallbox")
            set(_args max_grid_size=2 "fabarray.mfiter_tile_size=1 1 1")
        elseif (_case STREQUAL "bcloc")
            set(_args bc_loc=2 cscalar=-300)
        elseif (_case STREQUAL "conservation")
            set(_args max_level=1 conservation=1)
        elseif (_case STREQUAL "gmres")
            set(_args walls=1 cscalar=-80 use_gmres=1)
            if (AMReX_PRECISION STREQUAL "SINGLE")
                # Badly conditioned: the error is about 500 times the
                # tolerance, 1e-5 in single precision
                list(APPEND _args max_error=2.e-2)
            endif ()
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
