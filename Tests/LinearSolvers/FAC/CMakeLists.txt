# The checks need double precision (relative tolerances of 1e-10).
if (AMReX_PRECISION STREQUAL "SINGLE")
    return()
endif ()

foreach(D IN LISTS AMReX_SPACEDIM)
    if (NOT D EQUAL 3)
        continue()
    endif ()

    set(_sources main.cpp)
    set(_input_files)

    # Dirichlet, Neumann and periodic domain faces
    setup_test(${D} _sources _input_files NTASKS 2)

    # Robin and reflect-odd domain faces, linear Dirichlet-type ghost cells
    setup_test(${D} _sources _input_files NTASKS 2
       BASE_NAME LinearSolvers_FAC_Robin
       CMDLINE_PARAMS_AFTER_INPUTS lo_bc=robin reflect_odd dirichlet hi_bc=robin neumann robin max_order=2)

    # Level-0 boxes of at most 12 cells reach odd lengths on the level-0
    # multigrid levels, which are then agglomerated at their own resolution
    setup_test(${D} _sources _input_files NTASKS 3
       BASE_NAME LinearSolvers_FAC_OddBoxes
       CMDLINE_PARAMS_AFTER_INPUTS n_cell=64 max_grid_size=12)

    unset(_sources)
    unset(_input_files)
endforeach()
