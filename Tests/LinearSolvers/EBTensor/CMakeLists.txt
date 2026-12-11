if ( (NOT AMReX_EB) OR (NOT AMReX_LINEAR_SOLVERS_INCFLO) )
   return()
endif ()

foreach(D IN LISTS AMReX_SPACEDIM)
    if (D EQUAL 1)
       continue()
    endif ()

    set(_sources main.cpp MyTest.cpp MyTest.H MyTestPlotfile.cpp MyTest_${D}D_K.H)
    set(_input_files inputs.rt.${D}d.aniso)

    setup_test(${D} _sources _input_files)

    # GMRES with a nonzero rhs in covered cells, which must not matter.
    setup_test(${D} _sources _input_files
       BASE_NAME LinearSolvers_EBTensor_gmres
       RUNTIME_SUBDIR gmres
       CMDLINE_PARAMS_AFTER_INPUTS use_gmres=1 covered_rhs=1)

    unset(_sources)
    unset(_input_files)
endforeach()
