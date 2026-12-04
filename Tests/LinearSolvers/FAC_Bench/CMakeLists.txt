# A benchmark, built but not run by ctest (see main.cpp for its parameters).
# Its problems are set up in double precision.
if (AMReX_PRECISION STREQUAL "SINGLE")
    return()
endif ()

foreach(D IN LISTS AMReX_SPACEDIM)
    if (NOT D EQUAL 3)
        continue()
    endif ()

    set(_sources main.cpp)
    set(_input_files)

    setup_test(${D} _sources _input_files NO_CTEST)

    unset(_sources)
    unset(_input_files)
endforeach()
