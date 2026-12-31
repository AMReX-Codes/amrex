foreach(D IN LISTS AMReX_SPACEDIM)
    set(_sources     main.cpp OtherLibrary.H)

    setup_test(${D} _sources _input_files)

    # A second library that hides its symbols, like a Python module: it has its
    # own copies of all templates. If AMReX is a static library, this one is
    # static, too: a program can only share one AMReX library if it is shared.
    set(_library Test_Particles_NextID_OtherLibrary_${D}d)
    if (AMReX_BUILD_SHARED_LIBS)
        add_library(${_library} SHARED)
    else ()
        add_library(${_library} STATIC)
    endif ()
    target_sources(${_library} PRIVATE OtherLibrary.cpp OtherLibrary.H)
    set_target_properties(${_library} PROPERTIES
        CXX_VISIBILITY_PRESET hidden
        CUDA_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
        WINDOWS_EXPORT_ALL_SYMBOLS ON
        # Windows searches DLLs next to the executable
        RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${D}d)
    target_link_libraries(${_library} PUBLIC AMReX::amrex_${D}d)
    if (AMReX_CUDA)
        setup_target_for_cuda_compilation(${_library})
    endif ()
    target_link_libraries(Test_Particles_NextID_${D}d ${_library})

    unset(_sources)
    unset(_input_files)
    unset(_library)
endforeach()
