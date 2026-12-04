#
# This module defines INTERFACE targets defining presents of compiler flags:
# The INTERFACE targets defined here are:
#
#   Flags_CXX                 --> Optional flags for C++ code
#   Flags_Fortran             --> Optional flags for Fortran code
#   Flags_FASTMATH            --> Optional flags for fast-math (floating-point)
#   Flags_NO_MATH_ERRNO       --> -fno-math-errno for non-Debug builds
#   Flags_NO_TRAPPING_MATH    --> -fno-trapping-math for non-Debug GCC builds
#   Flags_FPE                 --> Floating-Point Exception flags for both C++ and Fortran
#   Flags_INLINE              --> Optional flags for inlining
#
# These INTERFACE targets can be added to the AMReX export set.
#
include_guard(GLOBAL)

#
# Create helper variables containing genex
# The variables created are:
#
#     _<lang>_<id>
#     _<lang>_<id>_dbg
#     _<lang>_<id>_rel
#
# for every combination of
#
#     <lang> = cxx,fortran,cuda
#     <id>   = gnu,intel,pgi,cray,clang,appleclang,crayclang,ibmclang,intelllvm,msvc,nvidia,nvhpc,xlclang,llvmflang
#
foreach (_language CXX Fortran CUDA )
   string(TOLOWER "${_language}" _lang)

   foreach (_comp GNU Intel PGI Cray Clang AppleClang CrayClang IBMClang IntelLLVM MSVC NVIDIA NVHPC XLClang LLVMFlang )
      string(TOLOWER "${_comp}" _id)
      # Define variables
      set(_${_lang}_${_id}      "$<COMPILE_LANG_AND_ID:${_language},${_comp}>")
      set(_${_lang}_${_id}_dbg  "$<AND:${_${_lang}_${_id}},$<CONFIG:Debug>>")
      set(_${_lang}_${_id}_rel  "$<AND:${_${_lang}_${_id}},$<CONFIG:Release>>")
      set(_${_lang}_${_id}_rwdbg "$<AND:${_${_lang}_${_id}},$<CONFIG:RelWithDebInfo>>")
      unset(_id)
   endforeach ()

   unset(_lang)
endforeach ()


#
# C++ flags
#
add_library(Flags_CXX INTERFACE)
add_library(AMReX::Flags_CXX ALIAS Flags_CXX)

if (NOT AMReX_HIP)
target_compile_options( Flags_CXX
   INTERFACE
# disable warning: newer GNU compilers (e.g., GCC16) warn about constructs deprecated in OpenMP 5.1,
#                  specifically suggesting to replace "#pragma omp master" with "#pragma omp masked".
#                  However, AMReX supports GCC11, which does not implement "#pragma omp masked".
   $<${_cxx_gnu_dbg}:-O0 -ggdb -Wall -Wno-sign-compare -Wno-unused-but-set-variable -Werror=return-type
     $<$<VERSION_GREATER:$<CXX_COMPILER_VERSION>,16.0>:-Wno-deprecated-openmp>>
   $<${_cxx_gnu_rwdbg}:-Werror=return-type
     $<$<VERSION_GREATER:$<CXX_COMPILER_VERSION>,16.0>:-Wno-deprecated-openmp>>
   $<${_cxx_gnu_rel}:-Werror=return-type
     $<$<VERSION_GREATER:$<CXX_COMPILER_VERSION>,16.0>:-Wno-deprecated-openmp>>
   $<${_cxx_intel_dbg}:-O0 -traceback -Wcheck>
   $<${_cxx_intel_rwdbg}:-ip -qopt-report=5 -qopt-report-phase=vec>
   $<${_cxx_intel_rel}:-ip -qopt-report=5 -qopt-report-phase=vec>
   $<${_cxx_pgi_dbg}:-O0 -Mbounds>
   $<${_cxx_pgi_rwdbg}:-gopt -fast>
   $<${_cxx_pgi_rel}:-gopt -fast>
   $<${_cxx_cray_dbg}:-O0>
   $<${_cxx_cray_rwdbg}:>
   $<${_cxx_cray_rel}:>
   $<${_cxx_clang_dbg}:-O0 -Wall -Wextra -Wno-sign-compare -Wno-unused-parameter -Wno-unused-variable>
   $<${_cxx_clang_rwdbg}:>
   $<${_cxx_clang_rel}:>
   $<${_cxx_appleclang_dbg}:-O0 -Wall -Wextra -Wno-sign-compare -Wno-unused-parameter -Wno-unused-variable>
   $<${_cxx_appleclang_rwdbg}:>
   $<${_cxx_appleclang_rel}:>
   $<${_cxx_intelllvm_dbg}:-O0 -Wall -Wextra -Wno-sign-compare -Wno-unused-parameter -Wno-unused-variable>
   $<${_cxx_intelllvm_rwdbg}:-Xarch_host -gline-tables-only -Xarch_host -fdebug-info-for-profiling> # recommended by Intel VTune
   $<${_cxx_intelllvm_rel}:>
   )
endif()

add_library(Flags_INLINE INTERFACE)
add_library(AMReX::Flags_INLINE ALIAS Flags_INLINE)

if (NOT AMReX_COMPILER_DEFAULT_INLINE)
   target_compile_options( Flags_INLINE
      INTERFACE
      $<${_cxx_gnu_rwdbg}:-finline-limit=${AMReX_INLINE_LIMIT}>
      $<${_cxx_gnu_rel}:-finline-limit=${AMReX_INLINE_LIMIT}>
      )
endif ()

#
# Fortran flags
#
add_library(Flags_Fortran INTERFACE)
add_library(AMReX::Flags_Fortran ALIAS Flags_Fortran)

target_compile_options( Flags_Fortran
   INTERFACE
   $<${_fortran_gnu_dbg}:-O0 -ggdb -fcheck=bounds -fbacktrace -Wuninitialized -Wunused
   -finit-real=snan -finit-integer=2147483647 -fimplicit-none>
   $<${_fortran_gnu_rel}:-fimplicit-none>
   $<${_fortran_intel_dbg}:-O0 -traceback -check bounds,uninit,pointers -implicitnone>
   $<${_fortran_intel_rel}:-ip -qopt-report=5 -qopt-report-phase=vec -implicitnone>
   $<${_fortran_pgi_dbg}:-O0 -Mbounds>
   $<${_fortran_pgi_rel}:-gopt -fast>
   $<${_fortran_cray_dbg}:-O0 -e i>
   $<${_fortran_cray_rel}:>
   # Flang has no bounds/uninitialized checking options.
   $<${_fortran_llvmflang_dbg}:-fimplicit-none>
   $<${_fortran_llvmflang_rel}:-fimplicit-none>
   )


#
# Fast-Math (for floating point)
#
add_library(Flags_FASTMATH INTERFACE)
add_library(AMReX::Flags_FASTMATH ALIAS Flags_FASTMATH)

target_compile_options( Flags_FASTMATH
   INTERFACE
      $<${_cuda_nvidia}:--use_fast_math>
      $<${_cuda_nvhpc}:-fast>
      $<${_fortran_gnu}:-ffast-math>
      $<${_cxx_gnu}:-ffast-math>
      $<${_fortran_intel}:-ffast-math>
      $<${_cxx_intel}:-ffast-math>
      $<${_fortran_pgi}:-ffast-math>
      $<${_cxx_pgi}:-ffast-math>
      $<${_fortran_cray}:-ffast-math>
      $<${_cxx_cray}:-ffast-math>
      $<${_fortran_llvmflang}:-ffast-math>
      $<${_cxx_clang}:-ffast-math>
      $<${_cxx_appleclang}:-ffast-math>
      $<${_cxx_crayclang}:-ffast-math>
      $<${_cxx_ibmclang}:-ffast-math>
      $<${_cxx_intelllvm}:-ffast-math>
      $<${_cxx_xlclang}:-ffast-math>
      $<${_cxx_msvc}:/fp:fast>
)


#
# Math functions do not set errno (non-Debug builds)
#
add_library(Flags_NO_MATH_ERRNO INTERFACE)
add_library(AMReX::Flags_NO_MATH_ERRNO ALIAS Flags_NO_MATH_ERRNO)

# clang-cl and icx-cl (MSVC frontend) do not take -fno-math-errno
if (NOT CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
   target_compile_options( Flags_NO_MATH_ERRNO
      INTERFACE
         $<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang,IBMClang,IntelLLVM,ARMClang,CrayClang>,$<NOT:$<CONFIG:Debug>>>:-fno-math-errno>
         $<$<AND:$<COMPILE_LANG_AND_ID:CUDA,NVIDIA>,$<CXX_COMPILER_ID:GNU,Clang,IBMClang,IntelLLVM,ARMClang,CrayClang>,$<NOT:$<CONFIG:Debug>>>:-Xcompiler=-fno-math-errno>
         $<$<AND:$<COMPILE_LANG_AND_ID:CUDA,Clang>,$<NOT:$<CONFIG:Debug>>>:-fno-math-errno>
   )
endif ()


#
# GCC assumes by default that FP exceptions may be trapped, which keeps it
# from vectorizing, e.g., guarded divisions. Clang does not assume that.
# Not used for FPE and testing builds, which trap FP exceptions.
#
add_library(Flags_NO_TRAPPING_MATH INTERFACE)
add_library(AMReX::Flags_NO_TRAPPING_MATH ALIAS Flags_NO_TRAPPING_MATH)

target_compile_options( Flags_NO_TRAPPING_MATH
   INTERFACE
      $<$<AND:$<COMPILE_LANG_AND_ID:CXX,GNU>,$<NOT:$<CONFIG:Debug>>>:-fno-trapping-math>
      $<$<AND:$<COMPILE_LANG_AND_ID:CUDA,NVIDIA>,$<CXX_COMPILER_ID:GNU>,$<NOT:$<CONFIG:Debug>>>:-Xcompiler=-fno-trapping-math>
)


#
# Floating point exceptions
#
add_library(Flags_FPE INTERFACE)
add_library(AMReX::Flags_FPE ALIAS Flags_FPE)

if (AMReX_HIP)
   # Only the host pass gets -ftrapv. SHELL: keeps -Xarch_host paired
   # with its flag when CMake de-duplicates options.
   target_compile_options ( Flags_FPE
      INTERFACE
      $<${_fortran_gnu}:-ffpe-trap=invalid,zero -ftrapv>
      "$<${_cxx_clang}:SHELL:-Xarch_host -ftrapv>"
      )
else ()
   target_compile_options ( Flags_FPE
      INTERFACE
      $<${_fortran_gnu}:-ffpe-trap=invalid,zero -ftrapv>
      $<${_cxx_gnu}:-ftrapv>
      $<${_fortran_intel}:-fpe3>
      $<${_cxx_intel}:-fpe3>
      $<${_fortran_pgi}:-Ktrap=divz,inv>
      $<${_cxx_pgi}:>
      $<${_fortran_cray}:-K trap=fp>
      $<${_cxx_cray}:-K trap=fp>
      # Flang has no FPE trapping option.
      $<${_fortran_llvmflang}:>
      $<${_cxx_clang}:-ftrapv>
      $<${_cxx_appleclang}:-ftrapv>
      )
endif ()

#
# Keep clang from raising FP exceptions in unused vector lanes, so that
# trapping them at run time works.
#
add_library(Flags_FP_EXCEPTIONS INTERFACE)
add_library(AMReX::Flags_FP_EXCEPTIONS ALIAS Flags_FP_EXCEPTIONS)

if (NOT CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
   if (AMReX_HIP)
      # The AMDGPU device pass does not support the flag.
      target_compile_options ( Flags_FP_EXCEPTIONS
         INTERFACE
         "$<${_cxx_clang}:SHELL:-Xarch_host -ffp-exception-behavior=maytrap>"
         )
   else ()
      target_compile_options ( Flags_FP_EXCEPTIONS
         INTERFACE
         $<${_cxx_clang}:-ffp-exception-behavior=maytrap>
         $<${_cxx_appleclang}:-ffp-exception-behavior=maytrap>
         )
   endif ()
endif ()

#
# Unset all the variables defined in this module
#
foreach (_lang cxx fortran)
   foreach (_comp gnu intel pgi cray clang appleclang msvc)
      unset(_${_lang}_${_comp})
      unset(_${_lang}_${_comp}_dbg)
      unset(_${_lang}_${_comp}_rel)
   endforeach ()
endforeach ()
