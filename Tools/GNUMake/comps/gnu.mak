GNU_DOT_MAK_INCLUDED = TRUE

########################################################################

ifndef AMREX_CCOMP
  AMREX_CCOMP = gnu
endif

ifndef AMREX_FCOMP
  AMREX_FCOMP = gnu
endif

########################################################################

ifeq ($(USE_CUDA),TRUE)
  ifdef NVCC_CCBIN
    GCC_VERSION_COMP = $(NVCC_CCBIN)
  else
    GCC_VERSION_COMP = g++
  endif
else
  GCC_VERSION_COMP = $(CXX)
endif

gcc_version       = $(shell $(GCC_VERSION_COMP) -dumpfullversion -dumpversion | head -1 | sed -e 's;.*  *;;')
gcc_major_version = $(shell $(GCC_VERSION_COMP) -dumpfullversion -dumpversion | head -1 | sed -e 's;.*  *;;' | sed -e 's;\..*;;')
gcc_minor_version = $(shell $(GCC_VERSION_COMP) -dumpfullversion -dumpversion | head -1 | sed -e 's;.*  *;;' | sed -e 's;[^.]*\.;;' | sed -e 's;\..*;;')

COMP_VERSION = $(gcc_version)

########################################################################

GENERIC_GNU_FLAGS =

ifeq ($(EXPORT_DYNAMIC),TRUE)
  CPPFLAGS += -DAMREX_EXPORT_DYNAMIC
  LIBRARIES += -ldl
  GENERIC_GNU_FLAGS += -rdynamic -fno-omit-frame-pointer
endif

gcc_major_ge_8 = $(shell expr $(gcc_major_version) \>= 8)
gcc_major_ge_9 = $(shell expr $(gcc_major_version) \>= 9)
gcc_major_ge_10 = $(shell expr $(gcc_major_version) \>= 10)
gcc_major_ge_11 = $(shell expr $(gcc_major_version) \>= 11)
gcc_major_ge_12 = $(shell expr $(gcc_major_version) \>= 12)
gcc_major_ge_13 = $(shell expr $(gcc_major_version) \>= 13)
gcc_major_ge_14 = $(shell expr $(gcc_major_version) \>= 14)
gcc_major_ge_15 = $(shell expr $(gcc_major_version) \>= 15)
gcc_major_ge_16 = $(shell expr $(gcc_major_version) \>= 16)

INLINE_LIMIT ?= 43210

ifneq ($(NO_CONFIG_CHECKING),TRUE)
ifneq ($(gcc_major_ge_11),1)
  $(error GCC < 11 not supported)
endif
endif

ifeq ($(THREAD_SANITIZER),TRUE)
  GENERIC_GNU_FLAGS += -fsanitize=thread
endif
ifeq ($(FSANITIZER),TRUE)
  GENERIC_GNU_FLAGS += -fsanitize=address -fsanitize=undefined
  GENERIC_GNU_FLAGS += -fsanitize=pointer-compare -fsanitize=pointer-subtract
  GENERIC_GNU_FLAGS += -fsanitize=builtin -fsanitize=pointer-overflow
endif

ifeq ($(USE_OMP),TRUE)
  GENERIC_GNU_FLAGS += -fopenmp
endif

########################################################################
########################################################################
########################################################################

ifeq ($(AMREX_CCOMP),gnu)

CXX = g++
CC  = gcc

CXXFLAGS =
CFLAGS   =

########################################################################

CXXFLAGS += -Werror=return-type
CFLAGS   += -Werror=return-type

ifeq ($(DEBUG),TRUE)
  CXXFLAGS += -g -O$(DEBUG_OPT_LEVEL) -ggdb -ftrapv
  CFLAGS   += -g -O$(DEBUG_OPT_LEVEL) -ggdb -ftrapv
else
  CXXFLAGS += -g1 -O3
  CFLAGS   += -g1 -O3
  ifneq ($(USE_MATH_ERRNO),TRUE)
    CXXFLAGS += -fno-math-errno
    CFLAGS   += -fno-math-errno
  endif
  ifneq ($(TEST),TRUE)
    # Assume FP exceptions are not trapped, as clang does by default.
    CXXFLAGS += -fno-trapping-math
    CFLAGS   += -fno-trapping-math
  endif
  ifneq ($(USE_COMPILER_DEFAULT_INLINE),TRUE)
    CXXFLAGS += -finline-limit=$(INLINE_LIMIT)
  endif
endif

ifeq ($(DEBUG_LIBSTDCXX),TRUE)
   CPPFLAGS += -D_GLIBCXX_DEBUG
endif

ifeq ($(WARN_ALL),TRUE)
  warning_flags = -Wall -Wextra -Wlogical-op -Wfloat-conversion -Wnull-dereference -Wmisleading-indentation -Wduplicated-cond -Wduplicated-branches -Wmissing-include-dirs

  ifeq ($(WARN_SIGN_COMPARE),FALSE)
    warning_flags += -Wno-sign-compare
  endif

  ifneq ($(USE_CUDA),TRUE)
    # With -Wpedantic I got 650 MB of warnings
    warning_flags += -Wpedantic
  endif

  ifneq ($(WARN_SHADOW),FALSE)
    warning_flags += -Wshadow
  endif

  ifeq ($(gcc_major_ge10),1)
    warning_flags += -Wextra-semi
  endif

  CXXFLAGS += $(warning_flags) -Woverloaded-virtual -Wnon-virtual-dtor
  CFLAGS += $(warning_flags)
endif

# disable warning: newer GNU compilers (e.g., GCC16) warn about constructs deprecated in OpenMP 5.1,
#                  specifically suggesting to replace "#pragma omp master" with "#pragma omp masked".
#                  However, AMReX supports GCC11, which does not implement "#pragma omp masked".
ifeq ($(gcc_major_ge_16),1)
  CXXFLAGS += -Wno-deprecated-openmp
  CFLAGS += -Wno-deprecated-openmp
endif


ifeq ($(WARN_ERROR),TRUE)
  CXXFLAGS += -Werror
  CFLAGS += -Werror
endif

ifeq ($(USE_GPROF),TRUE)
  CXXFLAGS += -pg
  CFLAGS += -pg
endif


ifeq ($(USE_COMPILE_PIC),TRUE)
  CXXFLAGS += -fPIC
  CFLAGS += -fPIC
endif

ifeq ($(ERROR_DEPRECATED),TRUE)
  CXXFLAGS += -Werror=deprecated
  CFLAGS += -Werror=deprecated
endif

########################################################################

ifdef CXXSTD
  CXXSTD := $(strip $(CXXSTD))
  CXXFLAGS += -std=$(CXXSTD)
else
  CXXFLAGS += -std=c++20
endif

CFLAGS   += -std=c11

########################################################################

CXXFLAGS += $(GENERIC_GNU_FLAGS) -pthread
CFLAGS   += $(GENERIC_GNU_FLAGS)

endif # AMREX_CCOMP == gnu

########################################################################
########################################################################
########################################################################

ifeq ($(AMREX_FCOMP),gnu)

FC  = gfortran
F90 = gfortran

FFLAGS   =
F90FLAGS =

########################################################################

ifeq ($(DEBUG),TRUE)

  FFLAGS   += -g -O$(DEBUG_OPT_LEVEL) -ggdb -fcheck=bounds -fbacktrace -Wuninitialized -Wunused -ffpe-trap=invalid,zero -finit-real=snan -finit-integer=2147483647 -ftrapv
  F90FLAGS += -g -O$(DEBUG_OPT_LEVEL) -ggdb -fcheck=bounds -fbacktrace -Wuninitialized -Wunused -ffpe-trap=invalid,zero -finit-real=snan -finit-integer=2147483647 -ftrapv

else

  FFLAGS   += -g1 -O3
  F90FLAGS += -g1 -O3

endif

ifeq ($(USE_GPROF),TRUE)

  FFLAGS += -pg
  F90FLAGS += -pg

endif

ifeq ($(USE_COMPILE_PIC),TRUE)

  FFLAGS += -fPIC
  F90FLAGS += -fPIC

endif

########################################################################

FFLAGS   += -ffixed-line-length-none -fno-range-check -fno-second-underscore
F90FLAGS += -ffree-line-length-none -fno-range-check -fno-second-underscore -fimplicit-none

FMODULES =  -J$(fmoddir) -I $(fmoddir)

########################################################################

ifneq ($(BL_NO_FORT),TRUE)

# ask gfortran the name of the library to link in.  First check for the
# static version.  If it returns only the name w/o a path, then it
# was not found.  In that case, ask for the shared-object version.
gfortran_liba  = $(shell $(F90) -print-file-name=libgfortran.a)
gfortran_libso = $(shell $(F90) -print-file-name=libgfortran.so)

ifneq ($(gfortran_liba),libgfortran.a)  # if found the full path is printed, thus `neq`.
  LIBRARY_LOCATIONS += $(dir $(gfortran_liba))
else
  LIBRARY_LOCATIONS += $(dir $(gfortran_libso))
endif

override XTRALIBS += -lgfortran

quadmath_liba  = $(shell $(F90) -print-file-name=libquadmath.a)
quadmath_libso = $(shell $(F90) -print-file-name=libquadmath.so)

ifneq ($(quadmath_liba),libquadmath.a)
  override XTRALIBS += -lquadmath
else ifneq ($(quadmath_libso),libquadmath.so)
  override XTRALIBS += -lquadmath
endif

FFLAGS   += $(GENERIC_GNU_FLAGS)
F90FLAGS += $(GENERIC_GNU_FLAGS)

endif  # BL_NO_FORT

endif # AMREX_FCOMP == gnu
