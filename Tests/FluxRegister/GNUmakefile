AMREX_HOME := ../..

DEBUG	= FALSE

DIM	= 3

COMP    = gcc

USE_MPI   = FALSE
USE_OMP   = FALSE

USE_EB    = TRUE

BL_NO_FORT = TRUE

TINY_PROFILE = FALSE

include $(AMREX_HOME)/Tools/GNUMake/Make.defs

include ./Make.package
include $(AMREX_HOME)/Src/Base/Make.package
include $(AMREX_HOME)/Src/Boundary/Make.package
include $(AMREX_HOME)/Src/AmrCore/Make.package
ifeq ($(USE_EB),TRUE)
  include $(AMREX_HOME)/Src/EB/Make.package
endif

include $(AMREX_HOME)/Tools/GNUMake/Make.rules
