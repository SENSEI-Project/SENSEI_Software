# ===================================================================
#  SENSEI -- build all programs
#
#  Reference build of version 2 (the paper's results):
#  GCC 16.2.0 (MSYS2 MinGW-w64 x86_64), -g -std=gnu17 -march=nocona
#  -mtune=generic, no optimisation, SuiteSparse 7.8.3 headers, linked
#  directly against the distributed DLLs placed in libs/.
#  See BUILD.md and ../DEPENDENCIES.md.
#
#  Usage, from src/ :
#      make -f build/sensei_build.mk          build everything into bin/
#      make -f build/sensei_build.mk dist     runnable folders with the DLLs
#      make -f build/sensei_build.mk clean
#
#  Set OPT=-O2 to build optimised. The calibration will then differ from
#  the published one; see BUILD.md sections 3 and 5.
# ===================================================================

# make's built-in default for CC is 'cc'; use gcc unless CC is given
ifeq ($(origin CC),default)
  CC := gcc
endif
OPT     ?=
CFLAGS  ?= -g -std=gnu17 -march=nocona -mtune=generic $(OPT)
INCLUDE := -I include
LIBDIR  := -L libs
LIBS    := -lsuitesparseconfig -lcholmod -lcolamd -lamd -lccolamd -lcamd \
           -lepanet2 -lm
LDFLAGS := -static-libgcc

CORE    := core/functions_SENSEI.c core/messages_SENSEI.c
HEADERS := include/functions_SENSEI.h include/messages_SENSEI.h

BIN     := bin

# program name  ->  directory holding its .c
PROGS := \
  Calibration_SENSEI:calibration \
  GenerarMedidas_Calibration_SENSEI:calibration \
  Multiperiod_SE_SENSEI:multiperiod_se \
  Emitter_Optimization_Multiperiod_SE:multiperiod_se \
  GenerarMedidas_Multiperiod_SENSEI:multiperiod_se \
  Snapshot_SE_SENSEI:snapshot_se \
  GenerarMedidas_Snapshot_SENSEI:snapshot_se

ifeq ($(OS),Windows_NT)
  EXT := .exe
else
  EXT :=
endif

TARGETS := $(foreach p,$(PROGS),$(BIN)/$(word 1,$(subst :, ,$(p)))$(EXT))

.PHONY: all clean dist
all: $(TARGETS)

# One rule per program, generated.
define RULE
$(BIN)/$(1)$(EXT): $(2)/$(1).c $(CORE) $(HEADERS) | $(BIN)
	$(CC) $(CFLAGS) $$< $(CORE) -o $$@ $(INCLUDE) $(LIBDIR) $(LIBS) $(LDFLAGS)
endef
$(foreach p,$(PROGS),$(eval $(call RULE,$(word 1,$(subst :, ,$(p))),$(word 2,$(subst :, ,$(p))))))

$(BIN):
	mkdir -p $(BIN)

# --- Runnable folders with the runtime DLLs (Windows) ---------------
# DLLDIR must hold the full runtime set listed in BUILD.md section 4
# (the set distributed with the executables).
DLLDIR ?= libs
RUNTIME_DLLS := epanet2.dll libcholmod.dll libamd.dll libcamd.dll \
                libcolamd.dll libccolamd.dll libsuitesparseconfig.dll \
                libopenblas.dll libgfortran-5.dll libquadmath-0.dll \
                libgomp-1.dll libwinpthread-1.dll

dist: all
	@for p in $(foreach p,$(PROGS),$(word 1,$(subst :, ,$(p)))); do \
	  mkdir -p dist/$$p; \
	  cp $(BIN)/$$p$(EXT) dist/$$p/; \
	  for d in $(RUNTIME_DLLS); do \
	    [ -f $(DLLDIR)/$$d ] && cp $(DLLDIR)/$$d dist/$$p/ || \
	      echo "  missing: $$d (copy it from the distributed executables)"; \
	  done; \
	  echo "dist/$$p ready"; \
	done

clean:
	rm -rf $(BIN) dist
