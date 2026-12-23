# The source tree and Chombo default to this directory and the Chombo submodule, so a build from here needs no
# environment variables. The sub-builds inherit both. ./configure writes the installation prefix to config.mk.
ifndef DISCHARGE_HOME
DISCHARGE_HOME := $(patsubst %/,%,$(dir $(abspath $(lastword $(MAKEFILE_LIST)))))
endif
CHOMBO_HOME    ?= $(DISCHARGE_HOME)/Submodules/Chombo-3.3/lib
export DISCHARGE_HOME CHOMBO_HOME

-include $(DISCHARGE_HOME)/config.mk

# This orchestrator drives BOTH the Chombo library build (the `chombo' target) and our own
# Source/Physics builds. The payload-precision config token (see Lib/Definitions.make)
# must be visible to every one of those sub-builds so all libraries share a single config string.
# Chombo's makefiles never include Definitions.make, so without pulling the token in here and
# exporting it the app would compute a token-bearing config and then fail to locate the (untagged)
# Chombo libraries. Including Definitions.make sets XTRACONFIG (idempotently); exporting it makes the
# recursive $(MAKE) sub-builds -- Chombo included -- inherit the same token.
include $(DISCHARGE_HOME)/Lib/Definitions.make
export XTRACONFIG

all: discharge-source discharge-physics

chombo:
	$(MAKE) --directory=$(CHOMBO_HOME) USE_EB=TRUE USE_MF=TRUE lib

discharge-lib: discharge-source discharge-physics

discharge-source: chombo
	$(MAKE) --directory=$(DISCHARGE_HOME)/Source

discharge-physics: discharge-source advectiondiffusion brownianwalker cdrplasma electrostatics geometry ito-kmc meshode radiativetransfer dischargeinception tracerparticle

advectiondiffusion: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/AdvectionDiffusion

brownianwalker: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/BrownianWalker

cdrplasma: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/CdrPlasma

electrostatics: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/Electrostatics

geometry: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/Geometry

ito-kmc: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/ItoKMC

meshode: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/MeshODE

radiativetransfer: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/RadiativeTransfer

dischargeinception: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/DischargeInception

tracerparticle: discharge-source
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/TracerParticle

# Install the binaries that run cases, the command line, and what custom builds need, in PREFIX; see
# Bin/install_tree.py for the layout. The libraries and binaries are built without machine-specific flags, with the
# configuration token .PORTABLE, so that they do not mix with a development build. Set the other build flags (MPI,
# USE_HDF, USE_PETSC, ...) as for any build; OPT and DEBUG default to HIGH and FALSE.
#
# Each dimension is built by makes of their own, which compute their configuration afresh: the configuration this make
# exports is removed from their environment. The libraries are built before the binary, because the binary's make
# would otherwise build the Chombo libraries twice at the same time, from its own rules and from its dependencies.
INSTALL_DIMS         ?= 2 3 RZ
PORTABLE_CXXOPTFLAGS ?= -O3 -fno-math-errno
PORTABLE_FOPTFLAGS   ?= -O3

install:
	@if [ -z "$(PREFIX)" ]; then echo "make install needs PREFIX=<directory>, or ./configure --prefix=<directory>"; exit 1; fi
	for dim in $(INSTALL_DIMS); do \
	  for step in "$(DISCHARGE_HOME) discharge-lib" "$(DISCHARGE_HOME)/Exec/Discharge main"; do \
	    set -- $$step; \
	    env -u XTRACONFIG -u CD_CONFIG_PRECISION_DONE -u CD_RZ \
	    $(MAKE) --directory=$$1 DIM=$$dim PORTABLE=TRUE OPT=$(or $(OPT),HIGH) DEBUG=$(or $(DEBUG),FALSE) \
	      cxxoptflags="$(PORTABLE_CXXOPTFLAGS)" foptflags="$(PORTABLE_FOPTFLAGS)" $$2 || exit 1; \
	  done; \
	done
	python3 $(DISCHARGE_HOME)/Bin/install_tree.py --home $(DISCHARGE_HOME) --chombo $(CHOMBO_HOME) --prefix $(PREFIX) \
	  --dims "$(INSTALL_DIMS)" --cxxoptflags="$(PORTABLE_CXXOPTFLAGS)" --foptflags="$(PORTABLE_FOPTFLAGS)"

libclean:
	$(MAKE) --directory=$(DISCHARGE_HOME)/Source pristine

allclean: libclean
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/AdvectionDiffusion pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/BrownianWalker     pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/CdrPlasma          pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/Electrostatics     pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/Geometry           pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/ItoKMC             pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/MeshODE            pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/RadiativeTransfer  pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/DischargeInception pristine
	$(MAKE) --directory=$(DISCHARGE_HOME)/Physics/TracerParticle     pristine
	$(RM) $(DISCHARGE_HOME)/Lib/*.a
	$(RM) -r $(DISCHARGE_HOME)/Lib/Generated

pristine: allclean
	$(MAKE) --directory=$(CHOMBO_HOME) realclean
	find . -type f -name "*.ex" -delete
	find . -type f -name "*.d" -delete
	find . -type f -name "*.o" -delete

.PHONY: install all chombo discharge-lib discharge-physics discharge-source advectiondiffusion brownianwalker cdrplasma electrostatics geometry ito-kmc meshode radiativetransfer dischargeinception tracerparticle libclean allclean pristine
