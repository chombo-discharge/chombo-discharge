include $(DISCHARGE_HOME)/Lib/Definitions.make

# Things for the Chombo makefile system.
ebase    = main
include $(CHOMBO_HOME)/mk/Make.example

# For building this application -- it needs the chombo-discharge source code and every physics module.
$(ebaseobject): dependencies
.DEFAULT_GOAL=$(ebase)

# Relink when the library or a physics library changes.
$(ebase)$(config).ex: $(wildcard $(DISCHARGE_HOME)/Lib/lib*$(config).a)

# Build dependencies if they do not exist.
dependencies:
	$(MAKE) --directory=$(DISCHARGE_HOME) discharge-lib

# Make the physics headers and libraries visible.
XTRACPPFLAGS += $(ADVDIFF_INCLUDE)
XTRACPPFLAGS += $(BROWNIAN_INCLUDE)
XTRACPPFLAGS += $(CDRPLASMA_INCLUDE)
XTRACPPFLAGS += $(DISCHARGEINCEPTION_INCLUDE)
XTRACPPFLAGS += $(ELECTROSTATICS_INCLUDE)
XTRACPPFLAGS += $(GEOMETRYONLY_INCLUDE)
XTRACPPFLAGS += $(ITOKMC_INCLUDE)
XTRACPPFLAGS += $(MESHODE_INCLUDE)
XTRACPPFLAGS += $(RADTRANSFER_INCLUDE)
XTRACPPFLAGS += $(TRACERPARTICLE_INCLUDE)
XTRALIBFLAGS += $(addprefix -l, $(ADVDIFF_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(BROWNIAN_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(CDRPLASMA_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(DISCHARGEINCEPTION_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(ELECTROSTATICS_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(GEOMETRYONLY_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(ITOKMC_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(MESHODE_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(RADTRANSFER_LIB))$(config)
XTRALIBFLAGS += $(addprefix -l, $(TRACERPARTICLE_LIB))$(config)
