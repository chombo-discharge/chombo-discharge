# A custom binary built against chombo-discharge. Build it with the flags chombo-discharge was built with, e.g.
#
#   make -j8 DIM=2 MPI=TRUE OPT=HIGH DEBUG=FALSE
#
# and run cases with 'main<config>.ex run case.json'.

DISCHARGE_HOME ?= @SHARE@

include $(DISCHARGE_HOME)/Lib/Make.custom

ebase := main

include $(CHOMBO_HOME)/mk/Make.example

$(ebaseobject): dependencies

.DEFAULT_GOAL := $(ebase)
