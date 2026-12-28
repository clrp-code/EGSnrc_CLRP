###############################################################################
#
#  EGSnrc egs++ makefile for the test of the density scaling of auto envelopes
#
#  Usage (EGS_CONFIG and HEN_HOUSE set, egs++ libraries built):
#      make            build envelope_density_test
#      make check      run it
#
###############################################################################

include $(EGS_CONFIG)
include $(SPEC_DIR)egspp.spec
include $(SPEC_DIR)egspp_$(my_machine).conf

INCL = -I$(HEN_HOUSE)egs++ -I$(HEN_HOUSE)lib$(DSEP)$(my_machine)

all: envelope_density_test$(EXE)

envelope_density_test$(EXE): envelope_density_test.cpp $(ABS_DSO)$(libpre)egspp$(libext)
	$(CXX) $(INCL) $(DEF1) $(opt) $(lib_link1) envelope_density_test.cpp $(EOUT)$@ $(link2_prefix)egspp$(link2_suffix)

check: envelope_density_test$(EXE)
	.$(DSEP)envelope_density_test$(EXE)

clean:
	$(REMOVE) envelope_density_test$(EXE)

.PHONY: all check clean
