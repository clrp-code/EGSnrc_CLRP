###############################################################################
#
#  EGSnrc egs++ makefile for the test of resumed jobs of a uniform run
#
#  Usage (EGS_CONFIG, HEN_HOUSE and EGS_HOME set, egs++ libraries built):
#      make            build uniform_run_resume_test
#      make check      run it
#
###############################################################################

include $(EGS_CONFIG)
include $(SPEC_DIR)egspp.spec
include $(SPEC_DIR)egspp_$(my_machine).conf

INCL = -I$(HEN_HOUSE)egs++ -I$(HEN_HOUSE)lib$(DSEP)$(my_machine)

all: uniform_run_resume_test$(EXE)

uniform_run_resume_test$(EXE): uniform_run_resume_test.cpp $(ABS_DSO)$(libpre)egspp$(libext)
	$(CXX) $(INCL) $(DEF1) $(opt) $(lib_link1) uniform_run_resume_test.cpp $(EOUT)$@ $(link2_prefix)egspp$(link2_suffix)

check: uniform_run_resume_test$(EXE)
	.$(DSEP)uniform_run_resume_test$(EXE)

clean:
	$(REMOVE) uniform_run_resume_test$(EXE)

.PHONY: all check clean
