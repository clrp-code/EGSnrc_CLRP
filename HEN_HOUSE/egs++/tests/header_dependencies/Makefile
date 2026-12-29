###############################################################################
#
#  EGSnrc egs++ makefile for the test of the header dependencies
#
#  Usage (EGS_CONFIG and HEN_HOUSE set, needs Python 3):
#      make check      are all headers of each object known to make?
#
###############################################################################

include $(EGS_CONFIG)

PYTHON = python3

all:

check:
	$(PYTHON) check_headers.py $(HEN_HOUSE)egs++ $(addprefix $(HEN_HOUSE)user_codes$(DSEP), egs_app egs_cbct egs_fac) \
		$(wildcard $(EGS_HOME)egs_brachy)

clean:

.PHONY: all check clean
