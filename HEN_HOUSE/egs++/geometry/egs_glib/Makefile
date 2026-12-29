###############################################################################
#
#  EGSnrc egs++ makefile to build glib geometry
#  Copyright (C) 2016 Randle E. P. Taylor, Rowan M. Thomson,
#  Marc J. P. Chamberland, D. W. O. Rogers
#
#  This file is part of EGSnrc.
#
#  EGSnrc is free software: you can redistribute it and/or modify it under
#  the terms of the GNU Affero General Public License as published by the
#  Free Software Foundation, either version 3 of the License, or (at your
#  option) any later version.
#
#  EGSnrc is distributed in the hope that it will be useful, but WITHOUT ANY
#  WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
#  FOR A PARTICULAR PURPOSE.  See the GNU Affero General Public License for
#  more details.
#
#  You should have received a copy of the GNU Affero General Public License
#  along with EGSnrc. If not, see <http://www.gnu.org/licenses/>.
#
###############################################################################
#
#  Author:          Randle Taylor, 2016
#
#  Contributors:    Marc Chamberland
#                   Rowan Thomson
#                   Dave Rogers
#                   Reid Townson
#
###############################################################################


include $(EGS_CONFIG)
include $(SPEC_DIR)egspp.spec
include $(SPEC_DIR)egspp_$(my_machine).conf

GZSTREAM =
GZSTREAM_DEF =
GZSTREAM_H =
GZSTREAM_LIB =
ifneq ("$(wildcard gzstream.cpp)","")
GZSTREAM = gzstream
GZSTREAM_DEF = -DBUILD_GZSTREAM -DHAS_GZSTREAM
GZSTREAM_H = gzstream.h
GZSTREAM_LIB = z
endif

DEFS = $(DEF1) $(GZSTREAM_DEF)

library = egs_glib
lib_files = egs_glib $(GZSTREAM)
link2_libs = egspp egs_ndgeometry egs_planes $(GZSTREAM_LIB)

.PHONY: ndgeom clean

include $(SPEC_DIR)egspp_libs.spec

$(make_depend)


$(DSO2)$(library).$(obje): ndgeom ..$(DSEP)egs_nd_geometry$(DSEP)egs_nd_geometry.h \
                ..$(DSEP)egs_planes$(DSEP)egs_planes.h ..$(DSEP)egs_autoenvelope$(DSEP)gzstream.h

$(ABS_DSO)$(libpre)$(library)$(libext): ndgeom

ndgeom:
	cd ..$(DSEP)egs_nd_geometry && $(MAKE)

clean:
	$(REMOVE) $(ABS_DSO)$(libpre)$(library)$(libext) $(DSO2)$(library).$(obje)
