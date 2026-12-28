/*
###############################################################################
#
#  EGSnrc egs++ test: the density scaling of auto envelopes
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
*/

/*! \file envelope_density_test.cpp
 *  \brief Check when EGS_AEnvelope asks its geometries for density scaling.
 *
 * The transport calls hasRhoScaling() at every step. An auto envelope without
 * density scaling used to ask all of its inscribed geometries each time, so a
 * step took longer with every copy. After finishInitialization() it must give
 * the answer without asking them.
 *
 * Densities from an egsphant file are only read by finishInitialization(). An
 * envelope that was asked before that, as a composite geometry around it does
 * when it is created, must still find them, in its base geometry and in an
 * inscribed geometry.
 *
 * Exit status 0 if every check passes.
 */

#include "egs_base_geometry.h"
#include "egs_input.h"
#include "egs_functions.h"
#include "egs_vector.h"

#include <cstdio>
#include <string>

using namespace std;

static bool ok = true;

static void check(bool passed, const string &what) {
    printf("%s %s\n", passed ? "PASS" : "FAIL", what.c_str());
    ok = ok && passed;
}

// A sphere around the origin that counts how often it is asked for density
// scaling. Nothing is transported in this test, so howfar finds no boundary.
class CountingSphere : public EGS_BaseGeometry {
public:
    int asked;
    CountingSphere(const string &name) : EGS_BaseGeometry(name), asked(0), type("CountingSphere") {
        nreg = 1;
    }
    bool hasRhoScaling() {
        ++asked;
        return false;
    }
    bool isInside(const EGS_Vector &x) {
        return x.length2() < 0.04;
    }
    int isWhere(const EGS_Vector &x) {
        return isInside(x) ? 0 : -1;
    }
    int inside(const EGS_Vector &x) {
        return isWhere(x);
    }
    int howfar(int ireg, const EGS_Vector &, const EGS_Vector &, EGS_Float &, int * = 0, EGS_Vector * = 0) {
        return ireg;
    }
    EGS_Float hownear(int, const EGS_Vector &x) {
        return fabs(0.2 - x.length());
    }
    const string &getType() const {
        return type;
    }
private:
    string type;
};

// An auto envelope with copies of a geometry at x = 0.5, 1.5, ...
static string envelope(const string &name, const string &type, const string &base,
                       const string &inscribed, int ncopies, const string &shape) {
    string places;
    for (int i = 0; i < ncopies; i++) {
        places += " :start transformation:\n  translation = " + to_string(i) + ".5 0.5 0.5\n :stop transformation:\n";
    }
    return
        ":start geometry:\n name = " + name + "\n library = egs_autoenvelope\n type = " + type +
        "\n base geometry = " + base + "\n:start inscribed geometry:\n inscribed geometry name = " + inscribed +
        "\n:start transformations:\n" + places + ":stop transformations:\n"
        ":start region discovery:\n action = discover\n density of random points (cm^-3) = 10000\n"
        ":start shape:\n" + shape + ":stop shape:\n:stop region discovery:\n"
        ":stop inscribed geometry:\n:stop geometry:\n";
}

static string box(const string &name, const string &planes) {
    return
        ":start geometry:\n name = " + name + "\n library = egs_ndgeometry\n type = EGS_XYZGeometry\n"
        " x-planes = " + planes + "\n y-planes = " + planes + "\n z-planes = " + planes + "\n"
        ":start media input:\n media = WATER\n:stop media input:\n:stop geometry:\n";
}

// two voxels of 1 cm, x = 0 to 2, y and z = 0 to 1
static string voxels(const string &name) {
    return
        ":start geometry:\n name = " + name + "\n library = egs_ndgeometry\n type = EGS_XYZGeometry\n"
        " egsphant file = ../repeated_geometries/two_voxels.egsphant\n:stop geometry:\n";
}

static EGS_BaseGeometry *geometry(const string &name) {
    EGS_BaseGeometry *g = EGS_BaseGeometry::getGeometry(name);
    if (!g) {
        egsFatal("Missing geometry %s\n", name.c_str());
    }
    return g;
}

int main() {
    const int ncopies = 4;
    const string sphere = " library = egs_sphere_shape\n radius = 0.21\n";
    CountingSphere *counter = new CountingSphere("counter");

    string spec = ":start geometry definition:\n"
                  + box("water", "-1 5")
                  + envelope("none", "EGS_ASwitchedEnvelope", "water", "counter", ncopies, sphere)
                  + voxels("base_voxels")
                  + ":start geometry:\n name = seed\n library = egs_spheres\n radii = 0.2\n"
                  ":start media input:\n media = AIR\n:stop media input:\n:stop geometry:\n"
                  + envelope("in_base", "EGS_ASwitchedEnvelope", "base_voxels", "seed", 2, sphere)
                  + box("large_water", "-5 5")
                  + voxels("inscribed_voxels")
                  + envelope("in_inscribed", "EGS_AEnvelope", "large_water", "inscribed_voxels", 1,
                             " library = egs_box_shape\n box size = 2.1 1.1 1.1\n"
                             ":start transformation:\n translation = 1 0.5 0.5\n:stop transformation:\n")
                  + " simulation geometry = none\n:stop geometry definition:\n";
    EGS_Input input;
    input.setContentFromString(spec);
    if (!EGS_BaseGeometry::createGeometry(&input)) {
        printf("FAIL: could not create the geometries\n");
        return 1;
    }

    // no density scaling: the copies are not asked once this is known
    EGS_BaseGeometry *none = geometry("none");
    none->finishInitialization();
    check(!none->hasRhoScaling(), "no density scaling");
    counter->asked = 0;
    for (int i = 0; i < 1000; i++) {
        none->hasRhoScaling();
    }
    check(counter->asked == 0, "1000 calls ask the copies " + to_string(counter->asked) + " times, expected 0");

    // densities read from a file after the envelope was asked
    const char *names[] = {"in_base", "in_inscribed"};
    for (int i = 0; i < 2; i++) {
        string name = names[i];
        EGS_BaseGeometry *g = geometry(name);
        int voxel = i ? geometry("large_water")->regions() : 0;
        check(!g->hasRhoScaling(), name + ": no density scaling before the file is read");
        g->finishInitialization();
        check(g->hasRhoScaling(), name + ": density scaling after the file is read");
        check(g->getRelativeRho(voxel) != 1 && g->getRelativeRho(voxel+1) != 1, name + ": densities of the voxels");
    }

    return ok ? 0 : 1;
}
