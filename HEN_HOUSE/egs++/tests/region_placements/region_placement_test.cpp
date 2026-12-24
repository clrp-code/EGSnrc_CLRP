/*
###############################################################################
#
#  Test of child region placements and compact indexing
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

#include "egs_base_geometry.h"
#include "egs_input.h"
#include <iostream>
#include <utility>

using namespace std;

static int failures = 0;

static void check(bool ok, const string &what) {
    if (!ok) {
        cerr << "FAIL " << what << endl;
        ++failures;
    }
}

static EGS_BaseGeometry *geometry(const string &name) {
    EGS_BaseGeometry *g = EGS_BaseGeometry::getGeometry(name);
    if (!g) {
        egsFatal("Missing geometry %s\n", name.c_str());
    }
    return g;
}

static void placements(const string &name, const vector<pair<string, int> > &expected) {
    EGS_BaseGeometry *g = geometry(name);
    const auto children = g->getRegionPlacements();
    check(children.size() == expected.size(), name + " placement count");
    for (size_t i=0; i<children.size() && i<expected.size(); ++i) {
        const auto &child = children[i];
        check(child.geometry == geometry(expected[i].first) && child.offset == expected[i].second,
              name + " placement of " + expected[i].first);
        check(child.offset >= 0 && child.offset + child.geometry->regions() <= g->regions(),
              name + " bounds");
    }
}

// Query the parent at one point inside each shell. The marked properties
// differ between shells and from the preceding single-region geometry.
static void properties(const string &name, int first) {
    EGS_BaseGeometry *g = geometry(name);
    for (int i=0; i<2; ++i) {
        int region = g->isWhere(EGS_Vector(0, 0, i ? 0.8 : 0.5));
        check(region == first + i, name + " isWhere");
        if (region < 0 || region >= g->regions()) {
            continue;
        }
        check(g->medium(region) == geometry("shells")->medium(i), name + " medium");
        check(g->getRelativeRho(region) == (i ? 1.5 : 1.25), name + " density");
        check(g->getBScaling(region) == (i ? 2.5 : 1.75), name + " field scaling");
        check(g->hasBooleanProperty(region, 1) == (i == 1), name + " flag");
    }
    check(g->getRelativeRho(g->regions()) == 1, name + " past last region");
    check(g->getBScaling(-1) == 1, name + " negative index");
}

// Two envelopes with the same parts and the same indexing style have to give
// the same regions along a line through all parts, and the same first region
// of a part that is looked up by its name. The line crosses nsteps faces.
static void sameRegions(const string &name, const string &other, size_t nsteps) {
    EGS_BaseGeometry *g[2] = {geometry(name), geometry(other)};
    check(g[0]->regions() == g[1]->regions(), name + " number of regions");
    const EGS_Vector start(0, 0, -4), u(0, 0, 1);
    vector<int> steps[2], sections[2];
    for (int k=0; k<2; ++k) {
        int region = -1;
        EGS_Vector x = start;
        for (int i=0; i<20; ++i) {
            EGS_Float t = veryFar;
            int medium = -1;
            int next = g[k]->howfar(region, x, u, t, &medium);
            if (next == region) {
                break;
            }
            x += u*t;
            region = next;
            steps[k].push_back(region);
            if (region < 0) {
                break;
            }
            check(region < g[k]->regions() && medium == g[k]->medium(region), g[k]->getName() + " step");
            check(g[k]->isRealRegion(region) && g[k]->hownear(region, x + u*0.01) > 0, g[k]->getName() + " region after a step");
        }
        EGS_GeometryIntersections sec[20];
        int n = g[k]->computeIntersections(-1, 20, start, u, sec);
        for (int i=0; i<n; ++i) {
            sections[k].push_back(sec[i].ireg);
        }
        sections[k].push_back(-1);
    }
    check(steps[0].size() == nsteps && steps[0] == steps[1], name + " howfar");
    check(sections[0].size() == nsteps + 1 && sections[0] == sections[1], name + " computeIntersections");
    for (const char *part : {"small", "shells", "plate", "absent"}) {
        check(g[0]->getGlobalRegionOffset(part) == g[1]->getGlobalRegionOffset(part), name + " offset of " + part);
    }
}

// Query the parent in both regions of a copy of the beads that
// is placed at center, and compare with the regions of its placement.
static void copy(const string &name, size_t index, const EGS_Vector &center) {
    EGS_BaseGeometry *g = geometry(name);
    const auto children = g->getRegionPlacements();
    if (index >= children.size()) {
        check(false, name + " copy index");
        return;
    }
    for (int i=0; i<2; ++i) {
        int region = g->isWhere(center + EGS_Vector(0, 0, i ? 0.3 : 0.1));
        check(region == children[index].offset + i, name + " isWhere in copy");
        check(region >= 0 && g->medium(region) == geometry("beads")->medium(i), name + " medium in copy");
    }
}

// The first region in g of each placement of the geometry target, at any depth.
static void find(EGS_BaseGeometry *g, const EGS_BaseGeometry *target, int start, vector<int> &found) {
    if (g == target) {
        found.push_back(start);
        return;
    }
    for (const auto &child : g->getRegionPlacements()) {
        find(child.geometry, target, start + child.offset, found);
    }
}

int main() {
    EGS_Input input;
    if (input.setContentFromFile("placements.egsinp") || !EGS_BaseGeometry::createGeometry(&input)) {
        return 1;
    }

    geometry("shells")->setBooleanProperty(1, 1, 1);
    placements("shells", {});
    placements("cd", {{"small", 0}, {"shells", 4}, {"small", 6}});
    placements("compact_cd", {{"small", 0}, {"shells", 2}, {"small", 4}});
    placements("envelope", {{"ball", 0}, {"small", 1}, {"shells", 3}});
    placements("compact_envelope", {{"ball", 0}, {"small", 1}, {"shells", 2}});
    placements("fast_envelope", {{"ball", 0}, {"small", 1}, {"shells", 3}});
    placements("compact_fast_envelope", {{"ball", 0}, {"small", 1}, {"shells", 2}});
    placements("fast_plate_envelope", {{"slabs", 0}, {"small", 4}, {"shells", 5}, {"plate", 7}});
    placements("misplaced", {{"ball", 0}, {"shells", 3}});
    placements("nested", {{"ball", 0}, {"compact_cd", 1}});
    placements("copy", {{"shells", 0}});
    placements("stack", {{"small", 0}, {"shells", 2}});
    placements("copies", {{"ball", 0}, {"shells", 1}, {"shells", 3}});
    check(geometry("copies")->isWhere(EGS_Vector(-1, 0, 0.5)) == 1, "first copy");
    check(geometry("copies")->isWhere(EGS_Vector(1, 0, 0.5)) == 3, "second copy");
    placements("smart", {{"slabs", 0}, {"shells", 4}, {"small", 6}});
    placements("priority", {{"shells", 0}, {"small", 2}, {"ball", 4}});
    check(geometry("priority")->isWhere(EGS_Vector(0, 0, 0.5)) == 0, "highest priority wins");

    placements("moving", {{"shells", 0}});
    placements("xyz_repeater", {{"beads", 0}, {"beads", 2}, {"beads", 4}, {"beads", 6}, {"beads", 8}, {"beads", 10}});
    for (int i=0; i<6; ++i) {
        copy("xyz_repeater", i, EGS_Vector(0.5 + i%3, 0.5 + i/3, 0.5));
    }
    check(geometry("xyz_repeater")->isWhere(EGS_Vector(0.01, 0.01, 0.01)) == 12, "space around the xyz copies");
    placements("radial_repeater", {{"off_axis_beads", 0}, {"off_axis_beads", 2}, {"off_axis_beads", 4}, {"off_axis_beads", 6}});
    copy("radial_repeater", 0, EGS_Vector(2, 0, 0));
    copy("radial_repeater", 1, EGS_Vector(0, 2, 0));
    copy("radial_repeater", 2, EGS_Vector(-2, 0, 0));
    copy("radial_repeater", 3, EGS_Vector(0, -2, 0));
    check(geometry("radial_repeater")->isWhere(EGS_Vector(0, 0, 0)) == 8, "space around the radial copies");
    vector<int> found;
    find(geometry("composite_repeater"), geometry("beads"), 0, found);
    check(found == vector<int>({1, 4, 7, 10}), "beads in a repeated envelope");
    check(geometry("composite_repeater")->isWhere(EGS_Vector(-2, 0, 0.3)) == 8, "shell in a repeated envelope");
    placements("lattice", {{"slabs", 0}, {"beads", 4}});
    placements("hexagonal_lattice", {{"ball", 0}, {"beads", 1}});
    for (const char *name : {"lattice", "hexagonal_lattice"}) {
        // two copies of the subgeometry, with the same regions
        copy(name, 1, EGS_Vector(0, 0, 0));
        copy(name, 1, EGS_Vector(1, 0, 0));
    }

    properties("cd", 4);
    properties("compact_cd", 2);
    properties("envelope", 3);
    properties("compact_envelope", 2);
    properties("fast_envelope", 3);
    properties("compact_fast_envelope", 2);
    // ball, small, ball, both shells (outer, inner, outer), ball, outside
    sameRegions("fast_envelope", "envelope", 8);
    sameRegions("compact_fast_envelope", "compact_envelope", 8);
    // from outside directly into the plate: plate, slab 0, small, slabs 0 to 2, shells, slabs 2 and 3, outside
    sameRegions("fast_plate_envelope", "plate_envelope", 12);
    properties("nested", 3);
    properties("smart", 4);
    properties("moving", 0);
    EGS_BaseGeometry *cd = geometry("compact_cd");
    check(cd->getRelativeRho(1) == 0.75 && cd->getBScaling(1) == 0.5, "unassigned base region");
    check(cd->getGlobalRegionOffset("absent") == -1, "search past empty slot");

    cout << "Region placement failures: " << failures << endl;
    return failures ? 1 : 0;
}
