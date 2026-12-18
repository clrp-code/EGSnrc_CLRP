/*
###############################################################################
#
#  EGSnrc egs++ glib geometry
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
#                   Hannah Gallop
#
###############################################################################
#
#  egs_glib was developed for the Carleton Laboratory for Radiotherapy Physics.
#
###############################################################################
*/

/*! \file egs_glib.cpp
 * \brief The createGeometry function for the library shim
 *  \author Randle Taylor (randle.taylor@gmail.com)
 **/

#include <algorithm>
#include <map>
#include <iostream>
#include <istream>
#include <locale>
#include <sstream>
#include <string>
#include <fstream>
#include "egs_input.h"
#include "egs_functions.h"
#include "egs_transformations.h"
#include "egs_glib.h"

#include "../egs_nd_geometry/egs_nd_geometry.h"
#include "../egs_planes/egs_planes.h"
#ifdef HAS_GZSTREAM
#include "../egs_autoenvelope/gzstream.h"
#endif


bool collapseSpaces(char lhs, char rhs) { return (lhs == rhs) && (lhs == ' '); }

/*! \brief Split a string on input delimeter */
std::vector<std::string> &split(const std::string &s, char delim, std::vector<std::string> &elems) {
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, delim)) {
        elems.push_back(item);
    }
    return elems;
}


/*! \brief Split a string on input delimeter */
std::vector<std::string> split(std::string &s, char delim) {
    std::vector<std::string> elems;
    std::string::iterator new_end = std::unique(s.begin(), s.end(), collapseSpaces);
    s.erase(new_end, s.end());
    split(s, delim, elems);
    return elems;
}

/*! \brief trim whitespace from start of string */
static inline std::string &ltrim(std::string &s) {
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), std::not1(std::ptr_fun<int, int>(std::isspace))));
    return s;
}

/*! \brief trim whitespace from end of string */
static inline std::string &rtrim(std::string &s) {
    s.erase(std::find_if(s.rbegin(), s.rend(), std::not1(std::ptr_fun<int, int>(std::isspace))).base(), s.end());
    return s;
}

/*! \brief trim whitespace from both ends of string */
static inline std::string &trim(std::string &s) {
    return ltrim(rtrim(s));
}


static inline std::string &nospaces(string &s){
    s.erase( std::remove_if( s.begin(), s.end(), ::isspace ), s.end() );
    return s;
}


vector<string> getSearchPaths(string density_path){
    /* see https://github.com/nrc-cnrc/EGSnrc/commit/1de38babafcf804150b448c32ab8cad0e5b54c63
     * for density path search order */

    vector<string> paths;
    paths.push_back(density_path);

    string eh = getenv("EGS_HOME");
    string hh = getenv("HEN_HOUSE");

    if (eh.back() != '/') {
        eh += '/';
    }
    if (hh.back() != '/') {
        hh += '/';
    }
    paths.push_back(eh + "pegs4/density_corrections/" + density_path);
    paths.push_back(eh + "pegs4/density_corrections/elements/" + density_path);
    paths.push_back(eh + "pegs4/density_corrections/compounds/" + density_path);
    paths.push_back(eh + "pegs4/density/" + density_path);
    paths.push_back(hh + "pegs4/density_corrections/elements/" + density_path);
    paths.push_back(hh + "pegs4/density_corrections/compounds/" + density_path);

    return paths;
}


EGS_Float getDensityFromCorFile(string fname){

    vector<string> paths = getSearchPaths(fname);

    for (size_t i = 0; i < paths.size() ; i++){
        ifstream f(paths[i].c_str());

        if (f) {
            string line;
            getline(f, line);  // med name line
            getline(f, line);  // density line
            return atof(trim(split(trim(line), ' ')[2]).c_str());
        }

    }

    return -1;
}


/*! \brief parse density file */
map<string, EGS_Float> getMedRhos(ifstream &in) {
    const string med_delim = "medium=";
    const string rho_delim = "rho=";
    const string density_delim = "densitycorrectionfile=";
    string cur_med_name;
    EGS_Float cur_density;
    map<string, EGS_Float> med_rhos;

    while (in) {
        string line;
        getline(in, line);
        string lline(line);
        transform(line.begin(), line.end(), lline.begin(), ::tolower);

        bool new_med = nospaces(lline).find(med_delim) != string::npos;

        if (new_med) {

            cur_med_name = trim(split(trim(split(line, '=')[1]), ',')[0]);

            bool rho_found = false;

            while (in) {
                getline(in, line);
                lline = line;
                transform(line.begin(), line.end(), lline.begin(), ::tolower);
                bool rho_found = nospaces(lline).find(rho_delim) != string::npos;
                bool next_med_found = nospaces(lline).find(med_delim) != string::npos;
                bool den_file_found = nospaces(lline).find(density_delim) != string::npos;
                if (next_med_found){
                    egsFatal("Unable to determine density for %s ", cur_med_name.c_str());
                }else if (rho_found){
                    cur_density = atof(trim(split(trim(split(line, '=')[1]), ',')[0]).c_str());
                    med_rhos[cur_med_name] = cur_density;
                    break;
                }else if(den_file_found){
                    string density_f = trim(split(trim(split(line, '=')[1]), ',')[0]);
                    cur_density = getDensityFromCorFile(density_f + ".density");
                    if (cur_density >= 0){
                        med_rhos[cur_med_name] = cur_density;
                        break;
                    } else {
                        egsInformation("Failed to retrieve %s density from egs_home/pegs4", cur_med_name.c_str());
                        egsFatal("or HEN_HOUSE/pegs4\nWas looking for %s\n", (density_f+".density").c_str());
                    }
                }
            }
        }
    }

    return med_rhos;
}

EGS_BaseGeometry *readEGSPhant(istream &data, map<string, EGS_Float> med_rhos) {

    int nmed;
    data >> nmed;

    // read in media names and create map from phant medium code character to egs++ name
    map<char, string> phant2egs;
    map<char, int> phant2egs_idx;
    string phant_meds_str = "123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
    for (int i=0; i < nmed; i++) {
        string med;
        data >> med;
        char med_key = phant_meds_str.at(i);
        phant2egs_idx[med_key] = EGS_BaseGeometry::addMedium(med);
        phant2egs[med_key] = med;
    }

    // estepe is ignored!
    for (int i=0; i < nmed; i++) {
        EGS_Float estepe;
        data >> estepe;
    }

    /* read in all bounds and create the geometry */
    int nx, ny, nz, nreg;
    vector<EGS_Float> xbounds, ybounds,zbounds;
    EGS_Float bound;
    data >> nx >> ny >> nz;
    nreg = nx*ny*nz;

    for (int i=0; i < nx+1; i++) {
        data >> bound;
        xbounds.push_back(bound);
    }
    for (int i=0; i < ny+1; i++) {
        data >> bound;
        ybounds.push_back(bound);
    }
    for (int i=0; i < nz+1; i++) {
        data >> bound;
        zbounds.push_back(bound);
    }

    /* now we've got all geometry information so construct our geom */
    EGS_PlanesX *xp = new EGS_PlanesX(xbounds,"",EGS_XProjector("x-planes"));
    EGS_PlanesY *yp = new EGS_PlanesY(ybounds,"",EGS_YProjector("y-planes"));
    EGS_PlanesZ *zp = new EGS_PlanesZ(zbounds,"",EGS_ZProjector("z-planes"));
    EGS_XYZGeometry *result = new EGS_XYZGeometry(xp,yp,zp);

    // read in region media and set them in the geometry
    char cur_med;
    for (int i=0; i < nreg ; i++) {
        data >> cur_med;
        result->setMedium(i, i, phant2egs[cur_med]);
    }

    // read in region rhos and set the relative rho value if required
    EGS_Float cur_rho;
    for (int i=0; i < nreg ; i++) {

        data >> cur_rho;

        string reg_med = EGS_BaseGeometry::getMediumName(result->medium(i));
        if (med_rhos.find(reg_med) != med_rhos.end()) {
            if (cur_rho != med_rhos[reg_med]) {
                result->setRelativeRho(i, i, cur_rho/med_rhos[reg_med]);
            }
        }
        else {
            egsFatal("While constructing geometry from egsphant file, the medium %s was not found in the density file\n", reg_med.c_str());
        }
    }

    return result;

}

bool isGZip(istream &vfile) {
    return (vfile.get() == 0x1f && vfile.get() == 0x8b);
}

/*! \brief read egsphant file and construct an XYZ Geometry from it */
EGS_BaseGeometry *parse_egsphant(string fpath, map<string, EGS_Float> med_rhos) {

    ifstream data(fpath.c_str(), ios::binary);

    if (!data) {
        return 0;
    }
    EGS_BaseGeometry *result;
    if (isGZip(data)) {
#ifdef HAS_GZSTREAM
        data.close();
        igzstream gzf(fpath.c_str());
        result = readEGSPhant(gzf, med_rhos);
        gzf.close();
#else
        egsWarning("Tried to read gzipped egsphant but egs_glib was not compiled with gzip support\n");
        return 0;
#endif
    }
    else {
        data.close();
        ifstream tdata(fpath.c_str());
        result = readEGSPhant(tdata, med_rhos);
    }

    return result;
}

static bool EGS_GLIB_LOCAL inputSet = false;

extern "C" {

    static void setInputs() {
        inputSet = true;

        setBaseGeometryInputs(false);

        geomBlockInput->getSingleInput("library")->setValues({"egs_glib"});

        // Format: name, isRequired, description, vector string of allowed values
        auto typePtr = geomBlockInput->addSingleInput("type", false, "The type of external geometry: a geometry definition read from an include file, or an egsphant file. Defaults to external.", {"external", "egsphant"});

        auto egsphantPtr = geomBlockInput->addSingleInput("egsphant file", true, "The path to an egsphant file (optionally gzipped, if egs_glib was compiled with gzip support).");
        egsphantPtr->addDependency(typePtr, "egsphant");

        auto densityPtr = geomBlockInput->addSingleInput("density file", false, "The path to a density file (e.g. a material.dat file) giving the default density of each medium of the egsphant. If omitted, default media densities are used.");
        densityPtr->addDependency(typePtr, "egsphant");

        // Not used for an egsphant geometry
        auto includePtr = geomBlockInput->addSingleInput("include file", false, "The path to a file holding a 'geometry definition' input block. Required unless type = egsphant.");
        includePtr->addDependency(egsphantPtr, "", true);
    }

    EGS_GLIB_EXPORT string getExample() {
        string example;
        example = {
            R"(
    # Example of egs_glib
    #:start geometry:
        name = my_glib
        library = egs_glib
        include file = /path to some external file/
    :stop geometry:

    # Example of egs_glib for an egsphant file
    #:start geometry:
        name = my_phantom
        library = egs_glib
        type = egsphant
        egsphant file = /path to some file.egsphant/
        density file = /path to some material.dat/
    :stop geometry:
)"};
        return example;
    }

    EGS_GLIB_EXPORT shared_ptr<EGS_BlockInput> getInputs() {
        if(!inputSet) {
            setInputs();
        }
        return geomBlockInput;
    }

    /*! createGeometry function for glib shim */
    EGS_GLIB_EXPORT EGS_BaseGeometry *createGeometry(EGS_Input *input) {

        if (!input) {
            egsWarning("createGeometry(egs_glib): null input?\n");
            return 0;
        }

        vector<string> gtype_choices;
        gtype_choices.push_back("external");
        gtype_choices.push_back("egsphant");

        int gtype = input->getInput("type", gtype_choices, 0);

        EGS_BaseGeometry *final = 0;
        if (gtype == 0) {

            EGS_Input *egs_geom_input = input->takeInputItem("geometry definition");
            if (!egs_geom_input) {

                egsWarning("createGeometry(egs_glib): missing `geometry definition` input\n");
                return 0;
            }

            final = EGS_BaseGeometry::createGeometry(egs_geom_input);

            delete egs_geom_input;
        }
        else {
            // paths may hold an environment variable, e.g. $EGS_HOME
            string egsphant_file;
            input->getInput("egsphant file", egsphant_file);
            egsphant_file = egsExpandPath(egsphant_file);

            string density_file;
            bool missing_rho = input->getInput("density file", density_file) != 0;
            density_file = egsExpandPath(density_file);
            map<string, EGS_Float> default_med_rho;
            if (missing_rho) {
                egsWarning("\n\nEGS_Glib::EgsPhant input Missing 'density file' key. Default media densities will be used. \n\n");
            }
            else {

                ifstream rho_data(density_file.c_str());

                if (!rho_data) {
                    egsFatal("\n\nEGS_Glib::EgsPhant unable to open density file '%s'.", density_file.c_str());
                    return 0;
                }

                default_med_rho = getMedRhos(rho_data);
            }

            final = parse_egsphant(egsphant_file, default_med_rho);
            if (!final) {
                egsWarning("createGeometry(egs_glib): unable to read egsphant file '%s'\n", egsphant_file.c_str());
            }
        }

        if (!final) {
            egsWarning("createGeometry(egs_glib): unable to create geometry\n");
            return 0;
        }

        final->setName(input);

        return final;

    }

}
