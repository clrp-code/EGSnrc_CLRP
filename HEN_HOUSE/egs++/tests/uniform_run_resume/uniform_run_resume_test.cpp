/*
###############################################################################
#
#  EGSnrc egs++ test: resumed jobs of a uniform run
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

/*
 * The watcher jobs of a uniform run count the *.egsdat files in the output
 * directory to know how many jobs have finished. A job that starts must therefore
 * not leave its file of an earlier run there. It must not lose the results in it
 * either, if the calculation needs them. The test starts job 2 of 3 with such a
 * file and checks where the file is afterwards:
 *
 *  - calculation = resume (or restart): in the working directory, not changed,
 *  - calculation = analyze or combine: in the output directory, not changed,
 *  - calculation = first: deleted,
 *  - a file that cannot be read: in the output directory, not changed,
 *  - check jobs completed = no: in the output directory, not changed.
 *
 * It also checks that the file is complete after each batch, and that the file of
 * the previous batch is kept if the new one cannot be written.
 *
 * Exit status 0 if all cases pass.
 */

#include "egs_application.h"
#include "egs_base_source.h"
#include "egs_functions.h"
#include "egs_rndm.h"
#include "egs_run_control.h"

#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>

#ifdef WIN32
    #include <direct.h>
    #define MAKE_DIR(name) _mkdir(name)
    #define REMOVE_DIR(name) _rmdir(name)
#else
    #include <sys/stat.h>
    #include <unistd.h>
    #define MAKE_DIR(name) mkdir(name,0755)
    #define REMOVE_DIR(name) rmdir(name)
#endif

using namespace std;

static int nfail = 0;

static void printNothing(const char *, ...) {}

static const char *INPUT_NAME = "uniform_run_resume_input";

class TestSource : public EGS_BaseSource {
public:
    TestSource() : EGS_BaseSource("TestSource") {}
    EGS_I64 getNextParticle(EGS_RandomGenerator *, int &, int &, EGS_Float &,
                            EGS_Float &, EGS_Vector &, EGS_Vector &) {
        return 1;
    }
    EGS_Float getEmax() const {
        return 1;
    }
    EGS_Float getFluence() const {
        return 1;
    }
};

class TestApplication : public EGS_Application {
public:
    TestApplication(int argc, char **argv) : EGS_Application(argc,argv) {
        source = new TestSource;
        rndm = EGS_RandomGenerator::defaultRNG();
        initRunControl();
    }
    void describeSimulation() {}
    int ausgab(int) {
        return 0;
    }
    int start() {
        return run->startSimulation();
    }
    // writes the results to the working directory
    void finishBatch() {
        run->finishBatch();
    }
    int outputData() {
        int err = EGS_Application::outputData();
        if (fail) {
            data_out->setstate(ios::badbit); // as if the disk is full
        }
        // not endl, which would write the data to the file at once
        (*data_out) << "end of the results\n";
        return err;
    }
    bool fail = false;
};

static string readFile(const string &name) {
    ifstream in(name.c_str(), ios::binary);
    return string(istreambuf_iterator<char>(in), istreambuf_iterator<char>());
}

static void writeFile(const string &name, const string &text) {
    ofstream out(name.c_str(), ios::binary);
    out << text;
}

static void writeInput(const string &calculation, const string &other) {
    writeFile(string(INPUT_NAME) + ".egsinp",
              ":start run control:\n"
              "    ncase = 300\n"
              "    calculation = " + calculation + "\n" + other +
              ":stop run control:\n");
}

enum Place { Deleted, OutputDir, WorkingDir };

// what startSimulation() returns: < 0, 0 or > 0
enum Status { Error = -1, Starts = 0, NothingToSimulate = 1 };

static bool hasEnd(const string &results) {
    const string end = "end of the results\n";
    return results.size() > end.size() && results.substr(results.size() - end.size()) == end;
}

static void report(const string &name, bool ok) {
    printf("%-52s %s\n", name.c_str(), ok ? "ok" : "FAILED");
    if (!ok) {
        nfail++;
    }
}

// starts a job which has the given results of an earlier run, or none if the text
// is empty. Returns the results of the job.
static string check(const string &name, const string &calculation, const string &other,
                    const string &earlier, Status status, Place expected) {

    writeInput(calculation, other);
    const char *args[] = {"test", "-a", "test", "-i", INPUT_NAME, "-P", "3", "-j", "2", "-u"};
    TestApplication app(10, const_cast<char **>(args));
    EGS_Application::setActiveApplication(&app);

    string in_output = app.constructIOFileName(".egsdat",false);
    string in_working = app.constructIOFileName(".egsdat",true);
    MAKE_DIR(app.getRunDir().c_str());
    if (earlier.size()) {
        writeFile(in_output, earlier);
    }

    int err = app.start();
    bool ok = (err > 0) - (err < 0) == status;
    if (earlier.size()) {
        ok = ok && readFile(in_output) == (expected == OutputDir ? earlier : "");
        ok = ok && readFile(in_working) == (expected == WorkingDir ? earlier : "");
    }

    // the file must be complete although the run goes on
    app.closeDataFiles();
    app.finishBatch();
    string results = readFile(in_working);
    ok = ok && hasEnd(results);

    // the next batch cannot be written
    app.fail = true;
    app.finishBatch();
    ok = ok && readFile(in_working) == results && readFile(in_working + ".previous") == "";

    remove(in_output.c_str());
    remove(in_working.c_str());
    REMOVE_DIR(app.getRunDir().c_str());
    remove((string(INPUT_NAME) + ".egsinp").c_str());

    report(name, ok);
    return results;
}

int main() {
    egsSetInfoFunction(Information, printNothing);
    egsSetInfoFunction(Warning, printNothing);

    string results = check("no earlier results", "first", "", "", Starts, Deleted);
    if (!results.size()) {
        printf("FAILED: no results\n");
        return 1;
    }
    string damaged = "not a number\n", no_check = "    check jobs completed = no\n";

    check("first", "first", "", results, Starts, Deleted);
    check("resume", "resume", "", results, Starts, WorkingDir);
    check("restart", "restart", "", results, Starts, WorkingDir);
    check("resume, the file cannot be read", "resume", "", damaged, Error, OutputDir);
    check("resume, finished jobs are not checked", "resume", no_check, results, Starts, OutputDir);
    check("analyze", "analyze", "", results, NothingToSimulate, OutputDir);
    check("combine", "combine", "", results, NothingToSimulate, OutputDir);

    if (nfail) {
        printf("%d cases FAILED\n", nfail);
        return 1;
    }
    printf("all cases passed\n");
    return 0;
}
