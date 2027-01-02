#!/usr/bin/env python3
"""Does make know all headers that each object is compiled from?

usage: check_headers.py FOLDER [FOLDER ...]

When a header changes, make compiles an object again only if the makefiles list
the header for that object. An object that is left out keeps the old layout of
the classes in the header. It then reads the wrong place in memory, which can
give wrong results without any message.

This asks the compiler which files of EGSnrc each object is compiled from, and
compares them with the prerequisites that make has for it. The folders are those
of egs++ (this includes all its libraries) and of user codes. Nothing is compiled
or written.
"""
import collections
import concurrent.futures
import os
import re
import shlex
import subprocess
import sys


def ask_make(folder):
    """Compile commands and prerequisites of all objects made in this folder and
    in those where it calls make: {object: (folder, command)}, {object: {file}}"""
    # -B: all targets, -n: only print the commands, -p: print the rules
    run = subprocess.run([os.environ.get("MAKE", "make"), "-Bnpw"], cwd=folder, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=clean_environment())
    if run.returncode:
        # make stopped, so the objects after that point are not in its output
        sys.exit(f"FAIL {folder}: make stopped with an error\n{run.stderr}")
    commands, prerequisites = {}, collections.defaultdict(set)
    folders = [folder]
    for line in run.stdout.replace("\\\n", " ").splitlines():
        entering = re.match(r"(?:# )?\S*make\S*: Entering directory [`'\"](.*)['\"]$", line)
        if entering:
            folders.append(entering.group(1))
        elif re.match(r"(?:# )?\S*make\S*: Leaving directory ", line):
            folders.pop()
        elif re.search(r"\s-c\s", line) and not line.startswith(("#", "\t")) and " = " not in line:
            words = shlex.split(line)
            if "-o" in words and words[-1].endswith((".cpp", ".cxx", ".cc", ".C", ".c")):
                name = os.path.realpath(os.path.join(folders[-1], words[words.index("-o") + 1]))
                commands[name] = (folders[-1], words)
        else:
            rule = re.match(r"([^\s#=:]+\.(?:o|obj)):\s+([^=]*)$", line)
            if rule:
                name = os.path.realpath(os.path.join(folders[-1], rule.group(1)))
                prerequisites[name] |= {os.path.realpath(os.path.join(folders[-1], word))
                                        for word in rule.group(2).split()}
    return commands, prerequisites


def clean_environment():
    """The environment without the options of the make that started this test"""
    return {key: value for key, value in os.environ.items() if key not in ("MAKEFLAGS", "MFLAGS", "MAKELEVEL")}


def ask_compiler(folder, command):
    """The files of EGSnrc that this command reads: headers, but also a source file
    that another file includes"""
    at = command.index("-o")
    words = [word for word in command[:at] + command[at + 2:] if word != "-c"]
    out = subprocess.run(words + ["-MM"], cwd=folder, check=True, text=True, stdout=subprocess.PIPE).stdout
    files = out.replace("\\\n", " ").split(":", 1)[1].split()
    # -MM leaves out the system headers, but Apple clang lists this file of the SDK
    return {os.path.realpath(os.path.join(folder, name)) for name in files
            if os.path.basename(name) != "SDKSettings.json"}


def main():
    root = os.path.realpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
    failed = checked = 0
    for start in sys.argv[1:]:
        commands, prerequisites = ask_make(start)
        if not commands:
            print(f"FAIL {start}: make has no object to compile here")
            failed += 1
        with concurrent.futures.ThreadPoolExecutor(os.cpu_count()) as pool:
            files = dict(zip(commands, pool.map(lambda c: ask_compiler(*c), commands.values())))
        for name in sorted(commands):
            checked += 1
            missing = sorted(os.path.relpath(file, root) for file in files[name] - prerequisites[name])
            if missing:
                failed += 1
                print(f"FAIL {os.path.basename(name)} ({os.path.relpath(commands[name][0], root)}): "
                      f"make does not know {len(missing)} of {len(files[name])} files: {' '.join(missing)}")
    print(f"{checked} objects checked, {failed} failed")
    return 1 if failed or not checked else 0


if __name__ == "__main__":
    sys.exit(main())
