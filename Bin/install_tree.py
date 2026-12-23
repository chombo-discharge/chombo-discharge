#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SINTEF Energy Research
#
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Lay out an installation of chombo-discharge, after 'make install' has built the portable libraries and binaries.

The installation is

  <prefix>/bin/discharge, convert_inputs.py      the command line
  <prefix>/bin/discharge2d.ex, discharge3d.ex, dischargerz.ex
                                                 the binaries that run cases, one per dimension that was built
  <prefix>/share/chombo-discharge/               the DISCHARGE_HOME of custom builds: headers of Source, Physics and
                                                 the submodules, the libraries in Lib, Lib/Definitions.make,
                                                 Lib/Make.custom and the custom-build template in Lib/Templates,
                                                 the case templates in Physics/<Module>/Templates, the schemas
                                                 case.schema.<dim>.json, and Chombo's headers (src/<Library>),
                                                 libraries, makefiles and build scripts in Chombo/lib

The binaries are the shared executables of Exec/Discharge built with the configuration token .PORTABLE; the libraries
are the ones with that token.
"""

import argparse
import glob
import os
import shutil
import stat
import subprocess
import sys

HEADER_SUFFIXES = (".H", ".h", ".hpp", ".hh", ".inc")


def copy_headers(source, target):
    """Copy every header under source to the same place under target."""
    for root, _, files in os.walk(source):
        for name in files:
            if name.endswith(HEADER_SUFFIXES):
                destination = os.path.join(target, os.path.relpath(root, source))
                os.makedirs(destination, exist_ok=True)
                shutil.copy2(os.path.join(root, name), destination)


def copy_tree(source, target):
    """Copy a directory, replacing what is there."""
    if os.path.isdir(target):
        shutil.rmtree(target)

    shutil.copytree(source, target, symlinks=False)


def main():
    parser = argparse.ArgumentParser(description="Lay out an installation of chombo-discharge.")
    parser.add_argument("--home", required=True, help="DISCHARGE_HOME of the source tree")
    parser.add_argument("--chombo", required=True, help="CHOMBO_HOME of the source tree (Chombo's lib directory)")
    parser.add_argument("--prefix", required=True, help="directory to install to")
    parser.add_argument("--dims", required=True, help="dimensions that were built: 2, 3 and/or RZ")
    parser.add_argument("--cxxoptflags", required=True, help="optimization flags the installation was built with")
    parser.add_argument("--foptflags", required=True, help="Fortran optimization flags the installation was built with")
    args = parser.parse_args()

    home   = os.path.realpath(args.home)
    chombo = os.path.realpath(args.chombo)
    prefix = os.path.realpath(args.prefix)
    share  = os.path.join(prefix, "share", "chombo-discharge")
    bindir = os.path.join(prefix, "bin")

    os.makedirs(bindir, exist_ok=True)
    os.makedirs(share, exist_ok=True)

    # The binaries, one per dimension.
    names = {"2": ("main2d.*.PORTABLE.ex", "discharge2d.ex"),
             "3": ("main3d.*.PORTABLE.ex", "discharge3d.ex"),
             "RZ": ("main2d.*.RZ.PORTABLE.ex", "dischargerz.ex")}

    binaries = {}

    for dim in args.dims.split():
        pattern, name = names[dim]
        found = glob.glob(os.path.join(home, "Exec", "Discharge", pattern))

        if dim == "2":
            found = [f for f in found if ".RZ." not in f]

        if not found:
            sys.exit("install_tree.py: no portable binary for dim " + dim + " in Exec/Discharge")

        binaries[dim] = os.path.join(bindir, name)
        shutil.copy2(max(found, key=os.path.getmtime), binaries[dim])

    for name in ("discharge", "convert_inputs.py"):
        shutil.copy2(os.path.join(home, "Bin", name), os.path.join(bindir, name))
        mode = os.stat(os.path.join(bindir, name)).st_mode
        os.chmod(os.path.join(bindir, name), mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    # Headers.
    copy_headers(os.path.join(home, "Source"), os.path.join(share, "Source"))
    copy_headers(os.path.join(home, "Physics"), os.path.join(share, "Physics"))
    copy_headers(os.path.join(home, "Submodules", "EBGeometry"), os.path.join(share, "Submodules", "EBGeometry"))
    copy_headers(os.path.join(home, "Submodules", "json", "include"), os.path.join(share, "Submodules", "json", "include"))

    # Case templates: the files of each template, without the output of running it in place.
    outputs = ("run.log", "report.txt")

    for template in glob.glob(os.path.join(home, "Physics", "*", "Templates")):
        module = os.path.basename(os.path.dirname(template))
        target = os.path.join(share, "Physics", module, "Templates")

        os.makedirs(target, exist_ok=True)

        for name in os.listdir(template):
            path = os.path.join(template, name)

            if os.path.isfile(path) and name not in outputs and not name.startswith(("parameters.", "diagnostics.", "pout")):
                shutil.copy2(path, target)

    # Libraries, makefiles and the custom-build template.
    lib = os.path.join(share, "Lib")
    os.makedirs(os.path.join(lib, "Generated"), exist_ok=True)

    for library in glob.glob(os.path.join(home, "Lib", "lib*.PORTABLE.a")):
        shutil.copy2(library, lib)

    for name in ("Definitions.make", "GenerateGitHash.sh"):
        shutil.copy2(os.path.join(home, "Lib", name), lib)

    shutil.copy2(os.path.join(home, "Lib", "Generated", "CD_GitHash.H"), os.path.join(lib, "Generated"))
    copy_tree(os.path.join(home, "Lib", "Templates"), os.path.join(lib, "Templates"))

    with open(os.path.join(home, "Lib", "Make.custom")) as stream:
        custom = stream.read()

    with open(os.path.join(lib, "Make.custom"), "w") as stream:
        stream.write("# Written by 'make install': custom builds use the portable libraries of this installation.\n")
        stream.write("DISCHARGE_HOME    := " + share + "\n")
        stream.write("CHOMBO_HOME       := " + os.path.join(share, "Chombo", "lib") + "\n")
        stream.write("PORTABLE          := TRUE\n")
        stream.write("CD_INSTALLED      := TRUE\n")
        stream.write("CD_GIT_HASH_DONE  := 1\n")
        stream.write("export PORTABLE CD_GIT_HASH_DONE\n\n")
        stream.write(custom)

    # Chombo: headers, makefiles, the scripts the makefiles call and the portable libraries. The makefiles take the
    # headers of each library from src/<Library>, and compile custom binaries with the flags the installation was
    # built with.
    chombo_target = os.path.join(share, "Chombo", "lib")
    os.makedirs(chombo_target, exist_ok=True)

    for library in sorted(os.listdir(os.path.join(chombo, "src"))):
        headers = glob.glob(os.path.join(chombo, "src", library, "*.H"))

        if headers:
            target = os.path.join(chombo_target, "src", library)
            os.makedirs(target, exist_ok=True)

            for header in headers:
                shutil.copy2(header, target)

    copy_tree(os.path.join(chombo, "mk"), os.path.join(chombo_target, "mk"))

    for script in ("mkdep", "chfpp", "cupp"):
        copy_tree(os.path.join(chombo, "util", script), os.path.join(chombo_target, "util", script))

    with open(os.path.join(chombo_target, "mk", "Make.defs.local"), "a") as stream:
        stream.write("\n# Written by 'make install': the flags the installation was built with.\n")
        stream.write("cxxoptflags = " + args.cxxoptflags + "\n")
        stream.write("foptflags   = " + args.foptflags + "\n")

    for library in glob.glob(os.path.join(chombo, "lib*.PORTABLE.a")):
        shutil.copy2(library, chombo_target)

    # The schema of a case, per dimension.
    schemas = {"2": "case.schema.2d.json", "3": "case.schema.3d.json", "RZ": "case.schema.rz.json"}

    for dim, exe in binaries.items():
        with open(os.path.join(share, schemas[dim]), "w") as stream:
            if subprocess.call([exe, "schema"], stdout=stream) != 0:
                sys.exit("install_tree.py: '" + exe + " schema' failed")

    print("install_tree.py: installed chombo-discharge in " + prefix)


if __name__ == "__main__":
    main()
