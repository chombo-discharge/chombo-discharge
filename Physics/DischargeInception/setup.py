#!/usr/bin/python
import argparse
import os
import sys
sys.path.append('./python')
import app_main
import app_options

# Get arguments from input script
parser = argparse.ArgumentParser();
parser.add_argument('-discharge_home',  type=str,  help="Source code base directory (default: %(default)s)", default=os.environ.get('DISCHARGE_HOME'))
parser.add_argument('-base_dir',        type=str,  help="Base directory of mini-app (default: %(default)s)", default="MyApplications")
parser.add_argument('-app_name',        type=str,  help="Program folder. An error message is issued if the name already exists (default: %(default)s)", default="MyApplication")
parser.add_argument('-field_solver',    type=str,  help="Field solver (default: %(default)s)", default="FieldSolverMG")
parser.add_argument('-particle_type',   type=str,  help="Tracer particle type (default: %(default)s)", default="TracerParticle<2,2>")
parser.add_argument('-cdr_solver',      type=str,  help="Tracer particle type (default: %(default)s)", default="CdrCTU")

args = parser.parse_args()

# Check if DISCHARGE_HOME and CHOMBO_HOME has been set
discharge_home = args.discharge_home
if not args.discharge_home:
    print("Error: Cannot set application because the DISCHARGE_HOME environment variable has not been set.")
    print("       Please set DISCHARGE_HOME, for example:")
    print( "       >export  DISCHARGE_HOME=<directory>")
else:
    print("DISCHARGE_HOME is " + args.discharge_home)
    print('Setting up problem in directory ' + args.base_dir + "/" + args.app_name)

    app_main.write_template(args)    # Write main file
    app_options.write_template(args) # Write options file

    # Copy the makefile
    os.system('cp ./python/GNUmakefile ' + args.base_dir + "/" + args.app_name + "/GNUmakefile")
    os.system('cp ' + args.discharge_home + '/Source/Geometry/template.ebg ' + args.base_dir + "/" + args.app_name + "/template.ebg")
    print('Problem setup successful')
