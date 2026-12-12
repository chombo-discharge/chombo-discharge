import os
import glob
import argparse
import sys
import configparser
import subprocess
import time
import re
from subprocess import DEVNULL

# This script requires Python3.5 to work properly
MIN_PYTHON = (3,5)
if sys.version_info < MIN_PYTHON:
    sys.exit("Python %s.%s or later is required.\n" % MIN_PYTHON)
    
# --------------------------------------------------
# Set up arguments that can be passed into this
# script
# --------------------------------------------------
parser = argparse.ArgumentParser()

parser.add_argument('--compile',   help="Compile executables.",                          action='store_true')
parser.add_argument('--silent',    help="Turn off unnecessary output.",                  action='store_true')
parser.add_argument('--clean',     help="Do a clean compile.",                           action='store_true')
parser.add_argument('--benchmark', help="Generate benchmark files only.",                action='store_true')
parser.add_argument('--no_exec',   help="Do not run executables.",                       action='store_true')
parser.add_argument('--compare',   help="Compare output against benchmarks (h5diff).",   action='store_true')
parser.add_argument('-mpi',        help="Use MPI or not",         type=str, default=None,  required=False)
parser.add_argument('-petsc',      help="Compile with PETSC",     type=str, default=None,  required=False)
parser.add_argument('-hdf',        help="Use HDF5 or not",        type=str, default=None,  required=False)
parser.add_argument('-openmp',     help="Use OpenMP or not",      type=str, default=None,  required=False)
parser.add_argument('-debug',      help="Build with debug symbols (DEBUG=TRUE/FALSE)", type=str, default=None, required=False)
parser.add_argument('-opt',        help="Optimisation level (OPT=HIGH/FALSE)",         type=str, default=None, required=False)
parser.add_argument('-particle_precision', help="Particle payload precision (PARTICLE_PRECISION=DOUBLE/FLOAT)", type=str, default=None, required=False)
parser.add_argument('-dim',        help="Test dimensionality (2, 3, or RZ for axisymmetric)", type=str, default=None, choices=['2', '3', 'RZ'], required=False)
parser.add_argument('-tolerance',  help="Tolerance for --compare, relative to the largest value of each variable (default: exact)", type=float, default=None, required=False)
parser.add_argument('-cores',      help="Number of cores to use", type=int, default=2,        required=False)
parser.add_argument('-exec_mpi',   help="MPI run command.",       type=str, default="mpirun", required=False)
parser.add_argument('-suites',     help="Test suite (e.g. 'geometry' or 'field')", nargs='+', default="all")
parser.add_argument('-tests',      help="Individual tests in test suite.", nargs='+', required=False)


args = parser.parse_args()

# --------------
# Base directory.
# --------------
baseDir = os.getcwd()

# ---------
# Exit code
# ---------
ret_code = 0


# -------------------------------------------------------
# Set up test suite. If 'suite' is all, do all test files
# -------------------------------------------------------
test_files = []
if args.suites == "all":
    for file in glob.glob("*.ini"):
        test_files.append(file)
else:
    for s in args.suites:
        file = str(s) + ".ini"
        test_files.append(file)

# --------------------------------
# Print which suites we're running
# --------------------------------
print("Running test suites: " + str(test_files))


# ---------------
# Parse ini files
# ---------------
config = configparser.ConfigParser()
config.read(test_files)

# --------------------------------------------------
# Parse Make.defs.local to extract DIM
# --------------------------------------------------
def get_dim_from_make_defs():
    """ Read DIM from Make.defs.local file. """
    make_defs_path = "../../Submodules/Chombo-3.3/lib/mk/Make.defs.local"
    if not os.path.exists(make_defs_path):
        print("Warning: Could not find " + make_defs_path)
        return None

    try:
        with open(make_defs_path, 'r') as f:
            for line in f:
                # Look for DIM=<value> (ignoring comments and whitespace)
                stripped = line.strip()
                if stripped.startswith('DIM') and '=' in stripped:
                    # Remove comments
                    stripped = stripped.split('#')[0].strip()
                    if stripped.startswith('DIM'):
                        parts = stripped.split('=')
                        if len(parts) == 2:
                            dim_value = parts[1].strip()
                            if dim_value in ('2', '3'):
                                return dim_value
                            print("Warning: Could not parse DIM value: " + dim_value)
                            return None
    except Exception as e:
        print("Warning: Error reading " + make_defs_path + ": " + str(e))
        return None

    return None

# --------------------------------------------------
# Moron check for running the test suite
# --------------------------------------------------
def pre_check(silent):
    """ Check that chombo-discharge has been appropriately set up with an environment variable.
        Print some error messages and what to do if we can't run anything. """
    print("Running " + __file__ + "...")
    discharge_home = os.environ.get("DISCHARGE_HOME")
    if not discharge_home:
        print("Error: Cannot run regression tests because the DISCHARGE_HOME environment variable has not been set.")
        print("Please set DISCHARGE_HOME, for example: '> export  DISCHARGE_HOME=<directory>'")
        print("Aborting regtest suite")
        exit()

    print("CWD            = " + os.getcwd())
    print("DISCHARGE_HOME = " + discharge_home)

# --------------------------------------------------
# Function that compiles a test
# --------------------------------------------------
def file_dim(dim):
    """ The dimension in output file names: axisymmetric runs are two-dimensional. """
    if dim == 'RZ':
        return '2'
    return dim

def compile_test(silent, build_procs, dim, mpi, omp, hdf, petsc, debug, opt, particle_precision, clean, main):
    """ Set up and run a compilation of the target test. """

    makeCommand = "make "
    if silent:
        makeCommand += "-s "
    makeCommand += "-j" + str(build_procs) + " "

    # Only add arguments if they were specified on command line
    if dim is not None:
        makeCommand += "DIM=" + str(dim) + " "
    if mpi is not None:
        makeCommand += "MPI=" + str(mpi).upper() + " "
    if omp is not None:
        makeCommand += "OPENMPCC=" + str(omp).upper() + " "
    if hdf is not None:
        makeCommand += "USE_HDF=" + str(hdf).upper() + " "
    if petsc is not None:
        makeCommand += "USE_PETSC=" + str(petsc).upper() + " "
    if debug is not None:
        makeCommand += "DEBUG=" + str(debug).upper() + " "
    if opt is not None:
        makeCommand += "OPT=" + str(opt).upper() + " "
    if particle_precision is not None:
        makeCommand += "PARTICLE_PRECISION=" + str(particle_precision).upper() + " "
    if omp is not None and str(omp).upper() == "TRUE":
        makeCommand += "USE_MT=FALSE "

    if clean:
        makeCommand += "clean "
    makeCommand += str(config[str(test)]['exec'])

    print("\t Compiling with   = '" + str(makeCommand) + "'")

    if args.silent:
        exit_code = subprocess.call(makeCommand, shell=True, stdout=DEVNULL, stderr=DEVNULL)
    else:
        exit_code = subprocess.call(makeCommand, shell=True)
    return exit_code

# --------------------------------------------------
# Do a sanity check before trying tests.
# --------------------------------------------------
pre_check(args.silent)

# --------------------------------------------------
# Determine DIM to use: command line takes precedence
# over Make.defs.local
# --------------------------------------------------
if args.dim is not None:
    target_dim = args.dim
else:
    target_dim = get_dim_from_make_defs()
    if target_dim is None:
        print("Warning: DIM not specified on command line and not found in Make.defs.local")
        print("All tests will be run regardless of dimensionality")
        target_dim = None

# --------------------------------------------------
# Run all tests
# --------------------------------------------------
def compare_with_tolerance(regFile, benFile, tolerance, silent):
    """
    Compare a plot file with its benchmark, allowing round-off.

    Each variable of a level data set is compared relative to the largest magnitude of that variable in the benchmark,
    over all levels: the files match if max|a-b| <= tolerance * max|b| for every variable, over the finite values. NaNs
    and infinities must be at the same places in both files, with the same signs. Every other data set (boxes, offsets) must match exactly. The attributes are compared with the
    same relative tolerance, except those of the root group, which carry the git description of the executable.

    Returns 0 if the files match and 1 otherwise.
    """
    try:
        import h5py
        import numpy as np
    except ImportError:
        print("\t -tolerance needs the Python modules h5py and numpy")
        exit(1)

    reg = h5py.File(regFile, "r")
    ben = h5py.File(benFile, "r")

    try:
        numComp = int(ben.attrs["num_components"])
        names   = [str(ben.attrs["component_" + str(i)], "utf-8") if isinstance(ben.attrs["component_" + str(i)], bytes) else str(ben.attrs["component_" + str(i)]) for i in range(numComp)]
        errors  = []

        # Data sets and attributes in either file, below the root group.
        regItems = []
        benItems = []
        reg.visititems(lambda name, obj: regItems.append(name))
        ben.visititems(lambda name, obj: benItems.append(name))

        if sorted(regItems) != sorted(benItems):
            errors.append("the files hold different groups or data sets")
        else:
            maxDiff  = np.zeros(numComp)
            maxValue = np.zeros(numComp)

            for name in benItems:
                regObj = reg[name]
                benObj = ben[name]

                for key in benObj.attrs:
                    if key not in regObj.attrs:
                        errors.append("attribute " + name + "/" + key + " is missing")
                        continue

                    a = regObj.attrs[key]
                    b = benObj.attrs[key]

                    if np.issubdtype(np.asarray(b).dtype, np.number) or np.asarray(b).dtype.names is not None:
                        a = np.asarray(a.tolist() if np.asarray(a).dtype.names is not None else a, dtype=float)
                        b = np.asarray(b.tolist() if np.asarray(b).dtype.names is not None else b, dtype=float)

                        if a.shape != b.shape or np.any(np.abs(a - b) > tolerance * np.abs(b)):
                            errors.append("attribute " + name + "/" + key + " differs")
                    elif not np.array_equal(np.asarray(a), np.asarray(b)):
                        errors.append("attribute " + name + "/" + key + " differs")

                if not isinstance(benObj, h5py.Dataset):
                    continue

                a = regObj[()]
                b = benObj[()]

                if name.endswith("data:datatype=0") and name.startswith("level_"):
                    offsets = ben[name.replace("data:datatype=0", "data:offsets=0")][()]

                    if a.shape != b.shape:
                        errors.append(name + " has a different size")
                        continue

                    # The data of each box is stored one variable after the other.
                    for box in range(len(offsets) - 1):
                        numCells = (offsets[box + 1] - offsets[box]) // numComp
                        boxA     = a[offsets[box]:offsets[box + 1]].reshape(numComp, numCells)
                        boxB     = b[offsets[box]:offsets[box + 1]].reshape(numComp, numCells)

                        finiteA = np.isfinite(boxA)
                        finiteB = np.isfinite(boxB)

                        if np.any(np.isnan(boxA) != np.isnan(boxB)):
                            errors.append(name + " has NaNs at different places")

                        if np.any(np.isposinf(boxA) != np.isposinf(boxB)) or np.any(np.isneginf(boxA) != np.isneginf(boxB)):
                            errors.append(name + " has infinities at different places")

                        diff = np.abs(np.where(finiteA & finiteB, boxA, 0.0) - np.where(finiteA & finiteB, boxB, 0.0))
                        vals = np.abs(np.where(finiteB, boxB, 0.0))

                        maxDiff  = np.maximum(maxDiff, diff.max(axis=1, initial=0.0))
                        maxValue = np.maximum(maxValue, vals.max(axis=1, initial=0.0))
                elif not np.array_equal(a, b):
                    errors.append(name + " differs")

            for comp in range(numComp):
                if maxDiff[comp] > tolerance * maxValue[comp]:
                    relative = maxDiff[comp] / maxValue[comp] if maxValue[comp] > 0.0 else float("inf")
                    errors.append("variable '" + names[comp] + "' differs by " + "%.3e" % relative + " of its largest value")

        if not silent:
            for error in errors:
                print("\t " + error)

        return 1 if errors else 0
    finally:
        reg.close()
        ben.close()

for test in config.sections():

    # --------------------------------------------------
    # Check that the configuration parser has the
    # appropriate keys
    # --------------------------------------------------
    do_test = True
    if not config.has_option(str(test), 'directory'):
        print(tests_file + " does not contain option [" + str(test) + "][directory]. Skipping this test")
        do_test = False
    if not config.has_option(str(test), 'exec'):
        print(tests_file + " does not contain option [" + str(test) + "][exec]. Skipping this test")
        do_test = False
    if not config.has_option(str(test), 'input'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][input]. Skipping this test")
    if not config.has_option(str(test), 'output'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][output]. Skipping this test")
    if not config.has_option(str(test), 'benchmark'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][benchmark]. Skipping this test")
    if not config.has_option(str(test), 'nsteps'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][nsteps]. Skipping this test")
    if not config.has_option(str(test), 'plot_interval'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][plot_interval]. Skipping this test")
    if not config.has_option(str(test), 'restart'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][restart]. Skipping this test")
    if not config.has_option(str(test), 'dim'):
        do_test = False
        print(tests_file + " does not contain option [" + str(test) + "][dim]. Skipping this test")        

    # --------------------------------------------------
    # Check dimensionality matches target_dim
    # --------------------------------------------------
    if do_test and target_dim is not None:
        test_dim = str(config[str(test)]['dim'])
        if test_dim != target_dim:
            do_test = False

    # --------------------------------------------------
    # Tests marked with petsc = true need a PETSc build,
    # so they only run when PETSc is enabled
    # --------------------------------------------------
    if do_test and config.has_option(str(test), 'petsc') and config.getboolean(str(test), 'petsc'):
        if args.petsc is None or str(args.petsc).lower() != "true":
            do_test = False

    # --------------------------------------------------
    # If we're not running all tests, check that the test string equals args.test
    # --------------------------------------------------
    if do_test and args.tests:
        do_test = False
        if str(test) in args.tests:
            do_test = True
        
    # --------------------------------------------------
    # If moron check passed, try to run the test
    # --------------------------------------------------
    if do_test:
        # --------------------------------------------------
        # Get test suite parameters from .ini file and
        # convert them to the types that they represent.
        # --------------------------------------------------
        directory  = str(config[str(test)]['directory'])
        dim        = str(config[str(test)]['dim'])
        inputFile  = str(config[str(test)]['input'])
        nplot      = int(config[str(test)]['plot_interval'])
        nsteps     = int(config[str(test)]['nsteps'])
        restart    = int(config[str(test)]['restart'])
        if args.benchmark:
            output     = str(config[str(test)]['benchmark'])
        else:
            output     = str(config[str(test)]['output'])

        start = time.time()

        # --------------------------------------------------
        # Print some information about the regression test
        # being run.
        # --------------------------------------------------
        print("\nRunning regression test '" + str(test) + "'...")
        if args.benchmark:
            print("\t Running benchmark!")

        print("\t Directory is     = " + directory)
        print("\t Input file is    = " + inputFile)

        # --------------------------------------------------
        # Now change to test directory
        # --------------------------------------------------
        os.chdir(baseDir + "/" + directory)

        # --------------------------------------------------
        # Check if executable exists. Recompile test if
        # user has called for it
        # --------------------------------------------------
        run_suite = True
        if args.compile:
            compile_code = compile_test(silent=args.silent,
                                        build_procs=args.cores,
                                        dim=dim,
                                        mpi=args.mpi,
                                        omp=args.openmp,
                                        hdf=args.hdf,
                                        petsc=args.petsc,
                                        debug=args.debug,
                                        opt=args.opt,
                                        particle_precision=args.particle_precision,
                                        clean=args.clean,
                                        main = str(config[str(test)]['exec']))
            if compile_code != 0:
                print("\t Compilation of test '" + str(test) + "' failed. Aborting this regression test.")
                run_suite = False
                ret_code = 1

        # --------------------------------------------------
        # Run the test suite
        # --------------------------------------------------
        if run_suite:
            if args.no_exec:
                print(f'\t Test completed   = {time.time() - start:.2f}s')
            else:
                # --------------------------------------------------
                # Find the executable file with .ex extension
                # Filter by dimensionality to allow multiple .ex files with different dims
                # --------------------------------------------------
                exec_files = glob.glob("*.ex")

                # Filter executables by dimensionality. An axisymmetric executable is a 2D build whose
                # configuration string carries an .RZ token.
                matching_exec = []
                for exec_file in exec_files:
                    dim_match = re.search(r'(\d+)d\.', exec_file)
                    if dim_match:
                        exec_dim = dim_match.group(1)
                        if '.RZ.' in exec_file:
                            exec_dim = 'RZ'
                        if exec_dim == dim:
                            matching_exec.append(exec_file)

                if len(matching_exec) == 0:
                    print("\t Error: No .ex file found with dim=" + str(dim) + " in directory " + directory)
                    run_suite = False
                    ret_code = 1
                elif len(matching_exec) > 1:
                    print("\t Error: Multiple .ex files with dim=" + str(dim) + " found in directory " + directory + ": " + str(matching_exec))
                    print("\t Please ensure only one executable per dimensionality is present.")
                    run_suite = False
                    ret_code = 1
                else:
                    executable = matching_exec[0]

                    print("\t Executable is    = " + executable)
                    print("\t Output files are = " + str(output) + ".stepXXXXXXX." + file_dim(dim) + "d.hdf5")

                # --------------------------------------------------
                # Configure OpenMP and set up the run command
                # --------------------------------------------------
                if run_suite:
                    # Detect if executable has OpenMP support by checking filename
                    has_openmp = "OPENMP" in executable or "OPENMPCC" in executable
                    has_mpi = "MPI" in executable

                    # Determine MPI ranks and OpenMP threads
                    if has_mpi:
                        if has_openmp:
                            # MPI + OpenMP case
                            if args.cores == 1:
                                # Special case: 1 core = 1 MPI rank, 1 OpenMP thread
                                num_mpi_ranks = 1
                                num_omp_threads = 1
                            else:
                                # General case: cores/2 MPI ranks, 2 OpenMP threads
                                num_mpi_ranks = args.cores // 2
                                num_omp_threads = 2

                            os.environ['OMP_NUM_THREADS'] = str(num_omp_threads)
                            os.environ['OMP_PLACES'] = "cores"
                            os.environ['OMP_SCHEDULE'] = "dynamic"
                            os.environ['OMP_PROC_BIND'] = "true"

                            runCommand = args.exec_mpi + " -np " + str(num_mpi_ranks) + " ./" + executable + " " + os.path.abspath(inputFile)
                        else:
                            # MPI only case
                            num_mpi_ranks = args.cores
                            runCommand = args.exec_mpi + " -np " + str(num_mpi_ranks) + " ./" + executable + " " + os.path.abspath(inputFile)
                    else:
                        # No MPI case
                        if has_openmp:
                            os.environ['OMP_NUM_THREADS'] = str(args.cores)
                            os.environ['OMP_PLACES'] = "cores"
                            os.environ['OMP_SCHEDULE'] = "dynamic"
                            os.environ['OMP_PROC_BIND'] = "true"

                        runCommand = "./" + executable + " " + inputFile

                    runCommand = runCommand + " Driver.output_names="  + str(output)
                    runCommand = runCommand + " Driver.plot_interval=" + str(nplot)
                    runCommand = runCommand + " Driver.checkpoint_interval=" + str(nplot)
                    runCommand = runCommand + " Driver.max_steps="     + str(nsteps)

                    if args.benchmark:
                        runCommand = runCommand + " Driver.restart=0"
                    else:
                        runCommand = runCommand + " Driver.restart="     + str(restart)

                    print("\t Executing with   = '" + str(runCommand) + "'")

                    # --------------------------------------------------
                    # Run the executable and print the exit code
                    # --------------------------------------------------
                    #        exit_code = os.system(runCommand)
                    if args.silent:
                        exit_code = subprocess.call(runCommand, shell=True, stdout=DEVNULL, stderr=DEVNULL)
                    else:
                        exit_code = subprocess.call(runCommand, shell=True)

                    if exit_code != 0:
                        print("\t Test run failed with exit code = " + str(exit_code))
                        ret_code = 2
                    else:
                        print(f'\t Test completed   = {time.time() - start:.2f}s')
                        # --------------------------------------------------
                        # Do file comparison if the test ran successfully
                        # --------------------------------------------------
                        if args.benchmark:
                            print("\t Regression test '" + str(test) + "' has generated benchmark files.")
                        elif not args.benchmark and args.compare:
                            # --------------------------------------------------
                            # Glob for all output files that were generated and
                            # compare each one with its benchmark counterpart.
                            # This handles early termination (keepGoing()==false)
                            # and avoids assuming files exist at specific step
                            # numbers derived from nsteps/plot_interval.
                            # --------------------------------------------------
                            output_prefix = str(config[str(test)]['output'])
                            bench_prefix  = str(config[str(test)]['benchmark'])
                            reg_pattern   = "plt/" + output_prefix + ".step*." + file_dim(dim) + "d.hdf5"
                            reg_files     = sorted(glob.glob(reg_pattern))

                            if not reg_files:
                                print("\t No output files found to compare")
                            else:
                                for regFile in reg_files:
                                    benFile = "plt/" + bench_prefix + regFile[len("plt/" + output_prefix):]

                                    if not os.path.exists(benFile):
                                        print("\t Benchmark file(s) not found, generate them with --benchmark")
                                    else:
                                        print("\t Comparing files " + regFile +  " and " + str(benFile))

                                        # The root group of a plot file carries the git description of
                                        # the executable that wrote it (see
                                        # DischargeIO::writeEBHDF5Header). Benchmarks are generated
                                        # from the pre-change tree and compared against the
                                        # post-change tree, so that attribute differs by construction
                                        # and h5diff would otherwise fail every comparison in the
                                        # suite. --exclude-attribute drops the attributes of the named
                                        # object only: everything under /level_N -- the data sets and
                                        # their dt/dx/time/prob_domain/ref_ratio attributes -- is
                                        # still compared, as is /Chombo_global.
                                        #
                                        # With -tolerance, the files are compared by compare_with_tolerance instead.
                                        if args.tolerance is not None:
                                            compare_code = compare_with_tolerance(regFile, benFile, args.tolerance, args.silent)
                                        else:
                                            compare_command = "h5diff --exclude-attribute / " + regFile + " " + benFile
                                            if args.silent:
                                                compare_code = subprocess.call(compare_command, shell=True, stdout=DEVNULL, stderr=DEVNULL)
                                            else:
                                                compare_code = subprocess.call(compare_command, shell=True)

                                        # The result must be acted on whether or not --silent was passed. It used to be
                                        # examined only in the else branch above, so under --silent a mismatch produced
                                        # no output at all -- and ret_code was never set either way, so the suite exited
                                        # 0 on a failed comparison. A regression harness that cannot fail is worse than
                                        # no harness, because it is trusted.
                                        if compare_code != 0:
                                            ret_code = 1
                                            print("\t FILES '" + regFile +  "' AND '" + benFile + "' DO NOT MATCH - REGRESSION TEST FAILED")
                                        elif not args.silent:
                                            print("\t Benchmark test succeeded for files " + regFile +  " and " + str(benFile))

exit(ret_code)
