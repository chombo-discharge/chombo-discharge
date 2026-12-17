import os
import sys

# Write an options file. This should be a separate routine
def write_template(args):
    app_dir = args.base_dir + "/" + args.app_name
    options_filename = app_dir + "/template.inputs"
    optf = open(options_filename, 'w')
    
    # Write plasma kinetics options
    options_files = [args.discharge_home + "/Source/AmrMesh/CD_AmrMesh.options", \
                     args.discharge_home + "/Source/Driver/CD_Driver.options", \
                     args.discharge_home + "/Source/Geometry/CD_ComputationalGeometry.options", \
                     args.discharge_home + "/Source/TracerParticles/CD_TracerParticleSolver.options", \
                     args.discharge_home + "/Source/Electrostatics/CD_" + args.field_solver + ".options", \
                     args.discharge_home + "/Source/ConvectionDiffusionReaction/CD_CdrCTU.options", \
                     args.discharge_home + "/Geometries/" + args.geometry + "/CD_" + args.geometry + ".options", \
                     args.discharge_home + "/Physics/DischargeInception/CD_DischargeInceptionStepper.options",\
                     args.discharge_home + "/Physics/DischargeInception/CD_DischargeInceptionTagger.options"]

    for opt in options_files:
        if os.path.exists(opt):
            f = open(opt, 'r')
            lines = f.readlines()
            optf.writelines(lines)
            optf.write('\n\n')
            f.close()
        else:
            print('Could not find options file (this _may_ be normal behavior) ' + opt)
    optf.close()
