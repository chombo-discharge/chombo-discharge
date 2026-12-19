#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 SINTEF Energy Research
#
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Convert a ParmParse input file into a case file.

Each key Prefix.rest of the input file is placed in the block of the case that holds the options of the class Prefix,
with the key rest as it stands. The layout is the one ParmParseBridge flattens back into ParmParse's table, so that the
case gives the same table as the input file:

- Driver, AmrMesh, ComputationalGeometry and Random go to driver, mesh, geometry and random, and PolyhedralGeometryShop
  to geometry.polyhedral.
- A stepper class goes to stepper, with the class as type. Field solvers, CDR, Ito and RTE solvers, physics models and
  taggers go to the blocks field, cdr, ito, rte, physics and tagger of stepper. CDR, Ito and RTE options are shared by
  every species, in a "*" block. With both FieldSolverGMG and FieldSolverAMG options, or FieldSolverMG options, the
  field solver is FieldSolverMG, and the stage options go to its gmg and amg blocks.
- SurfaceODESolver, TracerParticleSolver and MeshODESolver go to surface, tracer and ode of stepper.
- Every other prefix is read by the application itself and goes to app.<Prefix>, and keys without a prefix go to app.
- With options of several steppers, or of several classes for one role, the first in the file takes the role, and the
  options of the others go to app.<Prefix>. Without a stepper, the options of the classes of its roles go to
  app.<Prefix>.

A value of one token is a scalar, and a value of several tokens an array. A token is an integer, a real, true or false,
or else a string. A key defined more than once keeps its last value, which is the one ParmParse reads, at the place of its first definition.
"""

import argparse
import json
import re
import sys

FIXED = {
    "Driver":                 ["driver"],
    "AmrMesh":                ["mesh"],
    "ComputationalGeometry":  ["geometry"],
    "PolyhedralGeometryShop": ["geometry", "polyhedral"],
    "Random":                 ["random"],
}

STEPPERS = ["AdvectionDiffusion", "BrownianWalker", "CdrPlasmaGodunovStepper", "CdrPlasmaImExSdcStepper",
            "DischargeInceptionStepper", "FieldStepper", "ItoKMCGodunovStepper", "MeshODEStepper", "ParticleMergeStepper",
            "RadiativeTransferStepper", "TracerParticleStepper"]

ROLES = {
    "cdr":     ["CdrCTU", "CdrGodunov"],
    "ito":     ["ItoSolver"],
    "rte":     ["EddingtonSP1", "McPhoto"],
    "physics": ["CdrPlasmaJSON", "ItoKMCJSON"],
    "tagger":  ["AdvectionDiffusionTagger", "BrownianWalkerTagger", "CdrPlasmaFieldTagger", "CdrPlasmaStreamerTagger",
                "DischargeInceptionTagger", "ItoKMCFieldTagger", "ItoKMCStreamerTagger", "ParticleMergeTagger",
                "RefinementBoxTagger"],
}

FIELD_SOLVERS = ["FieldSolverGMG", "FieldSolverAMG", "FieldSolverMG"]

SOLVERS = {
    "SurfaceODESolver":     "surface",
    "TracerParticleSolver": "tracer",
    "MeshODESolver":        "ode",
}

INTEGER = re.compile(r"^[+-]?[0-9]+$")
REAL    = re.compile(r"^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eEdD][+-]?[0-9]+)?$")


def value_of(token):
    """ The JSON value of a ParmParse token. """
    if INTEGER.match(token):
        return int(token)
    if REAL.match(token):
        return float(token.replace("d", "e").replace("D", "e"))
    if token == "true":
        return True
    if token == "false":
        return False
    return token


def read_inputs(file_name):
    """ The entries of an input file as (prefix, key, tokens), in file order, each key with its last value. """
    entries = {}

    with open(file_name) as f:
        for number, line in enumerate(f, 1):
            line = line.split("#")[0].strip()

            if not line:
                continue

            if "=" not in line:
                sys.exit(file_name + ":" + str(number) + ": expected key = value")

            name, values = line.split("=", 1)
            name   = name.strip()
            tokens = values.split()

            if not tokens:
                sys.exit(file_name + ":" + str(number) + ": the key '" + name + "' has no value")

            prefix, key = name.split(".", 1) if "." in name else ("", name)

            entries[name] = (prefix, key, tokens)

    return list(entries.values())


def block_at(case, path):
    """ The block of the case at a path, created if it does not exist. """
    block = case
    for key in path:
        block = block.setdefault(key, {})
    return block


def convert(file_name, dim):
    """ Convert an input file into a case. """
    entries  = read_inputs(file_name)
    prefixes = []

    for prefix, _, _ in entries:
        if prefix not in prefixes:
            prefixes.append(prefix)

    # With options of several steppers, or of several classes for one role, the first in the file takes the role and
    # the others go to app, which flattens them back under their own prefixes.
    steppers = [p for p in prefixes if p in STEPPERS]
    others   = steppers[1:]

    fields = [p for p in prefixes if p in FIELD_SOLVERS]
    if "FieldSolverMG" in fields or ("FieldSolverGMG" in fields and "FieldSolverAMG" in fields):
        field_type = "FieldSolverMG"
    elif fields:
        field_type = fields[0]
    else:
        field_type = None

    for role, classes in ROLES.items():
        others += [p for p in prefixes if p in classes][1:]

    # Without a stepper, the classes of its roles are used by the application itself.
    if not steppers:
        others += [p for p in prefixes if p in FIELD_SOLVERS or p in SOLVERS or any(p in c for c in ROLES.values())]

    for prefix in others:
        sys.stderr.write(file_name + ": the options of " + prefix + " go to app." + prefix + "\n")

    case = {"version": 1, "dim": dim}

    for block in ["driver", "mesh", "geometry", "random"]:
        case[block] = {}

    if steppers:
        case["stepper"] = {"type": steppers[0]}

    for prefix, key, tokens in entries:
        values = [value_of(t) for t in tokens]
        value  = values[0] if len(values) == 1 else values

        if prefix == "":
            path = ["app"]
        elif prefix in others:
            path = ["app", prefix]
        elif prefix in FIXED:
            path = FIXED[prefix]
        elif prefix in STEPPERS:
            path = ["stepper"]
        elif prefix in FIELD_SOLVERS:
            path = ["stepper", "field"]
            block_at(case, path)["type"] = field_type
            if field_type == "FieldSolverMG" and prefix == "FieldSolverGMG":
                path = path + ["gmg"]
            elif field_type == "FieldSolverMG" and prefix == "FieldSolverAMG":
                path = path + ["amg"]
        elif prefix in SOLVERS:
            path = ["stepper", SOLVERS[prefix]]
        else:
            role = next((r for r, classes in ROLES.items() if prefix in classes), None)

            if role is None:
                path = ["app", prefix]
            elif role in ["cdr", "ito", "rte"]:
                block_at(case, ["stepper", role])["type"] = prefix
                path = ["stepper", role, "*"]
            else:
                block_at(case, ["stepper", role])["type"] = prefix
                path = ["stepper", role]

        block_at(case, path)[key] = value

    for block in ["driver", "mesh", "geometry", "random"]:
        if not case[block]:
            del case[block]

    return case


def dumps(value, indent=0):
    """ JSON text of a case, with arrays of scalars on one line. """
    pad = "  " * indent

    if isinstance(value, dict):
        if not value:
            return "{}"
        items = [pad + "  " + json.dumps(k) + ": " + dumps(v, indent + 1) for k, v in value.items()]
        return "{\n" + ",\n".join(items) + "\n" + pad + "}"

    if isinstance(value, list):
        return "[" + ", ".join(dumps(v, indent + 1) for v in value) + "]"

    return json.dumps(value)


def main():
    parser = argparse.ArgumentParser(description="Convert a ParmParse input file into a case file.")
    parser.add_argument("inputs",       help="Input file.")
    parser.add_argument("-dim",         help="Dimension the input file is for.", required=True, choices=["2", "3", "RZ"])
    parser.add_argument("-o", "--output", help="Case file to write. Default: standard output.", default=None)
    args = parser.parse_args()

    text = dumps(convert(args.inputs, args.dim)) + "\n"

    if args.output is None:
        sys.stdout.write(text)
    else:
        with open(args.output, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
