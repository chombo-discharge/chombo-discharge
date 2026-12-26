#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
#
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Write the option reference of the documentation from the case schemas.

Every binary writes the schema of the cases it runs with `<binary> schema` (or `discharge schema --dim <dim>`). This
script reads the schemas of 2D, 3D and RZ and writes one page per group of classes into source/Reference, with a table
of the options of each block or class. An option that only some dimensions have, or whose default differs between
them, says so. It also writes the functions and constants of expressions, read from Source/Expressions/CD_OperatorTable.cpp.

Usage, from Docs/Sphinx:

    python3 GenerateReference.py schema2d.json schema3d.json schemarz.json

The pages are checked in, so the documentation builds without the binaries. Run the script again after an option
changes.
"""

import json
import os
import re
import sys

DIMS = ["2D", "3D", "RZ"]

RUNTIME = "Can be changed while running."
AT_REGRID = "Can be changed while running; takes effect at the next regrid."

# Pages of classes, in order. A class of the schema that no page names goes to the last page.
PAGES = [
    ("TimeSteppers", "Time steppers", "The classes that ``stepper.type`` selects.", [
        "AdvectionDiffusion", "BrownianWalker", "CdrPlasmaGodunovStepper", "CdrPlasmaImExSdcStepper",
        "DischargeInceptionStepper", "FieldStepper", "GeometryStepper", "ItoKMCGodunovStepper",
        "ItoKMCBackgroundEvaluator", "MeshODEStepper", "RadiativeTransferStepper", "TracerParticleStepper"
    ]),
    ("PlasmaModels", "Plasma models", "The classes that ``stepper.physics.type`` selects. The chemistry they read is "
     "described in the chapters of the CdrPlasma and ItoKMC models.", ["CdrPlasmaJSON", "ItoKMCJSON"]),
    ("CellTaggers", "Cell taggers", "The classes that ``stepper.tagger.type`` selects.", [
        "ExpressionTagger", "RefinementBoxTagger", "AdvectionDiffusionTagger", "DischargeInceptionTagger"
    ]),
    ("Solvers", "Solvers", "The classes that the ``type`` of a solver block of the time stepper selects, such as "
     "``stepper.field.type`` or ``stepper.cdr.type``.", [
         "FieldSolverGMG", "FieldSolverMG", "CdrCTU", "CdrGodunov", "ItoSolver", "EddingtonSP1", "McPhoto",
         "SurfaceODESolver", "MeshODESolver", "TracerParticleSolver"
     ]),
]

# Top-level blocks of the case, in order.
BLOCKS = ["version", "dim", "driver", "mesh", "geometry", "random", "voltage", "parameters", "app", "stepper",
          "derived", "diagnostics"]


def heading(text, char):
    return text + "\n" + char * len(text) + "\n\n"


def escape(text):
    """
    Text from the schema, with the characters that RST would read as markup escaped.
    """
    for c in ["\\", "|", "*", "`", "_"]:
        text = text.replace(c, "\\" + c)
    return text


def literal(value):
    """
    A value as inline RST literal text.
    """
    if isinstance(value, str):
        text = value
    else:
        text = json.dumps(value)
    if text == "":
        return "(empty)"
    return "``" + text + "``"


def type_of(prop):
    """
    The type of an option in words.
    """
    if "oneOf" in prop:
        kinds = [k.get("title", "?") for k in prop["oneOf"]]
        return "function setting (" + ", ".join(kinds) + ")"
    t = prop.get("type", "")
    if isinstance(t, list):
        t = " or ".join(t)
    if t == "array":
        items = prop.get("items", {})
        it = items.get("type", "")
        if isinstance(it, list):
            it = " or ".join(it)
        n = ""
        if "minItems" in prop and prop.get("minItems") == prop.get("maxItems"):
            n = str(prop["minItems"]) + " "
        return "list of " + n + (it + "s" if it else "values")
    if t == "object":
        return "block"
    return t


def split_description(text):
    """
    The description without the runtime sentence, and that sentence, or an empty string.
    """
    text = text or ""
    for sentence in [AT_REGRID, RUNTIME]:
        if text.endswith(sentence):
            return text[:-len(sentence)].rstrip(), sentence
    return text, ""


def per_dim(values):
    """
    One value if every dimension has the same, otherwise the value of each dimension.
    """
    present = [(d, v) for d, v in zip(DIMS, values) if v is not None]
    if not present:
        return ""
    if len(present) == len(DIMS) and all(json.dumps(v) == json.dumps(present[0][1]) for _, v in present):
        return present[0][1]
    return present


def option_rows(props_by_dim, required_by_dim):
    """
    Table rows of the options of one block, merged over the dimensions.
    """
    keys = []
    for props in props_by_dim:
        for k in (props or {}):
            if k not in keys:
                keys.append(k)

    rows = []
    for key in keys:
        props = [(p or {}).get(key) for p in props_by_dim]
        first = next(p for p in props if p is not None)
        description, runtime = split_description(first.get("description", ""))
        description = escape(description)

        notes = []
        bounded = first
        each = ""
        if first.get("type") == "array" and isinstance(first.get("items"), dict) and "properties" not in first["items"]:
            bounded = first["items"]
            each = "Each element "
        if "enum" in bounded:
            notes.append((each + "one of " if each else "One of ") + ", ".join(literal(v) for v in bounded["enum"]) + ".")
        if "minimum" in bounded:
            notes.append((each + "at least " if each else "At least ") + literal(bounded["minimum"]) + ".")
        if "maximum" in bounded:
            notes.append((each + "at most " if each else "At most ") + literal(bounded["maximum"]) + ".")
        if "exclusiveMinimum" in bounded:
            notes.append((each + "larger than " if each else "Larger than ") + literal(bounded["exclusiveMinimum"]) + ".")
        if "x-ebg-unit" in first:
            notes.append("Unit: " + first["x-ebg-unit"] + ".")
        if runtime:
            notes.append(runtime)
        if first.get("x-ebg-level") == "advanced":
            notes.append("Advanced.")
        items = first.get("items", {})
        if isinstance(items, dict) and "properties" in items:
            fields = []
            for name, field in items["properties"].items():
                field_text = "``" + name + "`` (" + type_of(field)
                if name in items.get("required", []):
                    field_text += ", required"
                elif "default" in field:
                    field_text += ", default " + literal(field["default"])
                field_text += ")"
                if field.get("description"):
                    field_text += ": " + escape(field["description"].rstrip("."))
                fields.append(field_text)
            notes.append("Each element is a block with " + "; ".join(fields) + ".")
        missing = [d for d, p in zip(DIMS, props) if p is None]
        if missing:
            notes.append("Not in " + ", ".join(missing) + ".")

        defaults = per_dim([p.get("default") if p is not None and "default" in p else None for p in props])
        required = any(key in (r or []) for r in required_by_dim)
        if isinstance(defaults, str) and defaults == "":
            default = "required" if required else ""
        elif isinstance(defaults, list) and defaults and isinstance(defaults[0], tuple):
            default = "; ".join(d + ": " + literal(v) for d, v in defaults)
        else:
            default = literal(defaults)

        text = description
        if text and not text.endswith("."):
            text += "."
        text = " ".join([text] + notes).strip()
        rows.append((key, type_of(first), default, text))
    return rows


def table(rows):
    """
    A list table of option rows.
    """
    if not rows:
        return "This block has no options of its own.\n\n"
    out = ".. list-table::\n   :header-rows: 1\n   :widths: 22 14 18 46\n\n"
    out += "   * - Option\n     - Type\n     - Default\n     - Description\n"
    for key, t, default, text in rows:
        out += "   * - ``" + key + "``\n"
        out += "     - " + (t or " ") + "\n"
        out += "     - " + (default or " ") + "\n"
        out += "     - " + (text or " ") + "\n"
    return out + "\n"


def function_setting(prop):
    """
    The kinds of a function setting.
    """
    out = "A function setting, an object whose ``kind`` is one of:\n\n"
    for kind in prop["oneOf"]:
        fields = [k for k in kind.get("properties", {}) if k != "kind"]
        out += "* ``" + kind.get("title", "?") + "``: " + ", ".join("``" + f + "``" for f in fields) + "\n"
    return out + "\nSee :ref:`Chap:CaseFunctions`.\n\n"


def block_section(name, blocks, required, title_char):
    """
    The section of one block, with its nested blocks.
    """
    first = next(b for b in blocks if b is not None)
    out = heading("``" + name + "``", title_char)
    description = first.get("description", "")
    if description:
        out += escape(description.rstrip(".")) + ".\n\n"

    if "oneOf" in first:
        return out + function_setting(first)

    props = [(b or {}).get("properties") for b in blocks]
    if not any(props):
        if first.get("type") == "object":
            out += "The block is read as a whole by its owner; its keys are not part of the schema.\n\n"
        else:
            out += "Type: " + type_of(first) + ".\n\n"
        return out

    flat = [{k: v for k, v in (p or {}).items() if not (v.get("type") == "object" and "properties" in v)} for p in props]
    out += table(option_rows(flat, [(b or {}).get("required") for b in blocks]))

    sub_char = {"-": "_", "_": "^", "^": "~"}[title_char]
    for key in (props[0] or {}):
        if (props[0][key].get("type") == "object") and ("properties" in props[0][key]):
            nested = [(p or {}).get(key) for p in props]
            out += block_section(name + "." + key, nested, [], sub_char)
    return out


def operators(source):
    """
    The functions and constants of expressions, read from the OperatorTable constructor: (name, arguments, description)
    for functions and (name, description) for constants.
    """
    text = open(source).read()
    functions = []
    constants = []

    for m in re.finditer(r'function1\("(\w+)",\s*\w+,\s*"([^"]*)"\)', text):
        functions.append((m.group(1), "scalar", m.group(2)))
    for m in re.finditer(r'function2\("(\w+)",\s*\w+,\s*"([^"]*)"\)', text):
        functions.append((m.group(1), "scalar, scalar", m.group(2)))
    for m in re.finditer(r'Operator\{"(\w+)",\s*Kind::Function,\s*\{([^}]*)\},\s*S::(\w+),\s*"([^"]*)"', text):
        args = ", ".join(a.strip().replace("S::", "").lower() for a in m.group(2).split(","))
        functions.append((m.group(1), args, m.group(4)))
    for m in re.finditer(r'constant\("(\w+)",\s*[^,]+,\s*"([^"]*)"\)', text):
        constants.append((m.group(1), m.group(2)))

    return functions, constants


def write(path, text):
    with open(path, "w") as f:
        f.write(text)


def main():
    if len(sys.argv) != 4:
        print("usage: GenerateReference.py schema2d.json schema3d.json schemarz.json")
        sys.exit(1)

    schemas = [json.load(open(f)) for f in sys.argv[1:]]
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "source", "Reference")
    os.makedirs(out_dir, exist_ok=True)

    banner = ".. This page is generated by Docs/Sphinx/GenerateReference.py from the case schemas. Do not edit it.\n\n"

    # The top-level blocks.
    text = banner + ".. _Chap:ReferenceCase:\n\n" + heading("Case blocks", "=")
    text += "The top-level blocks of a case file. The time stepper and its solvers and tagger are listed in "
    text += ":ref:`Chap:ReferenceTimeSteppers`, :ref:`Chap:ReferenceCellTaggers` and :ref:`Chap:ReferenceSolvers`.\n\n"
    for name in BLOCKS:
        blocks = [s["properties"].get(name) for s in schemas]
        if all(b is None for b in blocks):
            continue
        text += block_section(name, blocks, [], "-")
    write(os.path.join(out_dir, "CaseBlocks.rst"), text)

    # The classes.
    defs = [s.get("$defs", {}) for s in schemas]
    named = [c for _, _, _, classes in PAGES for c in classes]
    others = [c for d in defs for c in d if c not in named]
    pages = list(PAGES)
    if others:
        pages.append(("Other", "Other classes", "Classes without a page of their own.", sorted(set(others))))

    for page, title, intro, classes in pages:
        text = banner + ".. _Chap:Reference" + page + ":\n\n" + heading(title, "=") + intro + "\n\n"
        for name in classes:
            blocks = [d.get(name) for d in defs]
            if all(b is None for b in blocks):
                continue
            text += ".. _Chap:Reference" + name + ":\n\n"
            text += block_section(name, blocks, [], "-")
        write(os.path.join(out_dir, page + ".rst"), text)

    # The functions and constants of expressions.
    source = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Source", "Expressions",
                          "CD_OperatorTable.cpp")
    functions, constants = operators(source)
    text = banner.replace("from the case schemas", "from Source/Expressions/CD_OperatorTable.cpp")
    text += ".. _Chap:ReferenceOperators:\n\n" + heading("Functions and constants of expressions", "=")
    text += "Every expression in a case may use these, see :ref:`Chap:CaseExpressions`.\n\n"
    text += heading("Functions", "-")
    text += ".. list-table::\n   :header-rows: 1\n   :widths: 16 24 60\n\n   * - Function\n     - Arguments\n     - Description\n"
    for name, args, description in functions:
        text += "   * - ``" + name + "``\n     - " + args + "\n     - " + description + "\n"
    text += "\n" + heading("Constants", "-")
    text += ".. list-table::\n   :header-rows: 1\n   :widths: 16 84\n\n   * - Constant\n     - Description\n"
    for name, description in constants:
        text += "   * - ``" + name + "``\n     - " + description + "\n"
    write(os.path.join(out_dir, "Operators.rst"), text + "\n")


if __name__ == "__main__":
    main()
