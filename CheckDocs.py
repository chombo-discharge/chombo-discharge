# SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
#
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Fail if any Sphinx page uses a literalinclude directive.

Excerpts cut from the source by line number go stale without a warning when the source changes. The pages link to the
Doxygen pages of the classes they describe instead, and show short hand-written snippets where code helps.
"""

import re
import sys
from pathlib import Path


def find_literalincludes(rst_dir):
    """ Every literalinclude directive in the .rst files under rst_dir, as (file, line number, text). """
    found = []

    for rst_path in sorted(Path(rst_dir).rglob("*.rst")):
        with open(rst_path, encoding="utf-8") as f:
            for lineno, line in enumerate(f, start=1):
                if re.match(r"\s*\.\.\s+literalinclude::", line):
                    found.append((rst_path, lineno, line.strip()))

    return found


if __name__ == "__main__":
    rst_dir = Path(__file__).resolve().parent / "Docs" / "Sphinx" / "source"

    includes = find_literalincludes(rst_dir)

    if includes:
        print("literalinclude is banned in Docs/Sphinx/source: link the Doxygen page instead (the :doxy: role).\n")

        for rst_file, line, text in includes:
            print(f"{rst_file}:{line}: {text}")

        sys.exit(1)

    print("No literalinclude directives in Docs/Sphinx/source.")
