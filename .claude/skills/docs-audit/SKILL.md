---
name: docs-audit
description: Audit a chombo-discharge change against its documentation - the Sphinx pages, the Doxygen comments, the :doxy: links and the options tables - and rebuild the docs with warnings as errors. Use before promoting a PR out of draft, after a PR out of draft changes again, after renaming or adding a class, function or option, or when asked for a docs pass.
---

# Documentation audit of a change

The rules (no `literalinclude`, what goes in Sphinx and what in the headers, American English, no history, examples
not tests, docs in the same PR) are in `CLAUDE.md`, section 4. This is the check that a change keeps them.

Start from what changed: `git diff <base> --name-only`. Then:

1. **No `literalinclude` crept back in**: `python3 CheckDocs.py` passes.
2. **Renamed or removed identifiers in prose.** For a renamed class, function, option, case key or file,
   `grep -rn "<oldName>" Docs/Sphinx/source/ README.md CLAUDE.md .claude/skills/ Physics/*/Templates Exec/Examples`.
   A `:doxy:` link to a renamed class breaks without a warning, so this needs an explicit check.
3. **Options.** An option added, removed or changed in an `Options` table (its default, limits, choices, or whether
   it may change while running) shows in the generated reference automatically. Check that the `.rst` pages that
   describe it in prose, and the templates and examples that set it, still agree.
4. **A new class or function a user calls**: check whether it deserves a mention on the page of its module, with a
   `:doxy:` link, and whether an example shows it.
5. **A changed signature**: update its `@param`/`@return` in the same header. `doxygen Docs/doxygen.conf` fails on a
   missing `@param`, but not on a stale description, nor on an `.rst` page that still describes the old signature.
6. **New `:doxy:` links**: build Doxygen (`doxygen Docs/doxygen.conf`) and check that each target exists under
   `Docs/doxygen/html/` (namespaced classes are mangled, e.g. `classPhysics_1_1CdrPlasma_1_1CdrPlasmaJSON.html`).
7. **Rebuild the Sphinx HTML** with the pinned versions and warnings as errors:
   `cd Docs/Sphinx && python3 -m sphinx -W --keep-going -b html source build/html`. A broken `:ref:` or
   `:numref:` only shows as a warning.

**`CLAUDE.md` and the skills.** When the change renames or removes a file, script, option or function they cite,
or changes a procedure they describe, update them in the same PR.

**Then read the pages the change touches.** `CheckDocs.py` only catches the banned directive. Whether a page still
describes what the code does needs a read-through against the rules: a user guide with no implementation details or
measured numbers, examples cited rather than tests, American English, no history.
