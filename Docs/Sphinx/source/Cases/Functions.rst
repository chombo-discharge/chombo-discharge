.. _Chap:CaseFunctionsAndExpressions:

Functions and expressions
=========================

.. _Chap:CaseFunctions:

Function settings
-----------------

A setting whose value is a function, such as the applied voltage as a function of the time ``t``, is a *function setting*.
It is an object, and its ``kind`` chooses the function:

.. code-block:: json

   { "kind": "constant",   "value": 15e3 }
   { "kind": "constant",   "value": [1.0, 0.0, 0.0] }
   { "kind": "expression", "expr": "U0 * (1 - exp(-t / tau))" }
   { "kind": "table",      "file": "voltage.dat", "of": "t", "columns": [0, 1] }

``constant``
   A number, or a vector of three numbers.

``expression``
   An expression (below) of the variables that the setting is a function of, the parameters of the case and the constants.
   Its value is a scalar or a vector, as the expression gives.

``table``
   Linear interpolation in a table read from two columns of a file.

   * ``file``: the data file, relative to the run directory.
   * ``of``: the expression the table is a function of. It may be left out when the setting is a function of one scalar variable.
   * ``columns``: the columns of the abscissa and the value, counted from 0. Default ``[0, 1]``.
   * ``header``: the data start after the line that equals this text.
   * ``scale``: factors the two columns are multiplied by.
   * ``range``: rows whose scaled abscissa lies outside this range are dropped.
   * ``spacing`` and ``points``: the table is resampled at this many points (default 1000), with ``uniform`` (the default) or ``exponential`` spacing.
   * ``dump``: a file to which the resampled table is written, for checking it.

   Lines that start with ``#`` or ``/`` are comments.

   The numbers of ``scale`` and ``range`` may be expressions of the constants and parameters, such as ``"N * 1E-21"``.
   Outside the table, the value at its nearest end is used.
   A table is a scalar.

Where a setting is a function of something other than the time, the variables are listed with the setting.
For example, the transport data of ``DischargeInception`` are functions of the field ``E`` and the position ``pos`` (see :ref:`Chap:DischargeInceptionModel`), and the right-hand side of ``MeshODE`` is a function of the solution (see :ref:`Chap:MeshODEModel`).

.. _Chap:CaseExpressions:

Expressions
-----------

Expressions are formulas in strings. They appear in function settings, derived variables, diagnostics and the conditions of the ``ExpressionTagger``.
The grammar, from the loosest binding to the tightest:

.. list-table::
   :widths: 35 65
   :header-rows: 1

   * - Syntax
     - Meaning
   * - ``a || b``
     - Logical or.
   * - ``a && b``
     - Logical and.
   * - ``a < b``, ``<=``, ``>``, ``>=``, ``==``, ``!=``
     - Comparison, one per term.
   * - ``a + b``, ``a - b``
     - Sum and difference.
   * - ``a * b``, ``a / b``
     - Product and quotient.
   * - ``-a``, ``+a``, ``!a``
     - Unary minus, plus and logical not.
   * - ``a ^ b``
     - Power, binding to the right.
   * - ``f(a, b)``, ``name``, ``1.5E-3``, ``(a)``
     - Function call, name, number and parentheses.

* Comparisons and logical operators give 1 or 0, and a value is true where it is not 0.
  ``if(c, a, b)`` gives ``a`` where ``c`` is true and ``b`` elsewhere.
* A name is letters, digits and underscores, and does not start with a digit.
  Names of variables are qualified with dots, such as ``stepper.field.E``.
* Every value is a scalar or a vector of three components; in 2D and RZ the third component is 0.
  The component of a vector is selected with ``.x``, ``.y`` or ``.z``, such as ``stepper.field.E.x``.
* Arithmetic on a scalar and a vector applies the scalar to each component, and so do the functions of scalars.
  ``norm``, ``dot`` and ``cross`` take vectors.
* Shapes are checked when the case is read: a scalar setting given a vector expression stops the run.
* Arithmetic follows IEEE rules: a division by zero gives an infinity or NaN.

The functions and constants are listed in :ref:`Chap:ReferenceOperators`.

Parameters
----------

The ``parameters`` block names values that every expression of the case may use.
A parameter is a number, or an expression of the constants and the parameters before it:

.. code-block:: json

   "parameters": {
     "U0": 15e3,
     "tau": 1e-9,
     "N": "atm / (kB * 300)"
   },
   "voltage": { "kind": "expression", "expr": "U0 * (1 - exp(-t / tau))" }

Parameters can be changed on the command line like any other setting, for example ``parameters.U0=20e3``.

Variables of expressions
------------------------

Which variables an expression may use depends on where it is:

* the ``voltage`` is a function of ``t``;
* derived variables, diagnostics and tagger conditions use the published variables and the mesh variables, see :ref:`Chap:CaseVariables`;
* the model functions of a physics module use the variables that module documents.
