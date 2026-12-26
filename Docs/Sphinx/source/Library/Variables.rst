.. _Chap:LibraryVariables:

Publishing variables
====================

Every object that writes plot data declares its variables once, in a ``VariableTable`` (:file:`Source/Driver/CD_VariableTable.H`).
The table is the list of plot variables, in plot order, and the source of the published variables that derived variables, integrals and the ``ExpressionTagger`` read (see :ref:`Chap:CaseVariables`).

A variable has a name, a unit, a kind, the location in the cell where it is stored, the labels of its components, whether it is plotted, and a function that writes it to one level of a plot file:

.. code-block:: c++

   VariableTable table;

   table.add("phi", "1/m^3", Kind::Cell, Location::Cell::Center, {}, m_plotPhi, plotPhi);
   table.add("vel", "m/s", Kind::Cell, Location::Cell::Center, VariableTable::vectorComponents(), m_plotVelocity, plotVelocity);

* The kind is ``Cell`` for data in the cells of one phase, ``Multiphase`` for data in both phases, and ``Irregular`` for data on the embedded boundary only.
* The components are empty for a scalar, ``VariableTable::vectorComponents()`` (``x``, ``y`` and, in 3D, ``z``) for a vector, or labels of their own, such as species names.
* A variable is plotted if its flag is set, usually from the ``plot_vars`` option of the object.

An object that holds other objects publishes their variables under a prefix with ``append(table, prefix)``: a time stepper appends the tables of its solvers as ``field``, ``cdr.<species>`` and so on, and the ``Driver`` appends the time stepper's table under ``stepper``, the cell tagger's under ``tagger`` and its own (``tags``, ``ranks``, ``levelset``, ``loads``) under ``driver``.
The ``ExpressionTagger`` sees only the variables under ``stepper``. :ref:`Chap:DesignOverview` shows the whole flow.
The plot name of a component is the full name, followed by a dot and the component label for variables with components: ``stepper.field.E.x``.

Solvers return their table from ``Solver::variables()``; time steppers and cell taggers return theirs from ``variables()`` as well, and the ``Driver`` writes the plot file from the combined table.
