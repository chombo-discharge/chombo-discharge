.. _Chap:LibraryExpressions:

Expressions in C++
==================

The expressions of a case (see :ref:`Chap:CaseExpressions`) are compiled by ``Expression`` (:file:`Source/Expressions/CD_Expression.H`), from the functions and constants of an ``OperatorTable`` (:file:`Source/Expressions/CD_OperatorTable.H`) and the variables the caller binds.

.. code-block:: c++

   OperatorTable table = BuildContext::makeOperators(caseJson);   // functions, constants and the case's parameters

   const std::vector<Expression::Variable> variables = {{"E", Expression::Shape::Vector}, {"t", Expression::Shape::Scalar}};

   Expression alpha("1e5 * exp(-2e7 / norm(E))", table, variables);

   const Real inputs[4] = {Ex, Ey, Ez, time};   // three values per vector variable, one per scalar
   const Real value     = alpha.evaluate(inputs);

* The constructor compiles the expression and checks its shapes; an invalid expression stops the run with the error. ``Expression::validate`` checks an expression without stopping.
* ``evaluate(inputs)`` evaluates a scalar expression at one point. The batched ``evaluate(inputs, outputs, n)`` evaluates at ``n`` points at once, such as the cells of a box, with one pointer per input value and per output component.
* A point gives the same result whether it is evaluated alone or in a batch of any size.
* ``usedVariables()`` lists the variables the expression reads, so that a caller fills only those.

``OperatorTable::addParameter`` adds a named value. The functions and constants are listed in :ref:`Chap:ReferenceOperators`.

Function settings
-----------------

A ``FunctionSetting`` (:file:`Source/Case/CD_FunctionSetting.H`) reads a function setting of the case (a constant, an expression or a table; see :ref:`Chap:CaseFunctions`) as a function of the variables the caller binds:

.. code-block:: c++

   FunctionSetting voltage(caseJson["voltage"], "voltage", table, {{"t", Expression::Shape::Scalar}});

   const Real U = voltage(&time);   // the values of the bound variables, as Expression::evaluate takes them

An options table declares a function setting with ``functions(key, description)``; the object it configures reads it as above, with the variables it binds.
``BuildContext::scalarFunctionOfPosition`` and ``vectorFunctionOfPosition`` give function settings of the position as ``std::function`` objects (see :ref:`Chap:BuildContext`).
