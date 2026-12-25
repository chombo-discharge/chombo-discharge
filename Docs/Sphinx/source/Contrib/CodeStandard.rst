.. _Chap:CodeStandard:

Code standard
=============

New code in ``chombo-discharge`` follows the conventions below.
The tools that enforce them (``clang-format``, ``reuse``, ``codespell``, Doxygen with warnings as errors) are described in :ref:`Chap:Contributions`.

Language and namespace
----------------------

The code is C++17.
All code lives in the ``ChomboDischarge`` namespace, which is opened by including :file:`CD_NamespaceHeader.H` after every other include, and closed by including :file:`CD_NamespaceFooter.H` at the end of the file.
Physics modules add a namespace of their own inside it, such as ``Physics::CdrPlasma``.

Files
-----

* One class per file, named after the class with the prefix ``CD_``: :file:`CD_MyClass.H` and :file:`CD_MyClass.cpp`.
* Template and inline definitions go in :file:`CD_MyClassImplem.H`, included at the end of the header.
* Header guards are the file name in upper case, with the dot replaced by an underscore: ``CD_MYCLASS_H``.
* Includes use angle brackets, grouped under the labels ``// Std includes``, ``// Chombo includes`` and ``// Our includes``, in that order; a label without entries is left out.
* Every file starts with the SPDX block, followed by a ``/**`` Doxygen block with ``@file``, ``@brief`` and ``@author``.

A complete header reads

.. code-block:: c++

   /*
    * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
    *
    * SPDX-License-Identifier: GPL-3.0-or-later
    */

   /**
    * @file   CD_MyClass.H
    * @brief  Declaration of MyClass.
    * @author Author name
    */

   #ifndef CD_MYCLASS_H
   #define CD_MYCLASS_H

   // Std includes
   #include <memory>

   // Chombo includes
   #include <LevelData.H>

   // Our includes
   #include <CD_EBAMRData.H>
   #include <CD_NamespaceHeader.H>

   /**
    * @brief What the class does.
    */
   class MyClass
   {
   public:
     /**
      * @brief Compute something on a level.
      * @param[in] a_level Grid level.
      * @return The result.
      */
     Real
     compute(const int a_level) const;

   protected:
     /**
      * @brief Number of things.
      */
     int m_numThings;
   };

   #include <CD_NamespaceFooter.H>

   #include <CD_MyClassImplem.H>

   #endif

Every function has at least a ``@brief``, every parameter a ``@param`` with its direction (``[in]``, ``[out]`` or ``[in,out]``), and every non-void function a ``@return``.

Names
-----

* Classes, structs and namespaces are ``PascalCase``: ``MyClass``.
* Functions are ``camelCase``: ``MyClass::computeFlux``.
* Function arguments start with ``a_``, class members with ``m_`` and static members with ``s_``: ``a_level``, ``m_amr``, ``s_defaultOrder``.
* Local variables are ``camelCase``.

Options and registration
------------------------

A class that reads settings declares them in an options table (see :ref:`Chap:LibraryOptions`).
The table is named by the class, which cases use as the ``type`` of its block.
Option keys are lower case, with words separated by underscores, and options that belong together may be grouped with dots, as ``bc.x.lo``.
Every option has a description, and a default unless a case must give it; numbers have bounds and units where they apply, and options that may change while running are marked ``runtime()``.

.. code-block:: json

   "stepper": {
     "type": "MyStepper",
     "cfl": 0.5,
     "bc.x.lo": ["dirichlet", 1.0]
   }

A class becomes available to cases when it is added to the registry of its role, for example ``TimeStepper::registry().add<MyStepper>()``, before ``ChomboDischarge::initialize`` is called.
A physics module does this for all of its classes in its ``registerClasses()`` function; a custom binary does it in its :file:`main.cpp` (see :ref:`Chap:CustomBinary`).

Formatting
----------

The code is formatted with ``clang-format``, using :file:`.clang-format` at the repository root.
Run it through the pre-commit hook, which pins the version:

.. code-block:: bash

   pre-commit run clang-format --all-files

``clang-format`` does not insert blank lines.
By convention, a loop has a blank line before and after it, except next to the brace that closes its enclosing block.
Loops over the boxes of a grid are OpenMP loops over the box index with ``schedule(runtime)``, and accumulate across boxes with a ``reduction`` clause.
