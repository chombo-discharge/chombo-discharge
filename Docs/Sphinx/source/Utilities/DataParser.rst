.. _Chap:DataParser:

Data parsing
************

Routines for reading simple column data into :ref:`Chap:LookupTable` are available.
This is typically used, e.g., when parsing transport coefficients or other types of data required by a computer simulation.
In a case file, the ``table`` kind of function setting reads its data with these routines (see :ref:`Chap:CaseFunctions`), so a case needs no code to use tabulated data.

.. tip::

   The ``DataParser`` C++ API is found at :doxy:`DataParser <namespaceDataParser>`.

Two types of file reads are supported:

#. Read column data, where the user can specify the columns that are parsed into a lookup table, using ``DataParser::simpleFileReadASCII`` or ``DataParser::fractionalFileReadASCII``.

   These files can be arranged in the form

   .. code-block:: text

      0.0 1.0
      1.0 2.0
      2.0 3.0

   Lines starting with comment characters (by default ``#`` and ``/``) are skipped.
   With ``fractionalFileReadASCII`` it is also possible to restrict which rows are read, by specifying string identifiers on the line preceding the data and on the line immediately after the data.
   An empty stop identifier stops reading at the first empty line, which is how e.g. BOLSIG+ output separates its fields.

   .. code-block:: c++

      // Read columns 0 and 1 between the lines "Start" and the first empty line.
      LookupTable1D<Real, 1> table = DataParser::fractionalFileReadASCII("data.dat", "Start", "", 0, 1);

   .. important::

      After parsing into a :ref:`Chap:LookupTable`, the user must regularize the table in order to use the interpolation functions.
      See :ref:`Chap:LookupTableRegularize`.
		   
#. Read particle data, where the particle data is in a :math:`(x,y,z,w)` file format, where :math:`w` is the particle weight.
   
   This is done with ``DataParser::readPointParticlesASCII``, which returns the particles as a ``ParticleSoA<NoPayload>``.
   The user specifies which columns hold the coordinates and the weight (by default columns 0, 1, 2 and 3), and lines starting with comment characters are skipped.

   .. code-block:: c++

      ParticleSoA<NoPayload> particles = DataParser::readPointParticlesASCII("particles.dat", 0, 1, 2, 3, {'#'});

