## Geometries/EBGFile

Electrodes and dielectrics read from a file written in the EBGeometry language. Each region of the file's overlay
needs a material with a `kind`: `"electrode"`, `"dielectric"` or `"gas"`. See the ComputationalGeometry chapter of
the documentation for the keys each kind takes, and `Exec/Tests/Geometry/EBGFile` for examples.
