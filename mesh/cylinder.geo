// 2D flow past a cylinder: geometry and mesh settings for Gmsh.
//
// Cylinder diameter D = 1 m at the origin. Domain: 10 m upstream, 30 m
// downstream, 10 m above and below. Lengths are in metres.
//
// Don't run this file directly to make the Fluent mesh. Use
//     python mesh/make_mesh.py --level medium
// which loads this file, meshes it, and writes a mesh Fluent can read.
// You can open it in the Gmsh app to look at the geometry, though.
//
// level = 1 (coarse), 2 (medium), 3 (fine). Each level makes the cells
// about 1.4x smaller in each direction (about 2x more cells).
If (!Exists(level))
  level = 2;
EndIf

f = 1.4^(2 - level);     // size factor: 1.4 for coarse, 1 for medium, 0.71 for fine

R      = 0.5;            // cylinder radius
x_in   = -10;            // inlet
x_out  = 30;             // outlet
y_side = 10;             // top / bottom

h_far   = 0.45  * f;     // cell size far away from the cylinder
h_wake  = 0.07  * f;     // cell size in the wake box behind the cylinder
h_cyl   = 0.021 * f;     // cell size along the cylinder surface (~150 cells around it at medium)
h_first = 0.006 * f;     // thickness of the first boundary-layer cell on the wall

// ---- geometry ----------------------------------------------------------
Point(1) = {x_in,  -y_side, 0};
Point(2) = {x_out, -y_side, 0};
Point(3) = {x_out,  y_side, 0};
Point(4) = {x_in,   y_side, 0};
Line(1) = {1, 2};   // bottom
Line(2) = {2, 3};   // outlet
Line(3) = {3, 4};   // top
Line(4) = {4, 1};   // inlet

Point(5) = {0, 0, 0};        // centre of the cylinder
Point(6) = {R, 0, 0};
Point(7) = {0, R, 0};
Point(8) = {-R, 0, 0};
Point(9) = {0, -R, 0};
Circle(5) = {6, 5, 7};
Circle(6) = {7, 5, 8};
Circle(7) = {8, 5, 9};
Circle(8) = {9, 5, 6};

Curve Loop(1) = {1, 2, 3, 4};
Curve Loop(2) = {5, 6, 7, 8};
Plane Surface(1) = {1, 2};   // the rectangle with the cylinder cut out

// Names. These become the zone names in Fluent.
Physical Curve("inlet")    = {4};
Physical Curve("outlet")   = {2};
Physical Curve("top")      = {3};
Physical Curve("bottom")   = {1};
Physical Curve("cylinder") = {5, 6, 7, 8};
Physical Surface("fluid")  = {1};

// ---- mesh size -----------------------------------------------------------
// Small cells near the cylinder, growing with distance
Field[1] = Distance;
Field[1].CurvesList = {5, 6, 7, 8};
Field[1].Sampling = 200;
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = h_cyl;
Field[2].SizeMax = h_far;
Field[2].DistMin = 0.15;
Field[2].DistMax = 4;

// A box of small cells where the vortices travel
Field[3] = Box;
Field[3].VIn  = h_wake;
Field[3].VOut = h_far;
Field[3].XMin = -2;
Field[3].XMax = 15;
Field[3].YMin = -3;
Field[3].YMax = 3;
Field[3].Thickness = 4;      // smooth transition outside the box

Field[4] = Min;
Field[4].FieldsList = {2, 3};
Background Field = 4;

// Thin layers of quad cells hugging the cylinder, to resolve the boundary layer
Field[5] = BoundaryLayer;
Field[5].CurvesList = {5, 6, 7, 8};
Field[5].Size = h_first;
Field[5].Ratio = 1.2;
Field[5].Thickness = 0.12;
Field[5].Quads = 1;
BoundaryLayer Field = 5;

Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.Algorithm = 8;               // "Frontal-Delaunay for quads"
Mesh.RecombineAll = 1;            // turn triangles into quadrilaterals where possible
Mesh.RecombinationAlgorithm = 1;
