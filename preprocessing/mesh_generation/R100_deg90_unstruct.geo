// This is an example file to genereate a mesh with the following parameters:
// Radius in the circular arc: R = 100* delta_0 = 610.0
// Arc length: s = R * PI / 2; --> 90° bend
// Other mesh parameters are listed in the beginning of the script
// The part of the mesh BEHIND the circular arc is in this case unstructured meshed 
// with coarsening towards the outflow.
// When changing the geometry, the element numbers also need to be modified to ensure correct y-plus scaling.


// Variables

// point coordinates
plane_substraction = 0.0;
u_tau = 0.0494754;
nu = 0.0007;
delta_nu = nu / u_tau;
delta_99 = 7;
pol_order =7;
x_plus = 12;


plane_length = 325.0;
height = delta_99 *5;
x_bot_in = 0.0;
x_top_in = 0.0;
y_bot_in = 0.0;
y_top_in = height;

x_bot_out = 630.0 - plane_substraction;
x_top_out = 650.0 - plane_substraction;
y_bot_out = -81.7;
y_top_out = -47.1;

x_bot_trans = plane_length - plane_substraction;
x_top_trans = plane_length - plane_substraction;
y_bot_trans = 0.0;
y_top_trans = height;


lower_progression_limit = 12;
upper_progression_limit = height - (delta_99 /2);


// Number of elements and progression factors
Nel_x = plane_length / (pol_order * x_plus *delta_nu);
Nel_boty = 20;
Nel_midy = 10;
Nel_topy = 7;
Nel_z = 1;

Lz = 1;

PI=3.142;
R = 610.0; // change here the radius
s_curve =  R * PI / 2; //change here the bend degree
alpha = s_curve/ R;
Nel_xplane = plane_length / (pol_order * x_plus *delta_nu);
Nel_xcurved = s_curve / plane_length * Nel_xplane;

x_bot_out = Cos(PI/2-alpha)*R;
y_bot_out = Sin(PI/2-alpha)*R - R;

x_low_out = Cos(PI/2-alpha)*(R+lower_progression_limit);
y_low_out = Sin(PI/2-alpha)*(R+lower_progression_limit) - (R+lower_progressoin_limit);

x_up_out = Cos(PI/2-alpha)*(R+upper_progression_limit);
y_up_out = Sin(PI/2-alpha)*(R+upper_progression_limit) - (R+upper_progressoin_limit);

x_top_out = Cos(PI/2-alpha)*(R+height);
y_top_out = Sin(PI/2-alpha)*(R+ height) - (R);

// Straight tail along the outflow tangent direction (cos(alpha), -sin(alpha))
tail_length = 162.5;
dx_tail = tail_length * Cos(alpha);
dy_tail = -tail_length * Sin(alpha);

// Wall-normal direction in the tail (perpendicular to streamwise, pointing outward)
nx_tail = Sin(alpha);
ny_tail = Cos(alpha);

// Lower boundary fans outward in normal direction over the tail length
lower_expansion = 15.0;

// Streamwise meshing in tail: coarser than flat section, with progression
Nel_tail = Round(Nel_x / 4.0);
tail_prog = 1.015;

//-------------Add points ---------------------
Point(1) = {x_bot_in, y_bot_in, 0, 1.0};
//+
Point(2) = {x_bot_trans, 0, 0, 1.0};
//+
Point(3) = {x_bot_trans, y_top_trans, 0, 1.0};
//+
Point(4) = {x_top_in, y_top_in, 0, 1.0};
//+
Point(5) = {0, lower_progression_limit, 0, 1.0};
//+
Point(6) = {x_bot_trans, lower_progression_limit, 0, 1.0};
//+
Point(7) = {x_bot_trans, upper_progression_limit, 0, 1.0};
//+
Point(8) = {x_top_in, upper_progression_limit, 0, 1.0};
//+
Point(16) = {plane_length - plane_substraction, -610, 0, 1.0};
//+

Point(17) = {x_bot_out + plane_length, y_bot_out, 0, 1.0};

Point(22) = {x_top_out + plane_length - plane_substraction, y_top_out, 0, 1.0};
//+
Point(23) = {x_up_out + plane_length- plane_substraction, y_up_out, 0, 1.0};
//+
Point(24) = {x_low_out + plane_length- plane_substraction, y_low_out, 0, 1.0};

// Tail end points (arc outflow points offset by tail vector)
Point(25) = {x_bot_out + plane_length + dx_tail, y_bot_out + dy_tail, 0, 1.0};
Point(26) = {x_low_out + plane_length + dx_tail + lower_expansion * nx_tail, y_low_out + dy_tail + lower_expansion * ny_tail, 0, 1.0};
Point(27) = {x_up_out + plane_length + dx_tail, y_up_out + dy_tail, 0, 1.0};
Point(28) = {x_top_out + plane_length + dx_tail, y_top_out + dy_tail, 0, 1.0};

//-------------Add lines ---------------------
//+
Line(1) = {1, 5};
//+
Line(2) = {5, 8};
//+
Line(3) = {8, 4};
//+
Line(4) = {2, 6};
//+
Line(5) = {6, 7};
//+
Line(6) = {7, 3};
//+
Line(7) = {4, 3};
//+
Line(8) = {7, 8};
//+
Line(9) = {5, 6};
//+
Line(10) = {2, 1};
//+
Line(19) = {17, 24};
//+
Line(20) = {23, 22};
//+
Line(21) = {23, 24};


// Tail lines along outflow direction
Line(23) = {17, 25};
Line(24) = {24, 26};
Line(25) = {23, 27};
Line(26) = {22, 28};
// Tail end cross-section lines
Line(27) = {25, 26};
Line(28) = {26, 27};
Line(29) = {27, 28};

//-------------Add circle arc ---------------------
Circle(13) = {2, 16, 17};
//+
Circle(17) = {6, 16, 24};
//+
Circle(18) = {7, 16, 23};
//+
Circle(22) = {3, 16, 22};
//+

//-------------Add surfaces ---------------------
Curve Loop(1) = {10, 1, 9, -4};
//+
Plane Surface(1) = {1};
//+
Curve Loop(2) = {7, -6, 8, 3};
//+
Plane Surface(2) = {2};
//+
Curve Loop(3) = {2, -8, -5, -9};
//+
Plane Surface(3) = {3};
//+
Curve Loop(4) = {13, 19, -17, -4};
//+
Plane Surface(4) = {4};
//+
Curve Loop(5) = {22, -20, -18, 6};
//+
Plane Surface(5) = {5};
//+
Curve Loop(6) = {18, 21, -17, 5};
//+
Plane Surface(6) = {6};
//+


// Tail surfaces
Curve Loop(7) = {23, 27, -24, -19};
Plane Surface(7) = {7};
//+
Curve Loop(8) = {24, 28, -25, 21};
Plane Surface(8) = {8};
//+
Curve Loop(9) = {25, 29, -26, -20};
Plane Surface(9) = {9};

//-------------Transfinte curves and surfaces ---------------------
//Transfinite Curve { 10, 9, 7, 8} = Nel_xplane Using Progression 1;
//Transfinite Curve {13, 17, 18, 22} = Nel_xcurved Using Progression 1;
//Transfinite Curve {13, 17, 18, 22} = Nel_xcurved Using Progression 1;
Transfinite Curve { 10, 9} = Nel_xplane Using Progression 1;
Transfinite Curve {13, 17} = Nel_xcurved Using Progression 1;

Transfinite Curve { 7, 8} = Nel_xplane/2.4 Using Progression 1;
Transfinite Curve {18, 22} = Nel_xcurved/2.4 Using Progression 1;
//+
Transfinite Curve {2, 5, 21} = Nel_midy Using Progression 1.05;
//+
//Transfinite Curve {1, 4, 19} = Nel_boty Using Progression 1.11111;
Transfinite Curve {1, 4, 19} = Nel_boty Using Progression 1.08696;
//+
Transfinite Curve {6, 3, 20} = Nel_topy Using Progression 0.75;

//+
Transfinite Surface {1} = {5, 1, 2, 6};

Transfinite Surface {3} = {8, 5, 6, 7};

Transfinite Surface {5} = {3, 7, 23, 22};
//+
Transfinite Surface {6} = {7, 6, 24, 23};
//+
Transfinite Surface {4} = {6, 2, 17, 24};
//+
Transfinite Surface {2} = {4, 8, 7, 3};

// Tail transfinite settings
// Streamwise: coarser count with progression (elements grow toward tail end)
//Transfinite Curve {23, 24, 25, 26} = Nel_tail Using Progression tail_prog;
Transfinite Curve {23, 24} = Nel_tail Using Progression tail_prog;
Transfinite Curve {25, 26} = Nel_tail/1.5 Using Progression tail_prog;
// Cross-section at tail end: match layer counts from arc exit
Transfinite Curve {27} = Nel_boty Using Progression 1.11111;
Transfinite Curve {28} = 1 Using Progression 1;
Transfinite Curve {29} = Nel_topy Using Progression 0.75;

// Bottom tail layer: structured (lower boundary fans outward)
Transfinite Surface {7} = {17, 25, 26, 24};
// Middle tail layer (Surface 8): left unstructured to handle the fanning geometry
// Top tail layer: structured
Transfinite Surface {9} = {23, 27, 28, 22};

// Recombine all structured surfaces into quads; Surface 8 stays triangulated
Recombine Surface {1, 2, 3, 4, 5, 6, 7, 8,9};
//+
Transfinite Surface {2} = {4, 8, 7, 3};
//+
Recombine Surface {2};
//+
Physical Curve("inflow", 11) = {3, 2, 1};
//+
Physical Curve("top", 12) = {7, 22, 26};
//+
Physical Curve("bottom", 13) = {10, 13, 23};
//+
Physical Curve("outflow", 14) = {27, 28, 29};
Physical Surface("domain", 15) = {2, 3, 1, 4, 6, 5, 7, 8, 9};
Mesh.Algorithm = 5;
Mesh.RecombinationAlgorithm = 1;


Mesh 1;
Mesh 2;
SetOrder 2;
RenumberMeshElements;
Mesh.Format = 1;
Mesh.MshFileVersion = 2.2;
Mesh.SaveAll = 0;
Mesh.Binary = 0;
Save "R100_deg90_unstruct_example.msh";
