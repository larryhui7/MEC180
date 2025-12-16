% Number of elements (Ne) in each axis (X,Y,Z)
NeX = 4; NeY = 4; NeZ = 4;

% Length of domain in each axis
Lx = 0.05; Ly = 0.05; Lz = 0.05;

% Call Mesh3D function
[xglobe, Ne, Nn, conn] = Mesh3D(NeX, NeY, NeZ, Lx, Ly, Lz);

% Display Information
disp("Ne =")
disp(Ne)
disp("Nn =")
disp(Nn)

disp("Connectivity Matrix:")
disp(conn)

disp("True Node Positions Matrix:")
disp(xglobe)