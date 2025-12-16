p = 2;
[wts3D,pts3D] = myGauss3D(p);
[wts2D,pts2D] = myGauss2D(p);
[ShapeFunc2D, ShapeDer2DZeta1, ShapeDer2DZeta2] = evalShape2D(pts2D);
[ShapeFunc3D, ShapeDer3DZeta1, ShapeDer3DZeta2, ShapeDer3DZeta3] = evalShape3D(pts3D);

% Number of elements (Ne) in each axis (X,Y,Z)
NeX = 20; 
NeY = 20; 
NeZ = 20; 

% Length of domain in each axis
Lx = 0.05; Ly = 0.05; Lz = 0.05;

[xglobe, Ne, Nn, conn] = Mesh3D(NeX,NeY,NeZ,Lx,Ly,Lz);

initTemp = 300; % [K]
k = 35 * eye(3); % [W/(m^2*K)] Thermal conductivity tensor
I0 = 5e7; % [W/m^2]
absConstant = 100; % [1/m]
heatCapacity = 400; % [J/(Kg*K)]
density = 5500; % [kg/m^3]
Pabs = @ (x,y,z) absConstant * I0 * exp(-absConstant * (Lz - z)); %% FILL IN

K = zeros(Nn,Nn);    % K matrix
M = zeros(Nn,Nn);    % Mass matrix [Phi]^T * rho0 * [Phi]
R = zeros(Nn,1);     % R_f_ force
uh = initTemp * ones(Nn,1); % temperature at t0
t = 0;  % starting time t0
timeStep = 0.005;
tFinal = 0.2;
% tFinal = timeStep; % for debugging

while t < tFinal
    
    for e = 1:Ne
        
        for gaussPt3D = 1:numel(pts3D(:,1))
            % Call shape functions and derivatives in 3D
            nodes = conn(e,:);
            coords = xglobe(nodes,:);
            phi   = ShapeFunc3D(gaussPt3D,:);
            dN1   = ShapeDer3DZeta1(gaussPt3D,:);
            dN2   = ShapeDer3DZeta2(gaussPt3D,:);
            dN3   = ShapeDer3DZeta3(gaussPt3D,:);
            dNdz  = [dN1; dN2; dN3]';

            % Isoparametric Mapping
            J = coords' * dNdz;

            % Deformation Gradient
            detJ = det(J);
            invJ = inv(J);

            % Jacobian 
            % (determinant and inverse already computed above)

            % Calculate dphi_dx, dphi_dy
            dNdx = dNdz * invJ;

            % Get gauss weight
            wgp = wts3D(gaussPt3D) * detJ;

            % Calculate standard element stiffness matrix
            K(nodes,nodes) = K(nodes,nodes) + (dNdx * k * dNdx') * wgp;

            % Calculate element mass matrix
            M(nodes,nodes) = M(nodes,nodes) + (phi' * phi) * density * heatCapacity * wgp;

            % Stamp to global mass matrix for consitent mass
            % (already assembled above)

            % if "Lumped Mass" => Modify Me for lumped mass approximation
            % (not used; using consistent mass)

            % Calculate element load vector from sources
            xgp = phi * coords(:,1);
            ygp = phi * coords(:,2);
            zgp = phi * coords(:,3);
            Pv  = Pabs(xgp,ygp,zgp);
            R(nodes) = R(nodes) + phi' * Pv * wgp;
            
        end % end gauss loop


        % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
        % %Penalty method to enforce Dirichlet BC on side faces % %
        % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %

        Penalty = 1000*max(diag(K));

        % If X1 on node 1 (or 4) = 0, apply left side penalty
        xi = xglobe(:,1);
        leftNodes  = find(abs(xi)<1e-8);
        K(leftNodes,leftNodes) = K(leftNodes,leftNodes) + Penalty;
        R(leftNodes)           = R(leftNodes) + Penalty * initTemp;
        
        % If X1 on node 3 (or 2) = Lx, apply right side penalty
        rightNodes = find(abs(xi-Lx)<1e-8);
        K(rightNodes,rightNodes) = K(rightNodes,rightNodes) + Penalty;
        R(rightNodes)            = R(rightNodes) + Penalty * initTemp;

        % If X2 on node 4 (or 3) = Ly, apply back side penalty
        yi = xglobe(:,2);
        backNodes = find(abs(yi-Ly)<1e-8);
        K(backNodes,backNodes) = K(backNodes,backNodes) + Penalty;
        R(backNodes)           = R(backNodes) + Penalty * initTemp;

        % If X2 on node 2 (or 1) = 0, apply front side penalty
        frontNodes = find(abs(yi)<1e-8);
        K(frontNodes,frontNodes) = K(frontNodes,frontNodes) + Penalty;
        R(frontNodes)            = R(frontNodes) + Penalty * initTemp;
        
    end % end looping through elements
    
    % Solve for next timestep
    uhNew = uh + M\(-K * uh + R)*timeStep;
    % Increment time
    t = t + timeStep;
    uh = uhNew;
    
end % end time loop

%% Plot solution
% Create a mesh
plotHexahedralMeshWithColors(xglobe, conn, uh);
function plotHexahedralMeshWithColors(nodes, elements, u)
    figure;
    hold on;
    % Loop through hexahedral elements and plot them with interpolated colors
    for i = 1:size(elements, 1)
        elementNodes = nodes(elements(i, :), :);
        elementSolution = u(elements(i, :));
        drawHexahedronWithColors(elementNodes, elementSolution);
    end
    axis equal;
    grid on;
    title('FEM Solution');
    colorbar;
    hold off;
end

function drawHexahedronWithColors(nodes, elementSolution)
    % Define the vertices of the hexahedron
    faces = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    
    % Plot the hexahedron with interpolated face colors
    patch('Vertices', nodes, 'Faces', faces, 'FaceVertexCData', elementSolution, ...
        'FaceColor', 'interp', 'EdgeColor', 'k');
end
