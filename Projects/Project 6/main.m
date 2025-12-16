p = 2;
[wts3D,pts3D] = myGauss3D(p);
[wts2D,pts2D] = myGauss2D(p);
[ShapeFunc2D, ShapeDer2DZeta1, ShapeDer2DZeta2] = evalShape2D(pts2D);
[ShapeFunc3D, ShapeDer3DZeta1, ShapeDer3DZeta2, ShapeDer3DZeta3] = evalShape3D(pts3D);

% Number of elements (Ne) in each axis (X,Y,Z)
NeX = 10;
NeY = 10; 
NeZ = 10; 

% Length of domain in each axis
Lx = 0.025; Ly = 0.05; Lz = 0.05;

[xglobe, Ne, Nn, conn] = Mesh3D(NeX,NeY,NeZ,Lx,Ly,Lz);

initTemp = 300; % [K]
k = 35 * eye(3); % [W/(m^2*K)] Thermal conductivity tensor
I0 = 5e7; % [W/m^2]
absConstant = 100; % [1/m]
heatCapacity = 400; % [J/(Kg*K)]
density = 5500; % [kg/m^3]

% Laser region
laserArea = @(x,y) (x >= 0.02 & x <= 0.03 & y >= 0.02 & y <= 0.03 );
Pabs = @ (x,y,z) I0 * absConstant * exp(-absConstant * (Lz - z)) .* laserArea(x, y); %% FILL IN

% Laser over entire top (for debugging penalty)
%Pabs = @ (x,y,z) I0 * absConstant * exp(-absConstant * (Lz - z)); %% FILL IN

K = zeros(Nn,Nn);    % K matrix
M = zeros(Nn,Nn);    % Mass matrix [Phi]^T * rho0 * [Phi]
R = zeros(Nn,1);     % R_f_ force
uh = initTemp * ones(Nn,1); % temperature at t0
t = 0;  % starting time t0
timeStep = 0.005;
tFinal =  0.01;
% tFinal = timeStep; % for debugging

while t < tFinal
    
    for e = 1:Ne
        
        % Extract element ID
        id = conn(e, :);
        % Global x-coordinates
        elemXglobe = xglobe(id, :);
        
        % Loop through 3D Gauss points
        for gaussPt3D = 1:numel(pts3D(:,1))

            % Call shape functions and derivatives in 3D
            N = ShapeFunc3D(gaussPt3D, :); % maybe use transpose
            dNdzeta1 = ShapeDer3DZeta1(gaussPt3D, :);      
            dNdzeta2 = ShapeDer3DZeta2(gaussPt3D, :);      
            dNdzeta3 = ShapeDer3DZeta3(gaussPt3D, :);     
            dNdzeta = [dNdzeta1; dNdzeta2; dNdzeta3];

            % Isoparametric Mapping
            x_zeta1 = N * elemXglobe(:, 1);
            x_zeta2 = N * elemXglobe(:, 2);
            x_zeta3 = N * elemXglobe(:, 3);

            % Deformation Gradient
            F = dNdzeta * elemXglobe;
            
            % Jacobian 
            J = det(F);

            % Calculate dphi_dx, dphi_dy
            gradPhi = F' \ dNdzeta;

            % Get gauss weight
            w = wts3D(gaussPt3D);

            % Calculate standard element stiffness matrix
            K(id, id) = K(id, id) + w * gradPhi' * k * gradPhi * J;

            % Calculate element mass matrix
            M(id, id) = M(id, id) + w * (N' * density * heatCapacity * N) * J; 

            % Stamp to global mass matrix for consitent massc

            % if "Lumped Mass" => Modify Me for lumped mass approximation

            % Calculate element load vector from sources
            R(id) = R(id) + N' * Pabs(x_zeta1, x_zeta2, x_zeta3) * J * w;

        end % end gauss loop


        % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %
        % %Penalty method to enforce Dirichlet BC on side faces % %
        % % % % % % % % % % % % % % % % % % % % % % % % % % % % % %

        Penalty = 1000*max(diag(K));


        % If X1 on node 1 (or 4) = 0, apply left side penalty
        %    4--------3 
        %    |        | 
        % <==|        |
        %    |        |
        %    1--------2

        if elemXglobe(1,1) == 0 || elemXglobe(4,1) == 0
            surfId = conn(e, [1, 4, 8, 5]);
            surfXglobe = xglobe(surfId, :);
            for gaussPt2D = 1:size(pts2D, 1)
                w2 = wts2D(gaussPt2D);
                N2 = ShapeFunc2D(gaussPt2D, :);
                dN2dzeta2 = ShapeDer2DZeta1(gaussPt2D, :);
                dN2dzeta3 = ShapeDer2DZeta2(gaussPt2D, :);

                % [F] = nzeta_c*X_r
                F12 = dN2dzeta2 * surfXglobe(:, 1);
                F13 = dN2dzeta3 * surfXglobe(:, 1);
                F22 = dN2dzeta2 * surfXglobe(:, 2);
                F23 = dN2dzeta3 * surfXglobe(:, 2);
                F32 = dN2dzeta2 * surfXglobe(:, 3);
                F33 = dN2dzeta3 * surfXglobe(:, 3);

                % [C] = [F]'[F]
                C22 = F12^2 + F22^2 + F32^2;
                C23 = F12*F13 + F22*F23 + F32*F33;
                C33 = F13^2 + F23^2 + F33^2;

                Js = sqrt(C22*C33 - C23^2);
                K(surfId, surfId) = K(surfId, surfId) + Penalty * w2 * (N2'*N2) * Js;
                R(surfId) = R(surfId) + Penalty * w2 * (N2'*300) * Js;
            end
        end

        
        % If X1 on node 3 (or 2) = Lx, apply right side penalty
        % 4--------3 
        % |        | 
        % |        |==>
        % |        |
        % 1--------2

        if elemXglobe(3,1) == Lx || elemXglobe(2,1) == Lx
            surfId = conn(e, [2, 3, 7, 6]);
            surfXglobe = xglobe(surfId, :);
            for gaussPt2D = 1:size(pts2D, 1)
                w2 = wts2D(gaussPt2D);
                N2 = ShapeFunc2D(gaussPt2D, :);
                dN2dzeta2 = ShapeDer2DZeta1(gaussPt2D, :);
                dN2dzeta3 = ShapeDer2DZeta2(gaussPt2D, :);

                % [F] = nzeta_c*X_r
                F12 = dN2dzeta2 * surfXglobe(:, 1);
                F13 = dN2dzeta3 * surfXglobe(:, 1);
                F22 = dN2dzeta2 * surfXglobe(:, 2);
                F23 = dN2dzeta3 * surfXglobe(:, 2);
                F32 = dN2dzeta2 * surfXglobe(:, 3);
                F33 = dN2dzeta3 * surfXglobe(:, 3);

                % [C] = [F]'[F]
                C22 = F12^2 + F22^2 + F32^2;
                C23 = F12*F13 + F22*F23 + F32*F33;
                C33 = F13^2 + F23^2 + F33^2;

                Js = sqrt(C22*C33 - C23^2);
                K(surfId, surfId) = K(surfId, surfId) + Penalty * w2 * (N2'*N2) * Js;
                R(surfId) = R(surfId) + Penalty * w2 * (N2'*300) * Js;
            end
        end

        % If X2 on node 4 (or 3) = Ly, apply back side penalty
        %     /\
        %     ||
        % 4--------3 
        % |        | 
        % |        |
        % |        |
        % 1--------2

        if elemXglobe(4,2) == Ly || elemXglobe(3,2) == Ly
            surfId = conn(e, [3, 4, 8, 7]);
            surfXglobe = xglobe(surfId, :);
            for gaussPt2D = 1:size(pts2D, 1)
                w2 = wts2D(gaussPt2D);
                N2 = ShapeFunc2D(gaussPt2D, :);
                dN2dzeta1 = ShapeDer2DZeta1(gaussPt2D, :);
                dN2dzeta3 = ShapeDer2DZeta2(gaussPt2D, :);

                % [F] = nzeta_c*X_r
                F12 = dN2dzeta2 * surfXglobe(:, 1);
                F13 = dN2dzeta3 * surfXglobe(:, 1);
                F22 = dN2dzeta2 * surfXglobe(:, 2);
                F23 = dN2dzeta3 * surfXglobe(:, 2);
                F32 = dN2dzeta2 * surfXglobe(:, 3);
                F33 = dN2dzeta3 * surfXglobe(:, 3);

                % [C] = [F]'[F]
                C22 = F12^2 + F22^2 + F32^2;
                C23 = F12*F13 + F22*F23 + F32*F33;
                C33 = F13^2 + F23^2 + F33^2;

                Js = sqrt(C22*C33 - C23^2);
                K(surfId, surfId) = K(surfId, surfId) + Penalty * w2 * (N2'*N2) * Js;
                R(surfId) = R(surfId) + Penalty * w2 * (N2'*300) * Js;
            end
        end

        % If X2 on node 2 (or 1) = 0, apply front side penalty
        % 4--------3 
        % |        | 
        % |        |
        % |        |
        % 1--------2
        %     ||
        %     \/

        if elemXglobe(2,2) == 0 || elemXglobe(1,2) == 0
            surfId = conn(e, [1, 2, 6, 5]);
            surfXglobe = xglobe(surfId, :);
            for gaussPt2D = 1:size(pts2D, 1)
                w2 = wts2D(gaussPt2D);
                N2 = ShapeFunc2D(gaussPt2D, :);
                dN2dzeta1 = ShapeDer2DZeta1(gaussPt2D, :);
                dN2dzeta3 = ShapeDer2DZeta2(gaussPt2D, :);
                
                % [F] = nzeta_c*X_r
                F12 = dN2dzeta2 * surfXglobe(:, 1);
                F13 = dN2dzeta3 * surfXglobe(:, 1);
                F22 = dN2dzeta2 * surfXglobe(:, 2);
                F23 = dN2dzeta3 * surfXglobe(:, 2);
                F32 = dN2dzeta2 * surfXglobe(:, 3);
                F33 = dN2dzeta3 * surfXglobe(:, 3);

                % [C] = [F]'[F]
                C22 = F12^2 + F22^2 + F32^2;
                C23 = F12*F13 + F22*F23 + F32*F33;
                C33 = F13^2 + F23^2 + F33^2;

                Js = sqrt(C22*C33 - C23^2);

                K(surfId, surfId) = K(surfId, surfId) + Penalty * w2 * (N2'*N2) * Js;
                R(surfId) = R(surfId) + Penalty * w2 * (N2'*300) * Js;
            end
        end
    end % end looping through elements
    
    % Solve for next timestep
    uhNew = uh + M\(-K * uh + R)*timeStep;
    % Increment time
    t = t + timeStep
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
    view(30,30)     
end

function drawHexahedronWithColors(nodes, elementSolution)
    % Define the vertices of the hexahedron
    faces = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
    
    % Plot the hexahedron with interpolated face colors
    patch('Vertices', nodes, 'Faces', faces, 'FaceVertexCData', elementSolution, ...
        'FaceColor', 'interp', 'EdgeColor', 'k');
end