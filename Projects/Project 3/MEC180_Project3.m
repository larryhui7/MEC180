clear; close all; clc;

%% MATERIAL CONSTANTS AND GEOMETRIC CONSTRAINTS

x0 = 0;                                      % Left endpoint location
L = 1;                                       % Right endpoint location
Efunc = 0.4;                                 % Youngs modulus function
BC0 = 0;                                     % u(x0) = ?
BCL = -6;                                    % u(L) = ?
res = 0;                                     % Number of resample points
p = 1;                                       % Shape function order
Ne = 20;                                     % 20 elements to start
h = (L-x0)/Ne * ones(Ne,1);                  % Array of initial element sizes
TOL = 0.05;                                  % Error tolerance in energy norm
E = 0.4;                                     % Youngs modulus

% Array to see if BC is Dirichlet (1) or Neumann (0)
% First entry (BCType(1)) is for left boundary
% Second entry (BCType(2)) is for right boundary

BCType = [1 1]; % Both Endpoints are Dirichlet for HW3

force = @(x) -E * (-36*pi^2*x.^4.*cos(3*pi*x).*sin(pi*x.^3) ...
              - 72*pi^2*x.^2.*sin(3*pi*x).*cos(pi*x.^3) ...
              - 54*pi^2*x.*cos(3*pi*x) ...
              + 24*pi*x.*cos(3*pi*x).*cos(pi*x.^3) ...
              - 36*pi^2*cos(3*pi*x).*sin(pi*x.^3) ...
              - 36*pi*sin(3*pi*x));

uTrue = @(x) (4*sin(pi.*x.^3) + 6.*x) .* cos(3*pi.*x);

duTrue = @(x) cos(3.*pi.*x).*(12.*pi.*x.^2.*cos(pi.*x.^3)+6)-3.*pi.*sin(3.*pi.*x)...
    .*(4.*sin(pi.*x.^3)+6.*x);

% Ensure all plots in LaTex
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

%% ==================== PROBLEM 3A: ADAPTIVE Mesh Refinement ====================

% Initial mesh with Ne = 20
[xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);

% Solve FEM with initial Ne and get intial error
[xh, uN, error, PE] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue, res);

NeVec = [Ne]; % Array for holdong Ne used in error while loop below
PEVec = [PE]; % Array for storing PE for each Ne used in while loop

while any(error >= TOL)
    [xglobe, conn, Ne, Nn] = addNodes(xglobe, error, TOL, p); % remesh based on last error

    % Solve with new nodes
    [xh, uN, error, PE] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue, res);
    NeVec = [NeVec, Ne]; % append new Ne to NeVec
    PEVec = [PEVec, PE]; % append new PE to PEVec
end

fprintf('Adaptive refinement: Ne = %d\n', Ne);

%% ===================== PROBLEM 3A: UNIFORM Mesh Refinement =====================

% Re-assign initial mesh with Ne = 20
Ne_uniform = 20;

% Array of initial element sizes for uniform mesh
h_uniform = (L-x0)/Ne_uniform * ones(Ne_uniform,1);

% Solve FEM with initial Ne and get intial error
[xglobe_u, Nn_u, conn_u] = Mesh1D(p, Ne_uniform, x0, h_uniform);
[xh_u, uN_u, error_u, PE_u] = myFEM1D(p, Ne_uniform, Nn_u, conn_u, xglobe_u, force, Efunc, BC0, BCL, BCType, duTrue, res);

NeVec_uniform = [Ne_uniform]; % Array for holdong Ne used in error while loop below
PEVec_uniform = [PE_u];       % Array for storing PE for each Ne used in while loop

while any(error_u >= TOL)

    Ne_uniform = Ne_uniform + 1;
    h_uniform = (L-x0)/(Ne_uniform) * ones(Ne_uniform,1);

    [xglobe_u, Nn_u, conn_u] = Mesh1D(p, Ne_uniform, x0, h_uniform);
    [xh_u, uN_u, error_u, PE_u] = myFEM1D(p, Ne_uniform, Nn_u, conn_u, xglobe_u, force, Efunc, BC0, BCL, BCType, duTrue, res);

    NeVec_uniform = [NeVec_uniform, Ne_uniform];
    PEVec_uniform = [PEVec_uniform, PE_u];
end

fprintf('Uniform refinement: Ne = %d\n', Ne_uniform);

%% ===================== PROBLEM 3B: PLOTS FOR ADAPTIVE + UNIFORM MESH REFINEMENT =====================

% Plot true solution and adaptive meshing
figure(1)
xtrue = linspace(0,1,1000);
plot(xtrue, uTrue(xtrue), 'b-', 'LineWidth', 2)
hold on; 
plot(xh, uN, 'r*--')
hold on;
plot(xglobe, 0, 'g^-')
title('Adaptive Mesh: FEM vs. True Solution')
xlabel('$x$')
ylabel('$u(x)$')
grid on;
legend('$u_{\mathrm{true}}(x)$', '$u_{\mathrm{FEM}}(x)$', 'Adaptive Mesh', 'Location','NorthWest')

% Plot true solution and uniform meshing
figure(2)
plot(xtrue, uTrue(xtrue), 'b-', 'LineWidth', 2)
hold on;
plot(xh_u, uN_u, 'r*-')
hold on;
plot(xglobe_u, 0, 'g^-')
title('Uniform Mesh: FEM vs. True Solution')
xlabel('$x$')
ylabel('$u(x)$')
grid on;
legend('$u_{\mathrm{true}}(x)$', '$u_{\mathrm{FEM}}(x)$', 'Uniform Mesh', 'Location','NorthWest')
hold off;

%% ===================== PROBLEM 3C: POTENTIAL ENERGY PLOTS FOR EACH ELEMENT  =====================

figure(3)
plot(NeVec, PEVec, 'r*-')
hold on;
plot(NeVec_uniform, PEVec_uniform, 'b-')
title('Potential Energy $\mathcal{J}(u^N)$ vs. $Ne$')
xlabel('$Ne$')
ylabel('$\mathcal{J}(u^N)$')
legend('Adaptive Refinement','Uniform Refinement')
grid on
hold off;

%% ===================== PROBLEM 3D: POTENTIAL ENERGY PLOTS FOR EACH ELEMENT  =====================

AI_adapt = zeros(Ne,1);
Xmid_adapt = zeros(Ne,1);
for e = 1:Ne
    id = conn(e,:);
    Xmid_adapt(e) = (xglobe(id(1)) + xglobe(id(end))) / 2;  % midpoint of element e
    AI_adapt(e) = error(e);                                 % error from problem 3A
end

% Compute element midpoints and error indicator for uniform mesh
AI_uniform = zeros(Ne_uniform, 1);
Xmid_uniform = zeros(Ne_uniform, 1);
for e = 1:Ne_uniform
    id = conn_u(e,:);
    Xmid_uniform(e) = (xglobe_u(id(1)) + xglobe_u(id(end))) / 2;
    AI_uniform(e) = error_u(e);
end

figure(4)
subplot(1,2,1)
plot(Xmid_adapt, AI_adapt, 'r*-')
title('Adaptive Mesh: $A_I$ vs. Element Midpoint')
xlabel('$X_I$')
ylabel('$A_I$')
grid on;

subplot(1,2,2)
plot(Xmid_uniform, AI_uniform, 'bo-')
title('Uniform Mesh: $A_I$ vs. Element Midpoint')
xlabel('$X_I$')
ylabel('$A_I$')
grid on;

%% MESHER FUNCTION

function [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h)
    % Number of nodes in domain
    Nn = p * Ne + 1;

    % Initializing real domain positions
    xglobe = x0 * ones(1,Nn);

    % Number of nodes per element
    Nne = p + 1;

    % Iterate each next node position based on previous position + element length    
    for node = 1:Nn-1 
        xglobe(node+1) = xglobe(node) + h(floor((p+node)/Nne))/p;
    end
    
    % Initializing connectivity matrix
    conn = zeros(Ne, Nne);
    
    for c = 1:Nne % Columns
        conn(:,c) = (c : p : (Nn - (p - c + 1)))';
    end
end

%% EVALUATE SHAPE FUNCTIONS AND SHAPE DERIVATIVES

function [ShapeFunc, ShapeDer] = evalShape(p,pts)
    switch p
        case 1
            % Linear Shape Functions
            ShapeFunc = [(1-pts)./2, (1+pts)./2]; % Eq 3.27
            ShapeDer = [-1/2, 1/2].*ones(size(pts));
            
        case 2
            % Quadratic Shape functions
            ShapeFunc = [(pts.*(pts-1))/2, 1-pts.^2, (pts.*(pts+1))/2];
            ShapeDer = [ (2*pts-1)/2, -2*pts, (2*pts+1)/2 ];
            
        case 3
            % Cubic Shape Functions
            ShapeFunc = [-9/16*(pts+1/3).*(pts-1/3).*(pts-1),...
                    27/16*(pts+1).*(pts-1/3).*(pts-1),...
                    -x27/16*(pts+1).*(pts+1/3).*(pts-1),...
                    9/16*(pts+1).*(pts+1/3).*(pts-1/3)];

            ShapeDer = [-(27*pts.^2 - 18*pts - 1)/16,...
                    9*(9*pts.^2 - 2*pts - 3)/16,...
                    -9*(9*pts.^2 + 2*pts - 3)/16,...
                    (27*pts.^2 + 18*pts - 1)/16];
    end
end

%% FINITE ELEMENT IN 1D

function [xh, uN, error, PE] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue, res)
    % Defining weights and Gauss points
    [wts, pts] = myGauss(p);

    % Evaluating shape functions and their derivatives
    [ShapeFunc, ShapeDer] = evalShape(p,pts);

    % Initializing stiffness Matrix
    K = zeros(Nn,Nn);

    % Initializing FEM solution vector
    uN = zeros(Nn,1);

    % Initializing Forcing vector
    R = zeros(Nn,1);
    for e = 1:Ne
        % Extracting element id from conn matrix
        id = conn(e,:); % <- whole row
        for q = 1:numel(pts) % Loop through Gauss points
            x_zeta = xglobe(id) * ShapeFunc(q,:)';
            J = xglobe(id) * ShapeDer(q,:)';
            K_e = wts(q) * (Efunc / J) * (ShapeDer(q,:)' * ShapeDer(q,:));
            R_e = force(x_zeta) * ShapeFunc(q,:)' * J * wts(q);
            K(id, id) = K(id, id) + K_e;
            R(id) = R(id) + R_e;
        end
    end

    KPE = K;
    RPE = R;

    % Boundary conditions
    if BCType(1) % Left Dirichlet BC
        uN(1) = BC0;
        % Adjust loading terms 
        switch p
            case 1 % Linear 
                R(2) = R(2) - K(2,1) * uN(1);
            case 2 % Quadtratic
                R(2) = R(2) - K(2,1)*uN(1);
                R(3) = R(3) - K(3,1)*uN(1);
            case 3 % Cubic
                R(2) = R(2) - K(2,1)*uN(1);
                R(3) = R(3) - K(3,1)*uN(1);
                R(4) = R(4) - K(4,1)*uN(1);
        end         
    else % for Left Neumann BC
        R(1) = R(1) + BC0;
    end

    if BCType(2) % Right Dirichlet BC
        uN(Nn) = BCL;
        % Adjust loading terms
        switch p
            case 1 % Linear 
                R(Nn-1) = R(Nn-1) - K(Nn-1,Nn)*uN(Nn);
            case 2 % Quadtratic
                R(Nn-1) = R(Nn-1) - K(Nn-1,Nn)*uN(Nn);
                R(Nn-2) = R(Nn-2) - K(Nn-2,Nn)*uN(Nn);
            case 3 % Cubic
                R(Nn-1) = R(Nn-1) - K(Nn-1,Nn)*uN(Nn);
                R(Nn-2) = R(Nn-2) - K(Nn-2,Nn)*uN(Nn);
                R(Nn-3) = R(Nn-3) - K(Nn-3,Nn)*uN(Nn);
        end
    else % Right Neumann BC
        R(Nn) = R(Nn) + BCL;
    end
    
    % Calculating uh (with refomated K and R)
    uN(2:end-1) = K(2:end-1,2:end-1) \ R(2:end-1);
    
    % Calculating PE
    PE = 0.5 * uN' * KPE * uN - uN' * RPE;
    
    % Evaluating Error
    % Initialize error numerator and denominator
    errNum = zeros(Ne,1);
    errDen = 0;
    
    for e = 1:Ne
        % Extract element ID
        id = conn(e,:);
        % Loop through Gauss points
        for q = 1:numel(pts)
            x_zeta = xglobe(id) * ShapeFunc(q,:)'; % Eq. 3.26
            J = xglobe(id) * ShapeDer(q,:)';
            % Derivative of numerical solution
            duN = (ShapeDer(q,:) / J) * uN(id);
            % Derivative of true solution duTrue is input into myFEM1D
            % Error numerator and denominator
            errNum(e) = errNum(e) + (duTrue(x_zeta) - duN).^2 * Efunc * J * wts(q);
            errDen = errDen + (duTrue(x_zeta)).^2  * Efunc * J * wts(q);
        end
        % Divide by element size 
        errNum(e) = errNum(e) / diff(xglobe(id));
    end
    
    errDen = errDen / (xglobe(end) - xglobe(1));
    % Final error vector
    error = sqrt(errNum ./ errDen);
    
    % Resampling
    if res
        xh = zeros(res*Ne,1);                              % Initialzing Positions of resample pts
        uNres = zeros(res*Ne,1);                           % Initializing uh placeholder
        S = linspace(-1,1,res)';                           % Sample points 
        [ResShapeFunc, ~] = evalShape(p,S);                % ShapeFunc evaluated at res points
        n = 1;                                             % Counter for indexing xh and uNRes through all res*Ne sample points
        for e = 1:Ne
            id = conn(e,:);
            for i = 1:res                                  % loop through resampled points                
                xh(n) =  xglobe(id) * ResShapeFunc(i, :)'; % x(zeta)
                uNres(n) = ResShapeFunc(i, :) * uN(id);    % evaluating uh at sample point
                n = n + 1;
            end
        end
        uN = uNres;
    else
        xh = xglobe;
    end
end

%% ADAPTIVE MESHING

function [xglobeNew, connNew, NeNew, NnNew] = addNodes(xglobe, error, TOL, p)
    % Initialize empty array for new nodes
    newNodes = [];
    
    % Finding bad elements indices
    naughty = find(error >= TOL);
    
    for i = 1:length(naughty)
        L_idx = (naughty(i)-1) * p + 1;
        R_idx = naughty(i) + 1;
        % Midpoint obtained from xglobe
        mid = (xglobe(L_idx) + xglobe(R_idx)) / 2;
        newNodes = [newNodes, mid];
    end
    
    % Putting node coordinates in proper order
    xglobeNew = sort([xglobe, newNodes]);

    NnNew = length(xglobeNew);
    NeNew = floor((NnNew - 1) / p);    
    connNew = zeros(NeNew, p+1);

    for e = 1:NeNew 
        connNew(e,:) = (1:(p + 1)) + (e - 1) * p;
    end

end

%% DO NOT MODIFY BELOW -- use myGauss for myFEM1D
function [wts,pts] = myGauss(p)
    
    ptsNeed = ceil((p+1)/2);
    
    switch ptsNeed + 2
        case 1
            wts = 2;
            pts = 0;
        case 2
            wts = [1; 1];
            pts = [-0.5773502691896257; 0.5773502691896257];
        case 3
            wts = [0.8888888888888888; 0.5555555555555556; ...
                0.5555555555555556];
            pts = [0; -0.7745966692414834; 0.7745966692414834];
        case 4
            wts = [0.6521451548625461; 0.6521451548625461; ...
                0.3478548451374538; 0.3478548451374538];
            pts = [-0.3399810435848563; 0.3399810435848563; ...
                -0.8611363115940526; 0.8611363115940526];
        case 5
            wts = [0.5688888888888889; 0.4786286704993665;...
                0.4786286704993665; 0.2369268850561891; ...
                0.2369268850561891];
            pts = [0; -0.5384693101056831;  0.5384693101056831;...
                -0.9061798459386640; 0.9061798459386640];
    end
end