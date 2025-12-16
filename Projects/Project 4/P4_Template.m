clear; close all; clc;

%% MATERIAL CONSTANTS AND GEOMETRIC CONSTRAINTS
x0 = 0;
L = 1;
k = 8;
BC0 = -0.1;        % u(x0) = ?
BCL = 1.2;         % u(L) = ?
res = 0;           % Number of resample points
p = 1;             % Shape function order
Ne = 20;           % 20 elements to start
h = (L-x0)/Ne * ones(Ne,1);
CGTOL = 1E-6;

% Array to see if BC is Dirichlet (1) or Neumann (0)
% First entry (BCType(1)) is for left boundary
% Second entry (BCType(2)) is for right boundary
BCType = [1, 1]; % Both Endpoints are Dirichlet for HW3c

force = @(x) x.^2*k^2.*sin(6*pi*k*x/L);

Efunc = @(x) ...
    2.25 * (0 < x & x < 0.1) + ...
    1.50 * (0.1 < x & x < 0.2) + ...
    2.00 * (0.2 < x & x < 0.3) + ...
    0.50 * (0.3 < x & x < 0.4) + ...
    1.25 * (0.4 < x & x < 0.5) + ...
    0.75 * (0.5 < x & x < 0.6) + ...
    0.25 * (0.6 < x & x < 0.7) + ...
    3.50 * (0.7 < x & x < 0.8) + ...
    2.00 * (0.8 < x & x < 0.9) + ...
    1.75 * (0.9 < x & x < 1.0);

hFunc = @(x) (L^2 .* (4 .* pi .* k .* L .* x .* cos((6 .* pi .* k .* x) ./ L) ...
        - (L.^2 - 6 .* pi.^2 * k.^2 * x.^2) .* sin((6 .* pi .* k .* x) ./ L))) ...
        / (216 .* pi.^4 .* k^2);

% Vector of E values throughout domain
Evec = Efunc(0.05:0.1:1);

% we will solve for constants by setting up a system of equations: 
% Ac = b --> constants = A\b
% Constructing A Matrix
A = zeros(11);

for i = 1:10
    A(i+1, i) = 1 ./ Evec(i);
    A(i, i) = -1 ./ Evec(i);
end

% Creating last column of A matrix (coefficients of C)
% helper terms 1/E_i, 1/E_{i+1}
Ei_inv = 1./(Evec(1:end-1)); % 1/E_i
Eip1_inv = 1./(Evec(2:end)); % 1/E_{i+1}

% leave Ccol(1) = 0 to enforce left dirichlet condition
% uTrue(x=0) = h0/E_10 + c*(0)/E_10 + d_10/E_10 --> C's coeff is 0
Ccol = zeros(11,1); 

% we enforce the right dirichlet condition by plugging in x=1 into utrue
% uTrue(x=1) = h(1)/E_10 + C*(1)/E_10 + d_10/E_10 --> C's coeff is 1/E_10
Ccol(end) = 1/Evec(end); 

% equations resulting from element interface continuity (see discussion 6)
Ccol(2:end-1) = linspace(0.1,.9,9) .* (Ei_inv - Eip1_inv);
A(:,end) = Ccol;

% Creating b column
x_bounds = 0:0.1:1;
hVec = hFunc(x_bounds);
b = zeros(11,1);
b(1) = hFunc(0)/Evec(1) - BC0; % left dirichlet
b(2:end-1) = hVec(2:end-1) .* (Eip1_inv - Ei_inv);
b(end) = BCL - hFunc(1.0)/Evec(end); % right dirichlet

% Solving for Constants d1,...,d10 and C
constants = A \ b;
d = constants(1:end-1);
C = constants(end);

uTrue = @(x) ...
    -0.1 * (x == 0) + ...
    1/Evec(1)*(hFunc(x) + C.*x + d(1)) .* (0 < x & x < 0.1) + ...
    1/Evec(2)*(hFunc(x) + C.*x + d(2)) .* (0.1 < x & x < 0.2) + ...
    1/Evec(3)*(hFunc(x) + C.*x + d(3)) .* (0.2 < x & x < 0.3) + ...
    1/Evec(4)*(hFunc(x) + C.*x + d(4)) .* (0.3 < x & x < 0.4) + ...
    1/Evec(5)*(hFunc(x) + C.*x + d(5)) .* (0.4 < x & x < 0.5) + ...
    1/Evec(6)*(hFunc(x) + C.*x + d(6)) .* (0.5 < x & x < 0.6) + ...
    1/Evec(7)*(hFunc(x) + C.*x + d(7)) .* (0.6 < x & x < 0.7) + ...
    1/Evec(8)*(hFunc(x) + C.*x + d(8)) .* (0.7 < x & x < 0.8) + ...
    1/Evec(9)*(hFunc(x) + C.*x + d(9)) .* (0.8 < x & x < 0.9) + ...
    1/Evec(10)*(hFunc(x) + C.*x + d(10)) .* (0.9 < x & x < 1.0) + ...
    1.2 * (x==1);

gFunc = @(x) -(L.^3.*cos((6.*pi.*k.*x)./L))./(108.*pi.^3.*k)...
    -(L.^2.*x.*sin((6.*pi.*k.*x)./L))./(18*pi.^2)...
    + (k.*L.*x.^2.*cos((6.*pi.*k.*x)./L))./(6.*pi); 

duTrue = @(x) ...
    1/Evec(1)*(gFunc(x) + C) .* (0 < x & x < 0.1) + ...
    1/Evec(2)*(gFunc(x) + C) .* (0.1 < x & x < 0.2) + ...
    1/Evec(3)*(gFunc(x) + C) .* (0.2 < x & x < 0.3) + ...
    1/Evec(4)*(gFunc(x) + C) .* (0.3 < x & x < 0.4) + ...
    1/Evec(5)*(gFunc(x) + C) .* (0.4 < x & x < 0.5) + ...
    1/Evec(6)*(gFunc(x) + C) .* (0.5 < x & x < 0.6) + ...
    1/Evec(7)*(gFunc(x) + C) .* (0.6 < x & x < 0.7) + ...
    1/Evec(8)*(gFunc(x) + C) .* (0.7 < x & x < 0.8) + ...
    1/Evec(9)*(gFunc(x) + C) .* (0.8 < x & x < 0.9) + ...
    1/Evec(10)*(gFunc(x) + C) .* (0.9 < x & x < 1.0);

% Ensure plots use LaTex
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

%% ===================== PROBLEM 2A: PLOT FEM CG SOLUTION VS TRUE SOLUTION =====================

Ne_values = [100, 1000, 10000];

% for i = 1:length(Ne_values)
%     Ne = Ne_values(i);
%     h = (L-x0)/Ne * ones(Ne,1); 
% 
%     [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);
% 
%     [uN, error_val, PE_val, CGIter] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType);
% 
%     figure;
%     xTrue = linspace(0,1,1000);
%     plot(xTrue, uTrue(xTrue), "LineWidth", 2);
%     hold on;
%     plot(xglobe, uN, 'Marker', '*');
%     hold off;
% 
%     xlabel('$x$');
%     ylabel('$u^N$');
%     legend('True Solution', sprintf('$u^N_{\\mathrm{CG}}(x)$ $(N_e=%d)$', Ne), 'Location', 'northwest');
%     title(sprintf('FEM Solution vs. True Solution for $N_e=%d$', Ne));
% end

%% ===================== PROBLEM 2B: PLOT eN vs. 1/Ne SOLUTION VS TRUE SOLUTION =====================

errCGvec = zeros(length(Ne_values),1);
errDirect = zeros(length(Ne_values),1);     

for i = 1:length(Ne_values)
    Ne = Ne_values(i);
    h = (L-x0)/Ne * ones(Ne,1);
    
    [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);
    
    % PCG solver
    [uN_CG, errorCG, PE_CG, CGIter] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType);
    errCGvec(i) = errorCG;
    
    % Direct solver
    [uN_direct, errDirect, PE_direct] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue);
    errDirect(i) = errDirect;
end

% Create the log–log plot
f2 = figure;
set(gca, "YScale", "log", "XScale", "log");
loglog(1./Ne_values, errCGvec, 'bo-');
hold on;
loglog(1./Ne_values, errDirect, 'r*-');
xlabel('$1/N_e$');
ylabel('$e^N$');
legend('$e^N_{\mathrm{CG}}$', '$e^N_{\mathrm{Direct}}$', 'Location', 'southwest');
title('$\log$-$\log$ Plor of Error vs. $1/N_e$', 'Interpreter', 'latex');
grid on;
hold off;

%% ===================== PROBLEM 2C: PLOT POTENTIAL ENERGY FOR EACH NE FOR BOTH PCG AND DIRECT SOLVERS =====================

PE_CGvec = zeros(length(Ne_values),1);     
PE_Direct = zeros(length(Ne_values),1);     

for i = 1:length(Ne_values)
    Ne = Ne_values(i);
    h = (L-x0)/Ne * ones(Ne,1);
    
    [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);
    
    % PCG solver
    [uN_CG, errorCG, PE_CG, CGIter] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType);
    PE_CGvec(i) = PE_CG;
    
    % Direct solver
    %[uN_direct, error, PE_direct] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue);
    %errDirect(i) = min(error);
end

% Create the potential energy plots
f3 = figure;
plot(Ne_values, PE_CGvec, 'bo-');
hold on;
xlabel('$N_e$');
ylabel('$\mathcal{J}(u^N)$');
legend('$\mathcal{J}(u^N)$ PCG', '$\mathcal{J}(u^N)$ Direct', 'Location', 'northeast');
title('Potential Energy $\mathcal{J}(u^N)$ vs. $N_e$');
grid on;
hold off;

%% ===================== PROBLEM 2D: PLOT PCG-SOLVER ITERATIONS PER NE =====================

% Iterations_CGvec = zeros(length(Ne_values),1);     
% Iterations_Direct = zeros(length(Ne_values),1);     
% 
% for i = 1:length(Ne_values)
%     Ne = Ne_values(i);
%     h = (L-x0)/Ne * ones(Ne,1);
% 
%     [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);
% 
%     % PCG solver
%     [uN_CG, errorCG, PE_CG, CGIter] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType);
%     Iterations_CGvec(i) = CGIter;
% 
%     % Direct solver
%     %[uN_direct, error, PE_direct] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue);
%     %errDirect(i) = min(error);
% end
% 
% % Create the potential energy plots
% f3 = figure;
% plot(Ne_values, Iterations_CGvec, 'bo-');
% hold on;
% xlabel('$N_e$');
% ylabel('Iterations');
% title('CG Iterations vs. $N_e$');
% grid on;
% hold off;


%% ===================== PROBLEM 3: PLOT EXECUTION TIME vs. NE =====================
% Ne_range = linspace(100, 10000, 100); 
% 
% time_PCG = zeros(length(Ne_range), 1);
% time_Direct = zeros(length(Ne_range), 1);
% 
% for i = 1:length(Ne_range)
%     Ne = Ne_range(i);
%     h = (L-x0)/Ne * ones(Ne,1);
% 
%     [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);
% 
%     % PCG solver
%     tic;
%     [uN_CG, errorCG, PE_CG, CGIter] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType);
%     time_PCG(i) = toc;
% 
%     % Direct solver
%     %tic;
%     %[uN_direct, errorDirect, PE_direct] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue);
%     %time_Direct(i) = toc;
% end
% 
% % Create execution time plots
% f4 = figure;
% plot(Ne_range, time_PCG, 'bo-');
% hold on;
% plot(Ne_range, time_Direct, 'rs-');
% xlabel('$N_e$');
% ylabel('Execution Time (s)');
% legend('PCG Solver', 'Direct Solver', 'Location', 'northwest');
% title('Execution Time vs. $N_e$');
% grid on;
% hold off;

%% ===================== MESHER FUNCTION  =====================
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

%% ===================== EVALUATE SHAPE FUNCTIONS  =====================

function [ShapeFunc, ShapeDer] = evalShape(p,pts)
    switch p
        case 1
        % Linear Shape Functions
        ShapeFunc = [(1-pts)./2, (1+pts)./2];
        ShapeDer = [-1/2, 1/2].*ones(size(pts));
    end
end

function [uN, error, PE, count] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType)
    % Defining location and number of Gauss points and their respective weights
    [wts, pts] = myGauss(p);

    % Evaluating shape functions and their derivatives
    [ShapeFunc, ShapeDer] = evalShape(p,pts);

    % Allocate space for K, R, and T (preconditioner) 
    K = zeros(Ne, 3);
    R = zeros(Nn, 1);
    T = zeros(Nn, 1);
            
    for e = 1:Ne
        % Extracting element id from conn matrix
        id = conn(e,:); % <- whole row
        Ke = zeros(2,2);
        for q = 1:numel(pts)
            x_zeta = xglobe(id) * ShapeFunc(q,:)';
            % Evaluating Jacobian
            J = xglobe(id) * ShapeDer(q,:)';
            % Evaluating elemental stiffness matrix (2 x 2)
            Ke = Ke + wts(q) * (Efunc(x_zeta) / J) * (ShapeDer(q,:)' * ShapeDer(q,:));
            % Evaluating forcing function 
            Re = force(x_zeta) * ShapeFunc(q,:)' * J * wts(q);
            % Evaluating elemental loading terms
            R(id) = R(id) + Re;
        end
        K(e, 1) = K(e, 1) + Ke(1, 1);
        K(e, 2) = K(e, 2) + Ke(1, 2);
        K(e, 3) = K(e, 3) + Ke(2, 2);
    end

    % Save K and R before BC modifications for PE calculations
    KPE = K;
    RPE = R;

    % Boundary conditions
    if BCType(1) % Left Dirichlet BC
        uN(1) = BC0; 
        R(1) = uN(1);    
        R(2) = R(2) - K(1,2) * uN(1); 
        K(1,2) = 0;   
        K(1,1) = 1;    
    end

    if BCType(2)% Right Dirichlet BC
        uN(Nn) = BCL; 
        R(Nn) = uN(Nn);    
        R(Nn-1) = R(Nn-1) - K(Nn-1,2) * uN(Nn); 
        K(Nn-1,2) = 0;    
        K(Nn-1,3) = 1;    
    end

    % Assemble preconditioner
    T(1) =  1/sqrt(KPE(1,1)); % First value
    T(end) = 1/sqrt(KPE(end,end)); % Last value
    for i = 2:Nn-1 % Middle values where Ke's overlap
        T(i) = 1/sqrt(KPE(i-1, 3) + KPE(i, 1));
    end

    % Apply preconditioner to K to make K_Hat = T' * K * T
    for e = 1:Ne
        id = conn(e, :);
        K(e, 1) = K(e, 1) * T(id(1))^2;
        K(e, 2) = K(e, 2) * T(id(1)) * T(id(2));
        K(e, 3) = K(e, 3) * T(id(2))^2;
    end

    % Apply preconditioner to R to make R_Hat = T' * R
    R = T .* R;

    a = zeros(Nn,1); % Initialize a_Hat
    CGerr = 1; % Initilize CG error
    
    % Calculate initial search direction z = r = -GRAD_a(PI)
    % Step 1 in Eq. 5.18 in book
    Ka = matrixM(K,a);
    r = R - Ka;
    % Step 2 in Eq. 5.18 in book
    z = r;
    Kz = matrixM(K,z);
    lambda = (z' * r)/(z' * Kz);
    % Step 3 in Eq. 5.18 in book
    a = a + lambda * z;
    count = 1; % Initialize CG iteration counter to 1

    % Step 4 in Eq. 5.18 in book
    while CGerr > CGTOL
        Ka = matrixM(K, a);
        r = R - Ka;
        theta = - (r' * Kz) / (z' * Kz);
        z =  r + theta * z;
        Kz = matrixM(K, z);
        lambda = (z' * r) / (z' * Kz);
        anew =  a + lambda * z;
        % Step 5 in Eq. 5.18 in book
        CGerr = abs(lambda) * sqrt((z' * Kz) / (a' * Ka));
        if CGerr > CGTOL
            count = count + 1;
        end
        a = anew;
    end
            
    uN = a .* T; % Post process a_Hat to uN
    PE = 0.5 * uN' * matrixM(KPE, uN) - uN'* RPE;

    % Evaluating Error
    % Initialize error numerator and denominator
    errNum = 0;
    errDen = 0;
    
    % Calculate Error
    for elem = 1:Ne
        % Extract element ID
        id = conn(e, :);

        % Loop through Gauss points
        for gauss_pt = 1:numel(pts)
            x_zeta = xglobe(id) * ShapeFunc(gauss_pt,:)';
            J = xglobe(id) * ShapeDer(gauss_pt,:)';
            % Derivative of numerical solution
            duN = (ShapeDer(gauss_pt,:) / J) * uN(id);
            % Derivative of true solution duTrue is input into
            % myFEM1D
            % Error numerator and denominator
            errNum = errNum + (duTrue(x_zeta) - duN).^2 * Efunc(x_zeta) * J * wts(gauss_pt);
            errDen = errDen + (duTrue(x_zeta)).^2  * Efunc(x_zeta) * J * wts(gauss_pt);
        end
    end
    
    % Final error
    error = sqrt(errNum/errDen);
end

%% [K]{s}
function Ks = matrixM(K, s)
    Nn = size(s,1);
    Ks = zeros(Nn,1);
    Ks(1) = K(1,1)*s(1) + K(1,2)*s(2);
    Ks(end) = K(end,2)*s(end-1) + K(end,3)*s(end);
    for i = 2:Nn-1
        Ks(i) = K(i-1,2)*s(i-1) + K(i-1,3)*s(i) + K(i,1)*s(i) + K(i,2)*s(i+1);
    end
end

function [uN, errFEM, PE] = myFEM1D(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, BCType, duTrue)
    % Defining weights and Gauss points
    [wts, pts] = myGauss(p);

    % Evaluating shape functions and their derivatives
    [ShapeFunc, ShapeDer] = evalShape(p, pts);

    % Initialize the global stiffness matrix and force vector
    K = zeros(Nn, Nn);
    uN = zeros(Nn, 1);
    R = zeros(Nn, 1);
    
    % Assemble the global stiffness matrix and load vector
    for e = 1:Ne
        id = conn(e, :);   % Nodes for element e
        for q = 1:numel(pts)
            % Compute physical coordinate at Gauss point and Jacobian
            x_zeta = xglobe(id) * ShapeFunc(q, :)';
            J = xglobe(id) * ShapeDer(q, :)';
            % Element stiffness matrix and load vector contribution
            K_e = wts(q) * (Efunc(x_zeta) / J) * (ShapeDer(q, :)' * ShapeDer(q, :));
            R_e = force(x_zeta) * ShapeFunc(q, :)' * J * wts(q);
            % Assemble into the global matrix/vector
            K(id, id) = K(id, id) + K_e;
            R(id) = R(id) + R_e;
        end
    end
    
    % Save copies of K and R for potential energy calculation
    KPE = K;
    RPE = R;
    
    % Apply Dirichlet boundary conditions
    if BCType(1)    % Left Dirichlet BC
        uN(1) = BC0;
        % Adjust load vector for left boundary condition
        switch p
            case 1
                R(2) = R(2) - K(2,1) * uN(1);
        end
    else
        % For a left Neumann BC (if applicable)
        R(1) = R(1) + BC0;
    end
    
    if BCType(2)    % Right Dirichlet BC
        uN(Nn) = BCL;
        % Adjust load vector for right boundary condition
        switch p
            case 1
                R(Nn-1) = R(Nn-1) - K(Nn-1, Nn) * uN(Nn);
        end
    else
        % For a right Neumann BC (if applicable)
        R(Nn) = R(Nn) + BCL;
    end
    
    % Solve for the unknown nodal values (interior nodes)
    uN(2:end-1) = K(2:end-1, 2:end-1) \ R(2:end-1);
    
    % Compute potential energy using the unmodified (original) K and R
    PE = 0.5 * uN' * KPE * uN - uN' * RPE;
    
    % Compute the error measure (using an energy-norm type quantity)
    errNum = 0;
    errDen = 0;
    for e = 1:Ne
        id = conn(e, :);
        for q = 1:numel(pts)
            x_zeta = xglobe(id) * ShapeFunc(q, :)';
            J = xglobe(id) * ShapeDer(q, :)';
            % Approximate derivative from the computed solution
            duN_val = (ShapeDer(q, :) / J) * uN(id);
            % Accumulate error terms
            errNum = errNum + (duTrue(x_zeta) - duN_val).^2 * Efunc(x_zeta) * J * wts(q);
            errDen = errDen + (duTrue(x_zeta)).^2 * Efunc(x_zeta) * J * wts(q);
        end
    end
    errFEM = sqrt(errNum / errDen);
end

function [wts,pts] = myGauss(p)
    ptsNeed = 5;
            
    switch ptsNeed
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