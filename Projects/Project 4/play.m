clear; close all; clc;

%% MATERIAL CONSTANTS AND GEOMETRIC CONSTRAINTS
x0 = 0;
L = 1;
k = 8;
BC0 = -0.1;    % u(x0) = ?
BCL = 1.2;    % u(L) = ?
res = 0;    % Number of resample points
p = 1;      % Shape function order
Ne = 20;    % 20 elements to start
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
        - (L.^2 - 6 .* pi.^2 * k.^2 * x.^2) .* sin((6 .* pi .* k .* x) ./ L)) ...
        / (216 .* pi.^4 .* k^2));

% Vector of E values throughout domain
Evec = Efunc(0.05:0.1:1);

% Solving for constants d1,...,d10 and C
A = zeros(11);
for i = 1:10
    A(i+1, i) = 1 ./ Evec(i);
    A(i, i) = -1 ./ Evec(i);
end

% Helper terms 1/E_i, 1/E_{i+1}
Ei_inv = 1./(Evec(1:end-1)); 
Eip1_inv = 1./(Evec(2:end)); 

% Construct C column
Ccol = zeros(11,1); 
Ccol(end) = 1/Evec(end); 
Ccol(2:end-1) = linspace(0.1, 0.9, 9) .* (Ei_inv - Eip1_inv);
A(:,end) = Ccol;

% Creating b column
x_bounds = 0:0.1:1;
hVec = hFunc(x_bounds);
b = zeros(11,1);
b(1) = hFunc(0)/Evec(1) - BC0; 
b(2:end-1) = hVec(2:end-1) .* (Eip1_inv - Ei_inv);
b(end) = BCL - hFunc(1.0)/Evec(end); 

% Solving for constants
constants = A \ b;
d = constants(1:end-1);
C = constants(end);

% Corrected intervals using >= and <=
uTrue = @(x) ...
    -0.1 * (x == 0) + ...
    1/Evec(1)*(hFunc(x) + C*x + d(1)) .* (x >= 0.0 & x < 0.1) + ...
    1/Evec(2)*(hFunc(x) + C*x + d(2)) .* (x >= 0.1 & x < 0.2) + ...
    1/Evec(3)*(hFunc(x) + C*x + d(3)) .* (x >= 0.2 & x < 0.3) + ...
    1/Evec(4)*(hFunc(x) + C*x + d(4)) .* (x >= 0.3 & x < 0.4) + ...
    1/Evec(5)*(hFunc(x) + C*x + d(5)) .* (x >= 0.4 & x < 0.5) + ...
    1/Evec(6)*(hFunc(x) + C*x + d(6)) .* (x >= 0.5 & x < 0.6) + ...
    1/Evec(7)*(hFunc(x) + C*x + d(7)) .* (x >= 0.6 & x < 0.7) + ...
    1/Evec(8)*(hFunc(x) + C*x + d(8)) .* (x >= 0.7 & x < 0.8) + ...
    1/Evec(9)*(hFunc(x) + C*x + d(9)) .* (x >= 0.8 & x < 0.9) + ...
    1/Evec(10)*(hFunc(x) + C*x + d(10)) .* (x >= 0.9 & x <= 1.0) + ...
    1.2 * (x == 1);

gFunc = @(x) (L * ((L.^2 - 18*pi^2*k^2*x.^2).*cos(6*pi*k*x/L) + 6*pi*k*L*x.*sin(6*pi*k*x/L)) ...
         / (108*pi^3*k));

duTrue = @(x) ...
    1/Evec(1)*(gFunc(x) + C) .* (x >= 0.0 & x < 0.1) + ...
    1/Evec(2)*(gFunc(x) + C) .* (x >= 0.1 & x < 0.2) + ...
    1/Evec(3)*(gFunc(x) + C) .* (x >= 0.2 & x < 0.3) + ...
    1/Evec(4)*(gFunc(x) + C) .* (x >= 0.3 & x < 0.4) + ...
    1/Evec(5)*(gFunc(x) + C) .* (x >= 0.4 & x < 0.5) + ...
    1/Evec(6)*(gFunc(x) + C) .* (x >= 0.5 & x < 0.6) + ...
    1/Evec(7)*(gFunc(x) + C) .* (x >= 0.6 & x < 0.7) + ...
    1/Evec(8)*(gFunc(x) + C) .* (x >= 0.7 & x < 0.8) + ...
    1/Evec(9)*(gFunc(x) + C) .* (x >= 0.8 & x < 0.9) + ...
    1/Evec(10)*(gFunc(x) + C) .* (x >= 0.9 & x <= 1.0);

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

xTrue = linspace(0, 1, 1000);
plot(xTrue, uTrue(xTrue), 'LineWidth', 2);
xlabel('$x$');
ylabel('$u^N$');
legend('$u^{\mathrm{true}}(x)$', 'Location', 'northwest');
title('FEM Solution vs. True Solution');
hold on;

%% FEM CG Solution
[xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h);
tic;
[uN, error, PE, CGIter] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType);
elapsed_time_CG = toc;

plot(xglobe, uN, 'r*', 'MarkerSize', 4);
legend('$u^{\mathrm{true}}(x)$', '$u^N_{\mathrm{CG}}$', 'Location', 'northwest');
hold off;

%% Mesher Function
function [xglobe, Nn, conn] = Mesh1D(p, Ne, x0, h)
    Nn = p * Ne + 1;
    xglobe = zeros(1, Nn);
    xglobe(1) = x0;
    for node = 1:Nn-1
        elem = floor((node-1)/p) + 1;
        xglobe(node+1) = xglobe(node) + h(elem)/p;
    end
    conn = zeros(Ne, p+1);
    for e = 1:Ne
        conn(e, :) = (e-1)*p + 1 : e*p + 1;
    end
end

%% Shape Functions
function [ShapeFunc, ShapeDer] = evalShape(p, pts)
    switch p
        case 1
            ShapeFunc = [(1 - pts)/2, (1 + pts)/2];
            ShapeDer = [-0.5, 0.5];
    end
end

%% FEM CG Solver
function [uN, error, PE, count] = myFEMCG(p, Ne, Nn, conn, xglobe, force, Efunc, BC0, BCL, duTrue, CGTOL, BCType)
    [wts, pts] = myGauss(p);
    [ShapeFunc, ShapeDer] = evalShape(p, pts);

    % Initialize global stiffness matrix (tridiagonal)
    d = zeros(Nn, 1); % Diagonal
    u = zeros(Nn-1, 1); % Upper diagonal
    l = zeros(Nn-1, 1); % Lower diagonal
    R = zeros(Nn, 1);

    for e = 1:Ne
        id = conn(e, :);
        Ke = zeros(2);
        for q = 1:length(pts)
            x_zeta = xglobe(id) * ShapeFunc(q, :)';
            J = xglobe(id) * ShapeDer(q, :)';
            E_val = Efunc(x_zeta);
            B = ShapeDer(q, :) / J;
            Ke = Ke + wts(q) * E_val * (B' * B) * J;
            Re = force(x_zeta) * ShapeFunc(q, :)' * J * wts(q);
            R(id) = R(id) + Re;
        end
        i = id(1); j = id(2);
        d(i) = d(i) + Ke(1,1);
        u(i) = u(i) + Ke(1,2);
        l(j-1) = l(j-1) + Ke(2,1);
        d(j) = d(j) + Ke(2,2);
    end

    % Apply Dirichlet BCs
    if BCType(1)
        d(1) = 1;
        u(1) = 0;
        R(1) = BC0;
        if Nn > 1
            R(2) = R(2) - l(1)*BC0;
            l(1) = 0;
        end
    end
    if BCType(2)
        d(end) = 1;
        l(end) = 0;
        R(end) = BCL;
        if Nn > 1
            R(end-1) = R(end-1) - u(end-1)*BCL;
            u(end-1) = 0;
        end
    end

    % Preconditioner (diagonal)
    T = 1./sqrt(d);
    d_hat = d .* (T.^2);
    u_hat = u .* (T(1:end-1) .* T(2:end));
    l_hat = l .* (T(2:end) .* T(1:end-1));
    R_hat = R .* T;

    % CG Solver
    a = zeros(Nn, 1);
    r = R_hat - matrixM(d_hat, u_hat, l_hat, a);
    z = r;
    rho = r'*r;
    count = 0;

    while sqrt(rho) > CGTOL
        count = count + 1;
        Kz = matrixM(d_hat, u_hat, l_hat, z);
        alpha = rho / (z'*Kz);
        a = a + alpha*z;
        r = r - alpha*Kz;
        rho_new = r'*r;
        beta = rho_new / rho;
        z = r + beta*z;
        rho = rho_new;
    end

    uN = a .* T; % Apply preconditioner inverse

    % Error calculation
    errNum = 0;
    errDen = 0;
    for e = 1:Ne
        id = conn(e,:);
        for q = 1:length(pts)
            x_zeta = xglobe(id) * ShapeFunc(q, :)';
            J = xglobe(id) * ShapeDer(q, :)';
            duN = (ShapeDer(q, :) / J) * uN(id);
            du_true = duTrue(x_zeta);
            errNum = errNum + (du_true - duN)^2 * Efunc(x_zeta) * J * wts(q);
            errDen = errDen + du_true^2 * Efunc(x_zeta) * J * wts(q);
        end
    end
    error = sqrt(errNum / errDen);

    PE = 0.5 * uN' * matrixM(d, u, l, uN) - uN' * R;
end

%% Matrix-Vector Product for Tridiagonal Matrix
function Ks = matrixM(d, u, l, s)
    Nn = length(s);
    Ks = zeros(Nn, 1);
    Ks(1) = d(1)*s(1) + u(1)*s(2);
    Ks(end) = l(end)*s(end-1) + d(end)*s(end);
    for i = 2:Nn-1
        Ks(i) = l(i-1)*s(i-1) + d(i)*s(i) + u(i)*s(i+1);
    end
end

%% Gauss Points
function [wts, pts] = myGauss(p)
    ptsNeed = p + 1;
    switch ptsNeed
        case 2
            wts = [1; 1];
            pts = [-0.5773502691896257; 0.5773502691896257];
        case 3
            wts = [0.8888888888888888; 0.5555555555555556; 0.5555555555555556];
            pts = [0; -0.7745966692414834; 0.7745966692414834];
        case 4
            wts = [0.6521451548625461; 0.6521451548625461; 0.3478548451374538; 0.3478548451374538];
            pts = [-0.3399810435848563; 0.3399810435848563; -0.8611363115940526; 0.8611363115940526];
        otherwise
            wts = 2;
            pts = 0;
    end
end