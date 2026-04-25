function [Q] = Q_3(theta,a)

%% ---------------- Basic setup ----------------
nen  = 2;                 % Number of element nodes
ndof = 3;                 % dof per node: [ux, uy, phi]
n    = 2^5;               % segment number (32)
Ntot = (n+1)*ndof;        % total dof of segmented beam chain (3*n+3)

ien     = zeros(nen,n);
K_curLy = zeros(Ntot,Ntot);   % for vertical curved beam chain
K_curLx = zeros(Ntot,Ntot);   % for horizontal straight beam chain

for k = 1:n
    ien(1:2,k) = [k,k+1];
end

% location matrix (6 x n), mapping each 2-node beam element dof into global chain dof
im = zeros(nen*ndof,n);
for p = 1:n
    for r = 1:(ndof*nen)          % r = 1..6
        im(r,p) = (ien(1,p)-1)*ndof + r;
    end
end

%% ---------------- Material / section ----------------
E  = 6.1;        % Young's modulus
v  = 0.3;      %#ok<NASGU>
ro = 2700;     %#ok<NASGU>

Lx = a;        % unit cell length in x
Ly = Lx*1;     % unit cell length in y

t  = 4;
h  = 1.5;
Iz = t*h^3/12;
A  = t*h;

%% =========================================================
%  PART 1) Vertical curved beam chain  -> Kc_verti
%  corrected:
%  1) same angle distribution as latticeMesh_Wavy
%  2) actual segment length from projected height Ly
%% =========================================================
K_curLy(:) = 0;

theta_rad = theta*pi/180;
ori_v = zeros(n,1);

for i = 1:n
    if i <= n/2
        ori_v(i) = theta_rad * (1 - 2/n - 4*(i-1)/n);
    else
        ori_v(i) = -theta_rad * (1 - 2/n - 4*(i - n/2 - 1)/n);
    end
end

% actual segment length consistent with latticeMesh_Wavy
sum_cos_v = sum(cos(ori_v));
Lseg_v = Ly / sum_cos_v;

for i = 1:n
    a0 = Lseg_v/2;

    K_eV = [A*E/(2*a0),     0,            0,          -A*E/(2*a0),      0,              0;
            0,    3*E*Iz/(2*a0^3),    3*E*Iz/(2*a0^2),   0,      -3*E*Iz/(2*a0^3),   3*E*Iz/(2*a0^2);
            0,    3*E*Iz/(2*a0^2),    2*E*Iz/a0,         0,      -3*E*Iz/(2*a0^2),    E*Iz/a0;
           -A*E/(2*a0),     0,           0,            A*E/(2*a0),      0,              0;
            0,   -3*E*Iz/(2*a0^3), -3*E*Iz/(2*a0^2),     0,        3*E*Iz/(2*a0^3),  -3*E*Iz/(2*a0^2);
            0,    3*E*Iz/(2*a0^2),     E*Iz/a0,          0,       -3*E*Iz/(2*a0^2),   2*E*Iz/a0];

    T = [ cos(ori_v(i)), sin(ori_v(i)), 0,   0,            0,            0;
         -sin(ori_v(i)), cos(ori_v(i)), 0,   0,            0,            0;
          0,             0,            1,   0,            0,            0;
          0,             0,            0,   cos(ori_v(i)), sin(ori_v(i)), 0;
          0,             0,            0,  -sin(ori_v(i)), cos(ori_v(i)), 0;
          0,             0,            0,   0,            0,            1];

    K_ie = T' * K_eV * T;
    K_curLy(im(:,i),im(:,i)) = K_curLy(im(:,i),im(:,i)) + K_ie;
end

K1 = zeros(Ntot,Ntot);
K2 = zeros(Ntot,Ntot);

K1(:,1:3)           = K_curLy(:,1:3);
K1(:,4:6)           = K_curLy(:,3*n+1:3*n+3);
K1(:,7:3*n+3)       = K_curLy(:,4:3*n);

K2(1:3,:)           = K1(1:3,:);
K2(4:6,:)           = K1(3*n+1:3*n+3,:);
K2(7:3*n+3,:)       = K1(4:3*n,:);

Kc_verti = K2(1:6,1:6) - K2(1:6,7:end) * (K2(7:end,7:end)\K2(7:end,1:6));

%% =========================================================
%  PART 2) Horizontal straight beam chain -> Kc_hori
%% =========================================================
K_curLx(:) = 0;

ori_h = zeros(n,1);        % straight: ori = 0 for all segments
ori_h = ori_h*pi/180;      % still 0

Lseg_h = Lx / n;

for i = 1:n
    a0 = Lseg_h/2;

    K_eH = [A*E/(2*a0),     0,            0,          -A*E/(2*a0),      0,              0;
            0,    3*E*Iz/(2*a0^3),    3*E*Iz/(2*a0^2),   0,      -3*E*Iz/(2*a0^3),   3*E*Iz/(2*a0^2);
            0,    3*E*Iz/(2*a0^2),    2*E*Iz/a0,         0,      -3*E*Iz/(2*a0^2),    E*Iz/a0;
           -A*E/(2*a0),     0,           0,            A*E/(2*a0),      0,              0;
            0,   -3*E*Iz/(2*a0^3), -3*E*Iz/(2*a0^2),     0,        3*E*Iz/(2*a0^3),  -3*E*Iz/(2*a0^2);
            0,    3*E*Iz/(2*a0^2),     E*Iz/a0,          0,       -3*E*Iz/(2*a0^2),   2*E*Iz/a0];

    T = [ cos(ori_h(i)), sin(ori_h(i)), 0,   0,            0,            0;
         -sin(ori_h(i)), cos(ori_h(i)), 0,   0,            0,            0;
          0,             0,            1,   0,            0,            0;
          0,             0,            0,   cos(ori_h(i)), sin(ori_h(i)), 0;
          0,             0,            0,  -sin(ori_h(i)), cos(ori_h(i)), 0;
          0,             0,            0,   0,            0,            1];

    K_ie = T' * K_eH * T;
    K_curLx(im(:,i),im(:,i)) = K_curLx(im(:,i),im(:,i)) + K_ie;
end

K1(:,:) = 0; 
K2(:,:) = 0;

K1(:,1:3)           = K_curLx(:,1:3);
K1(:,4:6)           = K_curLx(:,3*n+1:3*n+3);
K1(:,7:3*n+3)       = K_curLx(:,4:3*n);

K2(1:3,:)           = K1(1:3,:);
K2(4:6,:)           = K1(3*n+1:3*n+3,:);
K2(7:3*n+3,:)       = K1(4:3*n,:);

Kc_hori = K2(1:6,1:6) - K2(1:6,7:end) * (K2(7:end,7:end)\K2(7:end,1:6));

%% =========================================================
%  Assemble the 2D unit (your original O-A-B-C-D condensation)
%% =========================================================

%% vertical beam connections: [OB, OD]
ori = [pi/2, pi/2];
ien2 = [1,5;
        3,1];

K_OAD = zeros(5*3);  % 5 nodes * 3 dof

for i = 1:length(ori)
    T = [cos(ori(i)), sin(ori(i)), 0,   0,           0,           0;
        -sin(ori(i)), cos(ori(i)), 0,   0,           0,           0;
         0,           0,           1,   0,           0,           0;
         0,           0,           0,   cos(ori(i)), sin(ori(i)), 0;
         0,           0,           0,  -sin(ori(i)), cos(ori(i)), 0;
         0,           0,           0,   0,           0,           1];

    Kc_y = T' * Kc_verti * T;
    Kc_y(abs(Kc_y)<1e-3) = 0;

    aN = ien2(1,i); bN = ien2(2,i);

    K_OAD(3*(aN-1)+1:3*aN, 3*(aN-1)+1:3*aN) = K_OAD(3*(aN-1)+1:3*aN, 3*(aN-1)+1:3*aN) + Kc_y(1:3,1:3);
    K_OAD(3*(aN-1)+1:3*aN, 3*(bN-1)+1:3*bN) = K_OAD(3*(aN-1)+1:3*aN, 3*(bN-1)+1:3*bN) + Kc_y(1:3,4:6);
    K_OAD(3*(bN-1)+1:3*bN, 3*(aN-1)+1:3*aN) = K_OAD(3*(bN-1)+1:3*bN, 3*(aN-1)+1:3*aN) + Kc_y(4:6,1:3);
    K_OAD(3*(bN-1)+1:3*bN, 3*(bN-1)+1:3*bN) = K_OAD(3*(bN-1)+1:3*bN, 3*(bN-1)+1:3*bN) + Kc_y(4:6,4:6);
end

%% horizontal beam connections: [OA, OC]
ori = [0, 0];
ien2 = [1,4;
        2,1];

for i = 1:length(ori)
    T = [cos(ori(i)), sin(ori(i)), 0,   0,           0,           0;
        -sin(ori(i)), cos(ori(i)), 0,   0,           0,           0;
         0,           0,           1,   0,           0,           0;
         0,           0,           0,   cos(ori(i)), sin(ori(i)), 0;
         0,           0,           0,  -sin(ori(i)), cos(ori(i)), 0;
         0,           0,           0,   0,           0,           1];

    Kc_x = T' * Kc_hori * T;
    Kc_x(abs(Kc_x)<1e-3) = 0;

    aN = ien2(1,i); bN = ien2(2,i);

    K_OAD(3*(aN-1)+1:3*aN, 3*(aN-1)+1:3*aN) = K_OAD(3*(aN-1)+1:3*aN, 3*(aN-1)+1:3*aN) + Kc_x(1:3,1:3);
    K_OAD(3*(aN-1)+1:3*aN, 3*(bN-1)+1:3*bN) = K_OAD(3*(aN-1)+1:3*aN, 3*(bN-1)+1:3*bN) + Kc_x(1:3,4:6);
    K_OAD(3*(bN-1)+1:3*bN, 3*(aN-1)+1:3*aN) = K_OAD(3*(bN-1)+1:3*bN, 3*(aN-1)+1:3*aN) + Kc_x(4:6,1:3);
    K_OAD(3*(bN-1)+1:3*bN, 3*(bN-1)+1:3*bN) = K_OAD(3*(bN-1)+1:3*bN, 3*(bN-1)+1:3*bN) + Kc_x(4:6,4:6);
end

% Condense out node O (node 1), keep A,B,C,D (nodes 2..5)
Kg = K_OAD(4:end,4:end) - K_OAD(4:end,1:3) * (K_OAD(1:3,1:3)\K_OAD(1:3,4:end));

%% =========================================================
% Taylor expansion to get Q (your original)
%% =========================================================
V = 2*Lx*Ly;
ori = [0, pi/2, pi, 3*pi/2];

syms e11 e22 e12 e21 k13 k23 real

E12 = (e12+e21)/2;
E21 = (e12+e21)/2;

phi = (e21-e12)/2;  % Omega=0 at center
psi0 = phi;

psi1 = psi0 + (k13*Lx*cos(ori(1)) + k23*Lx*sin(ori(1)));
psi2 = psi0 + (k13*Ly*cos(ori(2)) + k23*Ly*sin(ori(2)));
psi3 = psi0 + (k13*Lx*cos(ori(3)) + k23*Lx*sin(ori(3)));
psi4 = psi0 + (k13*Ly*cos(ori(4)) + k23*Ly*sin(ori(4)));

u1x = e11*Lx*cos(ori(1)) + E12*Lx*sin(ori(1));
u1y = e22*Lx*sin(ori(1)) + E21*Lx*cos(ori(1));

u2x = e11*Ly*cos(ori(2)) + E12*Ly*sin(ori(2));
u2y = e22*Ly*sin(ori(2)) + E21*Ly*cos(ori(2));

u3x = e11*Lx*cos(ori(3)) + E12*Lx*sin(ori(3));
u3y = e22*Lx*sin(ori(3)) + E21*Lx*cos(ori(3));

u4x = e11*Ly*cos(ori(4)) + E12*Ly*sin(ori(4));
u4y = e22*Ly*sin(ori(4)) + E21*Ly*cos(ori(4));

d = [u1x;u1y;psi1;
     u2x;u2y;psi2;
     u3x;u3y;psi3;
     u4x;u4y;psi4];

w =(1)*d.' * Kg * d / (2*V);
% w =(1/t)*d.' * Kg * d / (2*V);
c1  = diff(w,e11,e11);  c2  = diff(w,e11,e22);  c3  = diff(w,e11,e12);
c4  = diff(w,e11,e21);  c5  = diff(w,e11,k13);  c6  = diff(w,e11,k23);
c7  = diff(w,e22,e22);  c8  = diff(w,e22,e12);  c9  = diff(w,e22,e21);
c10 = diff(w,e22,k13);  c11 = diff(w,e22,k23);  c12 = diff(w,e12,e12);
c13 = diff(w,e12,e21);  c14 = diff(w,e12,k13);  c15 = diff(w,e12,k23);
c16 = diff(w,e21,e21);  c17 = diff(w,e21,k13);  c18 = diff(w,e21,k23);
c19 = diff(w,k13,k13);  c20 = diff(w,k13,k23);  c21 = diff(w,k23,k23);

Q = [c1,  c2,  c3,  c4,  c5,  c6;
     c2,  c7,  c8,  c9, c10, c11;
     c3,  c8, c12, c13, c14, c15;
     c4,  c9, c13, c16, c17, c18;
     c5, c10, c14, c17, c19, c20;
     c6, c11, c15, c18, c20, c21];

Q = double(Q);
Q(abs(Q)<1e-8) = 0;

% inv_Q = inv(Q); % optional, not used

end