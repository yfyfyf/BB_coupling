% This program is modified from the code of the paper
% "Size effects in lattice structures and a comparison to micropolar
% elasticity" by Marcus Yoder, Lonny Thompson, and Joshua Summers.

clear all
close all

%% Input
coupling=10; %2

%% Setup the parameters.
global L epsilon nely nelx D macroWidth macroHeight nn IEN coords
L=200; % Global length, mm
a=10; % Length of unit cell, meter
epsilon=-1; % Applied strain
DeformationFactor = 1;

%% Define all of the output fields
P = defaultRun(1);
%If neccesary, set the number of elements in the X and Y direction
P.nelx = 20; P.nely = 20;
nelx = P.nelx; nely = P.nely;
macroWidth = L;
macroHeight = L;
% P.probType = 'stretchXfree'; %This sets the category of boundary conditions.
%Common options include:
%'stretchX','stretchY','stretchYfree','transverseY','transverseX','transverseYhinge','pureShear',
%'bendYfixed','bendXfixed','bendYfree','bendXfree'
switch coupling
    case 1
        theta=30; % Tangential angle of the curved beam, the unit is degree
        chiral=0; % Chirality, 0 for achiral
        D = Q_tetra1(theta);
        P.probType = 'stretchYfree'; %This sets the category of boundary conditions.
    case 2
        theta=60;
        chiral=1;
        D = Q_tetra2(theta,a);
        P.probType = 'bendYfree';
    case 3
        theta=30;
        chiral=1;
        D = Q_m(theta);
        P.probType = 'stretchYfree';
    case 4
        theta=30;
        chiral=0; 
        D = MP_Square_My(a,t,theta, chiral)
        P.probType = 'stretchYfree';
    case 5
        theta=0;
        chiral=0;
        D = MP_Rectangular(a,t,theta,chiral)
        P.probType = 'pureShear';
    case 6
        theta=30;
        chiral=0; 
        epsilon=0.1;
        D = MP_Hexagon(a,t,theta, chiral)
%         D = MP_Square_Mx(a,t,theta, chiral)
        P.probType = 'bendYfree';
    case 7
        theta=30; 
        chiral=0; 
        epsilon=0.1;
        D = MP_Square_Mx(a,t,theta, chiral)
        P.probType = 'bendYfree';
    case 8
        theta=30; 
        chiral=1;
        epsilon=0.1;
        D = MP_Rectangular(a,t,theta, chiral)
        P.probType = 'bendYfree';
        dispcmt('error')
    case 10
        theta=30;
        chiral=1;
        D = Q_5(theta,a);
        P.probType = 'momentX';
    otherwise
end

C = D;
disp('================ Effective stiffness matrix C (6x6) ================');
disp(C);

%% Make a mesh
[coords,IEN] = rectMesh();
ne = size(IEN,1);  % Number of elements

%% Initialize the global force, k, and B_stored matrixes and boundary conds
nn = size(coords,1);
ndof = nn*3; % Number of degrees of freedom. 3 per node. 
K = sparse(ndof,ndof);

%Create empty matrices for the unit cell decomposition
UCK = cell(P.numCellsHorz*P.numCellsVert,1);
for i = 1:P.numCellsHorz*P.numCellsVert
    UCK{i} = K;
end

% [u,free,essential,~] = boundaryConditions(coords,P.probType,false);
[u,free,essential,F] = boundaryConditions(coords,P.probType,false);

uPresc = u;

%uPrescribed will be used for sorting out which nodes are on the applied 
%displacement face.
%% Generate the local k and f matrixes and solve
%     Add them to the global matrix
% % loop over the elements
etaRow = [-sqrt(3/5),0,sqrt(3/5)]; etaRow = [etaRow,etaRow,etaRow];
xiRow = [-sqrt(3/5),-sqrt(3/5),-sqrt(3/5),0,0,0,sqrt(3/5),sqrt(3/5),sqrt(3/5)];
weight = [25,40,25,40,64,40,25,40,25]/81;
for e = 1:ne
      % loop over local node numbers to get their node global node numbers
      coord = coords(IEN(e,:),:);
      
      % ----------------------
      % Calculate the element stiffness matrix each time.
      % ----------------------
      
      ke = sparse(8*3,8*3);
      
      % Loop over the guass points
      for gu = 1:9
          eta = etaRow(gu);
          xi = xiRow(gu);
          wght = weight(gu);
          [B, J_det] = BMatrixQ(xi,eta,coord);
          ke = ke + transpose(B)*D*B*J_det*wght;
      end
     
      
     % Insert the element stiffness matrix into the global.
     nodes1 = IEN(e,:);
     dofNumbers(1:3:24) = nodes1*3-2;
     dofNumbers(2:3:24) = nodes1*3-1;
     dofNumbers(3:3:24) = nodes1*3-0;
     % multiply t*ke and add to global matrix. t = thickness or t_z
     K(dofNumbers,dofNumbers) = K(dofNumbers,dofNumbers) + ke;%#ok
     
     %Repeat for the unit cell matrices.
     whichUC = floor(mean(coords(nodes1,:))./[P.cellWidth,P.cellHeight])+1;
     whichUC = (whichUC(2)-1)*P.numCellsHorz+whichUC(1);
     UCK{whichUC}(dofNumbers,dofNumbers) = UCK{whichUC}(dofNumbers,dofNumbers) + ke;
end

K_ff = K(free,free);
F_f = F(free);
u(free) = K_ff \ (F_f-K(free,essential)*u(essential));

P.strainEnergyCont = u'*K*u/2;
% K_ff = K(free,free);
% F_f = zeros(length(free),1);
% u(free) = K_ff \ (F_f-K(free,essential)*u(essential));
% P.strainEnergyCont = u'*K*u/2;

%% Do the plots
if or(strcmp(P.plots,'all'),not(isempty(strfind(P.plots,'displacement'))))
    figure
    hold on
    sortingVec = [1,5,2,6,3,7,4,8];
    %This turns the element numbered coordinates into ccw numbered coordinates.
    %Plot the deformed configuration
    for e = 1:ne
        % loop over local node numbers to get their node global node numbers
        % get the global X,Y position of each node and put in array
        coord = coords(IEN(e,sortingVec),:);
        
        %% Plot the element outline and the displacments
        coordD = zeros(9,2);
        nodes  = IEN(e,sortingVec);
        for temp = 1:8
%             text(coord(temp,1),coord(temp,2),int2str(nodes(temp))); % Node number
            coordD(temp,2) = coord(temp,2) + DeformationFactor*u(3*nodes(temp)-1); % Y value
            coordD(temp,1) = coord(temp,1) + DeformationFactor*u(3*nodes(temp)-2); % X value 
            %coordD(temp,1) =  coordD(temp,1) - coordD(temp,2)*.01*multiplierScale; %This line deshears the shear.
        end
        
        coordI = coord;
        coordD(9,:) = coordD(1,:);
        coordI(9,:) = coordI(1,:);
        plot(coordI(:,1),coordI(:,2),'-g');
        plot(coordD(:,1),coordD(:,2), '-b');
    end
 %%自己加fullrow
 % === Full-row selector (only unit-cell boundary joints) ===
    dy   = macroHeight / nely;      % full-row spacing
    tolY = 1e-6 * L;                % y 判定容差（可调）

    y_all    = coords(:,2);
    isFullRowNodes = abs( y_all - round(y_all/dy)*dy ) <= tolY;

    %%自己加
    % === 叠加绘制：变形后的竖直中线 ===
x_middle = macroWidth/2;      % 原始竖直中线 x = L/2
tol      = 1e-3;              % 选点容差（与你后面用的一致）

% 取靠近中线的节点，并按原始 y 从下到上排序
mid_idx = find( abs(coords(:,1) - x_middle) < tol & isFullRowNodes );
[~, ord] = sort(coords(mid_idx,2));
mid_idx  = mid_idx(ord);

% 计算这些节点的变形后坐标
Xdef = coords(mid_idx,1) + DeformationFactor * u(3*mid_idx - 2);
Ydef = coords(mid_idx,2) + DeformationFactor * u(3*mid_idx - 1);

% 画到当前(第一幅)图上
plot(Xdef, Ydef, 'r-', 'LineWidth', 2);           % 一条红色实线
% 若想更醒目，可加点：plot(Xdef, Ydef, 'r.-', 'LineWidth',1.5,'MarkerSize',10)

    %%自己加结束
    axis auto
    axis equal
    tti= strcat('Element Deformation - Displacement of the elements shown in Blue');
    title(tti);
    hold off
end

figure
hold on
sortingVec = [1,5,2,6,3,7,4,8];


% Define middle y-coordinate and tolerance
x_middle = macroWidth / 2;
tolerance = 1e-3; % Tolerance for selecting nodes near the middle line
mid_num = find( abs(coords(:,1) - x_middle) < tolerance & isFullRowNodes );
mid_deform_joints = []; % To store deformed coordinates at the middle line joints

% Track nodes along the middle line that have been processed to avoid duplicates
added_nodes = false(size(coords, 1), 1);
%This turns the element numbered coordinates into ccw numbered coordinates.
%Plot the deformed configuration
for e = 1:ne
    % loop over local node numbers to get their node global node numbers
    % get the global X,Y position of each node and put in array
    coord = coords(IEN(e,sortingVec),:);
    
    %% Plot the element outline and the displacments
    coordD = zeros(9,2);
    dispy=zeros(9,1); dispx=zeros(9,1); dispcmt=zeros(9,1); 
    nodes  = IEN(e,sortingVec);
    for temp = 1:8
        coordD(temp,2) = coord(temp,2) + DeformationFactor*u(3*nodes(temp)-1); % Y value
        coordD(temp,1) = coord(temp,1) + DeformationFactor*u(3*nodes(temp)-2); % X value
        dispy(temp)=u(3*nodes(temp)-1);
        dispx(temp)=u(3*nodes(temp)-2);
        dispphi(temp)=u(3*nodes(temp));
        dispcmt(temp)=sqrt(dispy(temp)^2+dispx(temp)^2);
        %coordD(temp,1) =  coordD(temp,1) - coordD(temp,2)*.01*multiplierScale; %This line deshears the shear.

                % Check if the current node is in the list of middle line nodes
        if ismember(nodes(temp), mid_num) && ~added_nodes(nodes(temp))
            % Add the deformed joint coordinates to mid_deform_joints
            mid_deform_joints = [mid_deform_joints; nodes(temp), coordD(temp, :)];
            added_nodes(nodes(temp)) = true; % Mark this node as processed
        end
    end
    
    coordD(9,:) = coordD(1,:);
    dispy(9)=dispy(1); dispx(9)=dispx(1); 
    dispphi(9)=dispphi(1); dispcmt(9)=dispcmt(1); 
    
    if coupling==1 || coupling==2 || coupling==4 || coupling==9
        fill(coordD(:,1),coordD(:,2),dispx,'EdgeColor','none');
    elseif coupling==3 || coupling==5 || coupling==7
        fill(coordD(:,1),coordD(:,2),dispphi,'EdgeColor','none');
    elseif coupling==6 || coupling==8
        fill(coordD(:,1),coordD(:,2),dispcmt,'EdgeColor','none');
    %%%
    elseif coupling==10
    % 对 momentX 情况，用位移大小着色
        % patch(coordD(:,1),coordD(:,2),dispcmt,'EdgeColor','none');
         fill(coordD(:,1), coordD(:,2), dispcmt, 'EdgeColor','none');
    %%%
    end
end
axis auto
axis equal
colormap jet
colorbar
if coupling==1 || coupling==2 || coupling==4 || coupling==9
    tti= strcat('Displacement Contour, u2');
elseif coupling==3 || coupling==5
    tti= strcat('Displacement Contour, phi');
    if max(max(dispphi))>0
        caxis([0,max(max(dispphi))])
    else
        caxis([min(min(dispphi)),0])
    end
elseif coupling==7
    tti= strcat('Displacement Contour, phi');
elseif coupling==6 || coupling==8
    tti= strcat('Displacement Contour, u');
end
% title(tti);
hold off
axis off
set(gca,'FontSize',16);

mid_numu = zeros(length(mid_num), 1);
mid_numv = zeros(length(mid_num), 1);
mid_numx = zeros(length(mid_num), 1);
% Loop through the nodes on the middle line to extract their displacements.
for i = 1:length(mid_num)
    node = mid_num(i);
    mid_numu(i) = u(3*node - 2); % Displacement in x-direction.
    mid_numv(i) = u(3*node - 1); % Displacement in y-direction.
    mid_numy(i) = coords(node,2)+DeformationFactor*u(3*node-1);
end

% Plot the deformed middle line joints for visual confirmation
figure;

plot(mid_numy, mid_numu, 'o-'); % X and Y deformed coordinates
xlim([0 240]); % 限制横轴范围为 0–120 mm

xxx=mid_numy;
yyy=mid_numu';

xlabel('Deformed X-coordinate');
ylabel('Deformed Y-coordinate');
title('Deformed Positions of Joints on Middle Vertical Line');
grid on;

%% ===================== 新增：水平中线曲线 =====================
% 定义水平中线 y = macroHeight / 2 ，选取其附近的节点
y_middle = macroHeight / 2;
tol_h    = 1e-3;  % 选点容差（可与上面 tolerance 保持一致）

mid_h_idx = find(abs(coords(:, 2) - y_middle) < tol_h); % 接近水平中线的节点索引

% 提取这些节点的位移与变形后坐标
mid_h_u = zeros(length(mid_h_idx), 1);   % x 方向位移 u
mid_h_v = zeros(length(mid_h_idx), 1);   % y 方向位移 v
mid_h_x = zeros(length(mid_h_idx), 1);   % 变形后 x 坐标（用于横轴序）
mid_h_y = zeros(length(mid_h_idx), 1);   % 变形后 y 坐标（可选）

for i = 1:length(mid_h_idx)
    node = mid_h_idx(i);
    ux   = u(3*node - 2);
    uy   = u(3*node - 1);
    mid_h_u(i) = ux;
    mid_h_v(i) = uy;
    mid_h_x(i) = coords(node,1) + DeformationFactor * ux; % 变形后 x
    mid_h_y(i) = coords(node,2) + DeformationFactor * uy; % 变形后 y
end

% 为了曲线更平滑，按 x 坐标从小到大排序
[~, order_h] = sort(coords(mid_h_idx,1));
mid_h_x  = mid_h_x(order_h);
mid_h_u  = mid_h_u(order_h);
mid_h_v  = mid_h_v(order_h);
mid_h_y  = mid_h_y(order_h);

% —— 画两种常用表示 —— 
% (A) 与竖直中线对应的“位移-坐标”风格：横轴取‘未/变形 x 坐标’，纵轴取 y 位移 v
figure;
plot(mid_h_x, mid_h_v, 'o-');
xlim([0 240]); % 限制横轴范围为 0–120 mm
xlabel('Deformed X-coordinate along middle horizontal line');
ylabel('Y-displacement v');
title('Deformed Positions of Joints on Middle Horizontal Line');
grid on;

% % (B) 直接画“变形后的水平中线轨迹”（x,y）
% figure;
% plot(mid_h_x, mid_h_y, 'o-');
% axis equal
% xlabel('x (deformed)');
% ylabel('y (deformed)');
% title('Deformed Middle Horizontal Line (trajectory)');
% grid on;
%% =================== 新增代码结束 ============================


function [coords,IEN] = rectMesh()
global nelx nely macroWidth macroHeight nn
% This corresponds to an automatic rectangular mesh.
    %ne = nelx*nely; % number of elements
    nn = (2*nelx+1)*(nely+1)+nely*(nelx+1); % number of nodes

    el = 1;%In this loop count stores the element number.
    nnRow = 2*nelx+1;
    nnHalfRow = nelx+1;
    nnFullRow = nnRow+nnHalfRow;
    %Node number mapping stsarts with bottom left corner and goes through
    %the row, then the half row, then the next row. The first node in the
    %i-th full row is (i-1)*(nnRow+nnHalfRow)+1
    %nnCol = nely+1;
    IEN = zeros(nelx*nely,8); % Index of element nodes (IEN)
    % Each row, so nely # of row
    for i = 1:nely
        zerothNode = (i-1)*(nnRow+nnHalfRow);
        fullRowEnd = zerothNode+nnRow;
        % Each column, so nelx # of row
        for j= 1:nelx
            IEN(el,[1,5,2])=zerothNode+(j-1)*2+(1:3);
            IEN(el,[8,6])= fullRowEnd + j + [0,1];
            IEN(el,[4,7,3])=zerothNode+(j-1)*2+(1:3)+nnFullRow;
            el = el+1;
        end
    end

    % Find and store the global positions of each node
    % Each element rectangle. The aspect ratio is determined by the 
    % number off elements in the X and Y directions and the height and 
    % width of the beam.
    %
    % Store both the X and Y positions
    coords = zeros(nn,2);
    nextNode = 1; 
    for row = 1:nely
        %Enter the coordinates for the row.
        coords(nextNode+(1:nnRow)-1,1) = linspace(0,macroWidth,nnRow);
        coords(nextNode+(1:nnRow)-1,2) = (row-1)*macroHeight/nely;
        nextNode = nextNode+nnRow;
        %Enter the coordinates for the half row.
        coords(nextNode+(1:nnHalfRow)-1,1) = linspace(0,macroWidth,nnHalfRow);
        coords(nextNode+(1:nnHalfRow)-1,2) = (row-.5)*macroHeight/nely;
        nextNode = nextNode+nnHalfRow;
        %plot(coords(:,1),coords(:,2),'o'); xlim([-1,macroWidth+1]); ylim([-1,macroHeight+1]); 
    end
    %Enter the coordinates for the top row.
    coords(nextNode+(1:nnRow)-1,1) = linspace(0,macroWidth,nnRow);
    coords(nextNode+(1:nnRow)-1,2) = macroHeight;
end

% pick one element
coord = coords(IEN(1,:),:);

% build ke with original D
ke0 = zeros(24,24);
keSwap = zeros(24,24);
Pswap = eye(6); Pswap([3 4],[3 4]) = [0 1;1 0];   % swap e12/e21
Dswap = Pswap.'*D*Pswap;

for gu=1:9
    eta = etaRow(gu); xi = xiRow(gu); w = weight(gu);
    [B,J] = BMatrixQ(xi,eta,coord);
    ke0    = ke0    + B.'*D    *B*J*w;
    keSwap = keSwap + B.'*Dswap*B*J*w;
end

fprintf('||ke0||=%.3e, ||keSwap(e12<->e21)||=%.3e\n', norm(ke0,'fro'), norm(keSwap,'fro'));

