function [xglobe, Ne, Nn, conn] = Mesh3D(NeX,NeY,NeZ,Lx,Ly,Lz)
    % Number of Nodes (Nn) in each axis (X,Y,Z)
    NnX = NeX + 1;
    NnY = NeY + 1;
    NnZ = NeZ + 1;

    % Total Number of elements (Ne) in the domain
    Ne = NeX * NeY * NeZ;

    % Total Number of nodes (Nn) in the domain
    Nn = NnX * NnY * NnZ;
    
    % Initializing global node coordinates
    xglobe = zeros(Ne,3);

    % Matrix that stores the node num. given i,j,k coords. 
    nodeNum = zeros(Nn,3);
    
    % Initialize counter and divide length into nodes
    count = 1; 
    x = linspace(0, Lx, NnX);
    y = linspace(0, Ly, NnY);
    z = linspace(0, Lz, NnZ);
    
    % Loop through all nodes from inside to outside
    for k = 1:NnZ
        for j = 1:NnY
            for i = 1:NnX
                xglobe(count, :) = [x(i), y(j), z(k)];
                nodeNum(i, j, k) = count;
                count = count + 1;
            end
        end
    end
    
    % Initialize connectivity array
    conn = zeros(Ne,8);

    e = 0;

    % Loop through all nodes from inside to outside
    for k = 1:NeZ
        for j = 1:NeY
            for i = 1:NeX
                % Element number
                e = e + 1;

                % Bottom face:
                node1 = nodeNum(i, j, k);      % front, bottom left
                node2 = nodeNum(i+1, j, k);    % front, bottom right
                node3 = nodeNum(i+1, j+1, k);  % back, bottom right
                node4 = nodeNum(i, j+1, k);    % back, bottom left

                % Top face
                node5 = nodeNum(i,j,k+1);
                node6 = nodeNum(i+1, j, k+1);
                node7 = nodeNum(i+1, j+1, k+1);
                node8 = nodeNum(i, j+1, k+1);
                
                % Connectivity matrix
                conn(e, :) = [node1, node2, node3, node4, ...
                    node5, node6, node7, node8];
            end
        end
    end
end