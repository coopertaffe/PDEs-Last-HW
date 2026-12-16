%% PDES the last homework
clear ; close all ; clc

% want to solve poisson on a sphere
f = @(theta,phi) -2*cos(theta);
u =  @(theta,phi) cos(theta);

%V is a list of 3d N_v vertices
%T is a list of N_t triangles
% N defines the level of refinement for the sphere.
% Increasing N by 1 roughly halves the average edge length
Nv = [0,1,2,3];
err_N = zeros(length(Nv),1);
h_mesh = zeros(length(Nv),1);
for i = 1:length(Nv)
    N = Nv(i);
[V,T] = icosphere(N);

%calculate min edge
edges = [T(:,[1 2]);
         T(:,[2 3]);
         T(:,[3 1])];

edge_lengths = sqrt(sum((V(edges(:,1),:) - V(edges(:,2),:)).^2,2));

h_mesh(i) = min(edge_lengths);

%make the global matrices
[S,M] = get_FEM_Mats(V,T);


[phi, theta, ~] = cart2sph(V(:, 1), V(:, 2), V(:, 3));
theta = theta + pi/2; %put theta in [0,pi]
u_ex_i = u(theta,phi);
f_i = f(theta,phi);

%solve linear system
I = speye(size(S));
epsilon = 1e-8;
u_FEM = (S + epsilon*I) \ (-M*f_i);

%error
e = u_ex_i-u_FEM;
Error = sqrt(e'*M*e);
err_N(i) = Error;


end

% Plot convergence
figure;
loglog(h_mesh,err_N,'o-','LineWidth',2.5);
hold on;

% Reference second-order slope
reference = err_N(1)*(h_mesh/h_mesh(1)).^2;
loglog(h_mesh,reference,'k--','LineWidth', 1.5);

xlabel('Minimum edge length h');
ylabel('L2 error');
legend('FEM error','Slope 2','Location','best');
grid on;


%making global matrices out of local matrices
function [S,M] = get_FEM_Mats(V,T)

Nv = size(V,1);
Nt = size(T,1);

%sparse matrix entries
rows = zeros(9*Nt,1);
cols = zeros(9*Nt,1);
Svals = zeros(9*Nt,1);
Mvals = zeros(9*Nt,1);

for k = 1:Nt

    %triangle vertices
    tri = T(k,:);

    r1 = V(tri(1),:);
    r2 = V(tri(2),:);
    r3 = V(tri(3),:);

    %edge vectors
    E1 = r3-r2;
    E2 = r1-r3;
    E3 = r2-r1;

    E = [E1; E2; E3];

    %area
    A = 0.5*norm(cross(E1,E2));

    %local matrices
    Sk = (E*E')/(4*A);

    Mk = (A/12)*[2 1 1;
                 1 2 1;
                 1 1 2];

    % Global indices for this triangle
    [ii,jj] = ndgrid(tri,tri);

    ind = 9*(k-1)+(1:9);

    rows(ind) = ii(:);
    cols(ind) = jj(:);

    Svals(ind) = Sk(:);
    Mvals(ind) = Mk(:);

end

% Assemble sparse global matrices
S = sparse(rows,cols,Svals,Nv,Nv);
M = sparse(rows,cols,Mvals,Nv,Nv);

end