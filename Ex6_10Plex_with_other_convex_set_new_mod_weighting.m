% For preprint: Anton Tkachuk, Robustness of rank minimization heuristics for form-finding of tensegrity structures
% Submitted to Computers & Structures in 2021
% Contact: anton.tkachuk@kau.se
% 2021-09-22
clear; close all;

% 3D N-plex self-equilibrated tensegrity with constraints between force densities
%(this structure does not need dummy members)
% reference solutions can be found e.g.
% Koohestani, K. (2020). Innovative numerical form-finding of tensegrity structures.
% International Journal of Solids and Structures, 206, 304-313.


% 1. Input and preprocessing
% 1.1 Input data
% number of nodes in the basis of cylindrical prismatic N-plex 
plexN = 10
% the radius of cylinder and the height
R=10
H=10

% parameter of algorithm
eta=3.0
zeta1=1.2
zeta2=0.5
tol=1e-6
delta =1e-8
gamma0=1e-6;
p=0.2;
decaycoeff=0.3;

% generation on number of nodes, number of cable and strut members
nele = 4*plexN;
nnode=2*plexN;
eps=0.01

% generation of the connectivity
ID = zeros(nele,2);
dummyflag = zeros(nele);
for k=1:(plexN-1)
    ID(k,1)=k;
    ID(k,2)=k+1;
    ID(plexN+k,1)=k;
    ID(plexN+k,2)=plexN+k;    
    ID(2*plexN+k,1)=plexN+k;
    ID(2*plexN+k,2)=plexN+k+1; 
    ID(3*plexN+k,1)=k;
    ID(3*plexN+k,2)=plexN+k+1;
end
ID(plexN,1)=plexN;
ID(plexN,2)=1;
ID(2*plexN,1)=plexN;
ID(2*plexN,2)=2*plexN;    
ID(3*plexN,1)=2*plexN;
ID(3*plexN,2)=plexN+1; 
ID(4*plexN,1)=plexN;
ID(4*plexN,2)=plexN+1;

C = zeros(nnode,nele);

% Guess of geometry for vizualiation
x=zeros(nnode)
y=zeros(nnode)
z=zeros(nnode)
qqviz=zeros(nele)
for k=1:plexN
    x(k)= R*cos(2*pi*k/plexN);
    y(k)= R*sin(2*pi*k/plexN);
    z(k)=0;
    x(plexN+k)= R*cos(2*pi*(k+0.5)/plexN);
    y(plexN+k)= R*sin(2*pi*(k+0.5)/plexN);
    z(plexN+k)=H;
    qqviz(k)=1;
    qqviz(plexN+k)=1;
    qqviz(2*plexN+k)=1;
    qqviz(3*plexN+k)=-1;
end
% perfect cylindrical N-plex to check topology
Form_finding_plot3D(x,y,z,ID,qqviz,dummyflag)
 
for i=1:nele
    C(ID(i,1),i) = -1;
    C(ID(i,2),i) =  1;
end




% 2. Solution
% 2.1 solvers options
NUM_RUNS = 5                % number of iterations for log-det heuristics
Q0=qqviz;
%W=inv(C*Q0*C'+ delta*eye(nnode))
W=eye(nnode);
rank_evol = zeros(NUM_RUNS,1)
cvx_solver SDPT3
%cvx_solver sedumi
cvx_precision high
tot_it = 0; % accumulated iteration and cpu time for semi-definite programs
tot_time = 0;

% A matrix in concise form of sign inequaliy
QQ=zeros(nele,nele);
for k=1:plexN
    QQ(k,k)=zeta2;
    QQ(plexN+k,plexN+k)=1;
    QQ(2*plexN+k,2*plexN+k)=zeta2;
    QQ(3*plexN+k,3*plexN+k)=-zeta1;
end

% 2.2 loop over iterations for log-det heuristic 
% here 5 iterations are performed with a break condition on saturation of
% the rank of the force density method

for k = 1:NUM_RUNS
cvx_begin 
  variable Q(nele,nele) diagonal
  minimize( trace(W*C*Q*C') )
  subject to
  Q*QQ >= eps*eye(nele)
 % Q(1,1) == eta*Q(2,2)
  C*Q*C' == semidefinite(nnode)
cvx_end
 tot_it = tot_it + cvx_slvitr;
 tot_time = tot_time + cvx_cputime;
 rank_evol(k,1) = rank(C*Q*C',tol);
 
 if (k==1)
     eig(C*Q*C')
     diag(Q/Q(1,1))
 end

 fprintf(1,'   found a solution with rank %d...\n', rank_evol(k,1));
 % update of the weighting matrix

%  W=inv(C*Q*C'+ delta*eye(nnode))
%  
% W(abs(W)<0.0005/delta) = 0
W= sappinv(C*Q*C'+ delta*eye(nnode),C*C')
%W= sappinv(C*Q*C'+ delta*eye(nnode),C*C'*C*C')
 
 
 if (k>=3) && (rank_evol(k,1)==rank_evol(k-1,1)) && (rank_evol(k,1)==rank_evol(k-2,1))
     fprintf('rank objective stagnates over last 3 iterations')
     break
 end
end

% 2.3 Check the solution 
% now Q contans force densities on the diagonal
Q/Q(1,1)

qq = diag(Q/Q(1,1))

eig(C*Q*C')

 % 3. Post-processing 
% generation of geometry - finding alphas and betas
 [e,v] = svd(C*Q*C')
% select nodes 1,2,(plexN+1) and (plexN+2)  as the free nodes-> they define the final geometry
% hardcoded nodal positions of nodes (plexN+1) and (plexN+2)
 rind = [1 2 (plexN+1) (plexN+2)]

nind = 4

phi = e(:,(nnode-nind+1):nnode)

GeoK= phi(rind,1:nind)

svd(GeoK)
% linear solve
c1 = GeoK\[x(1);x(2); x(plexN+1); x(plexN+2)] % alphas
c2 = GeoK\[y(1);y(2); y(plexN+1); y(plexN+2)] % betas
c3 = GeoK\[z(1);z(2); z(plexN+1); z(plexN+2)] % gammas

% generation of geometry
xstar = phi*c1
ystar = phi*c2
zstar = phi*c3

% check of equilibrium for given force densities and found geometry!
% must be zero!
C*Q*C'*xstar

C*Q*C'*ystar

C*Q*C'*zstar

% vizualization
Form_finding_plot3D(xstar,ystar,zstar,ID,qq,dummyflag)

% write down the force densities to file
fname = strcat( 'ExZ_IRLS_3D_', string(plexN), 'Plex_q1_',string(eta),'q2_res.txt');
fileID = fopen(fname,'w');
fprintf(fileID,'%12.8f\n',full(diag(Q)));
fclose(fileID);

% write down the evolution of rank to file
fname = strcat( 'ExZ_IRLS_3D_', string(plexN), 'Plex_q1_',string(eta),'q2_rank_evolution_res.txt');
fileID = fopen(fname,'w');
fprintf(fileID,'%12.8f\n',full(rank_evol));
fclose(fileID);

W=full(W)
