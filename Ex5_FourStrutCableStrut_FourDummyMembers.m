% For preprint: Anton Tkachuk, Robustness of rank minimization heuristics for form-finding of tensegrity structures
% Submitted to Computers & Structures in 2021
% Contact: anton.tkachuk@kau.se
% 2021-09-22

% 3D 24-member self-equilibrated tensegrity obtained from the four struct
% cable by addid 4 dummy members similarly to
% Tran, H. C., & Lee, J. (2010). Advanced form-finding for 
% cable-strut structures. International Journal of Solids and
% Structures, 47(14-15), 1785-1794.

% Relies on CVX-packege for disciplined convex optimization
% Compatibility is checked for Version 2.2, Build 1148
% Calls 3D visualization function in Form_finding_plot3D.m
clear; close all;
format long

% 1. Input and preprocessing
% 1.1 Input data
nele = 24;
nnode=12;
eps=0.01
delta =1e-6
ID = [1 5; 2 7; 3 9; 4 11; 1 6;   2 8; 3 10; 4 12; 5 7; 7 9;    9 11; 11 5; 6 8; 8 10; 10 12;    12 6; 5 6; 7 8; 9 10; 11 12;   1 2; 2 3; 3 4; 4 1]
dummyflag = [0 0 0 0 0   0 0 0 0 0   0 0 0 0 0   0 0 0 0 0    1 1 1 1 ];

C = zeros(nnode,nele);

% Tran, H. C., & Lee, J. (2010). Advanced form-finding for cable-strut structures. International Journal of Solids and Structures, 47(14-15), 1785-1794.
x= [0; 10; 10; 0;  2.50; 2.50; 7.50; 7.50; 7.50; 7.50; 2.50; 2.50];
y= [0; 0; 10; 10; 2.50; 2.50; 2.50; 2.50; 7.50; 7.50; 7.50; 7.50];
z= [0; 0; 0; 0;  2.00; -2.00;2.00; -2.00;  2.00; -2.00;2.00; -2.00;  2.00; -2.00;2.00; -2.00]
qqviz = [1,1,1,1, 1,1,1,1, 0.5,0.5,0.5,0.5, 0.5,0.5,0.5,0.5, -0.5,-0.5,-0.5,-0.5, -0.5,-0.5,-0.5,-0.5]
Form_finding_plot3D(x,y,z,ID,qqviz,dummyflag)


 
for i=1:nele
    C(ID(i,1),i) = -1;
    C(ID(i,2),i) =  1;
end

% 2. Solution
% 2.1 solvers options
NUM_RUNS = 5                % number of iterations for log-det heuristics
W=eye(nnode);
rank_evol = zeros(NUM_RUNS,1)
%cvx_solver mosek
cvx_solver SDPT3
%cvx_solver sedumi
%cvx_precision low
tot_it = 0; % accumulated iteration and cpu time for semi-definite programs
tot_time = 0;

% 2.2 loop over iterations for log-det heuristic 
% here 5 iterations are performed with a break condition on saturation of
% the rank of the force density method
for k = 1:NUM_RUNS
cvx_begin 
  variable Q(nele,nele) diagonal
  minimize( trace(W*C*Q*C') )
  subject to
  Q(1,1) >= eps
  Q(2,2) >= eps
  Q(3,3) >= eps
  Q(4,4) >= eps
  Q(5,5) >= eps
  Q(6,6) >= eps 
  Q(7,7) >= eps
  Q(8,8) >= eps
  Q(9,9) >= eps
  Q(10,10) >= eps
  Q(11,11) >= eps
  Q(12,12) >= eps
  Q(13,13) >= eps
  Q(14,14) >= eps 
  Q(15,15) >= eps
  Q(16,16) >= eps
  Q(17,17) <= -eps
  Q(18,18) <= -eps
  Q(19,19) <= -eps 
  Q(20,20) <= -eps
  %Q(21,21) <= -eps
  %Q(22,22) <= -eps
  %Q(23,23) <= -eps
  %Q(24,24) <= -eps 
  C*Q*C' == semidefinite(nnode)
cvx_end
 tot_it = tot_it + cvx_slvitr;
 tot_time = tot_time + cvx_cputime;
 rank_evol(k,1) = rank(C*Q*C',1e-6);

 fprintf(1,'   found a solution with rank %d...\n', rank_evol(k,1));
 W =  inv(C*Q*C'+ delta*eye(nnode));
 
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
% [e,v] = svd(C*diag(qqviz)*C')

% 3. Post-processing 
% generation of geometry - finding alphas and betas
 [e,v] = svd(C*Q*C')
% select nodes 1,2,11,12 as the free nodes-> they define the final geometry
% hardcoded nodal positions of nodes 1,2,11,12
 rind = [1 2 11 12]

nind = 4

phi = e(:,(nnode-nind+1):nnode)

GeoK= phi(rind,1:nind)

svd(GeoK)
% linear solve
c1 = GeoK\[0.0;10.0; 2.5; 2.5] % alphas
c2 = GeoK\[0.0; 0.0; 7.5; 7.5] % betas
c3 = GeoK\[0.0; 0.0; 2.0;-2.0] % gammas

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
fileID = fopen('Ex5_3D_FourCableStrutFourDummyMembers_res.txt','w');
fprintf(fileID,'%12.8f\n',full(diag(Q)));
fclose(fileID);

fileID = fopen('Ex5_3D_FourCableStrutFourDummyMembers_rank_evol_res.txt','w');
fprintf(fileID,'%12.8f\n',full(rank_evol));
fclose(fileID);

rank(C*diag(qqviz)*C',1e-6)

eig(C*diag(qqviz)*C')

C*diag(qqviz)*C'

rank_geometr_matr3D(C,xstar,ystar,zstar)
