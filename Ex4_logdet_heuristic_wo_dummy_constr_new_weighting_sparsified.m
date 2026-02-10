% For preprint: Anton Tkachuk, Robustness of rank minimization heuristics for form-finding of tensegrity structures
% Submitted to Computers & Structures in 2021
% Contact: anton.tkachuk@kau.se
% 2021-09-21

% 2D 18-member basic self-equilibrated tensegrity for testing influence of
% constraint on the robustness of force density recovery

% Relies on CVX-packege for disciplined convex optimization
% Compatibility is checked for Version 2.2, Build 1148
% Calls 2D visualization function in Form_finding_plot2D.m
clear all; close all;

% 1. Input and preprocessing
% 1.1 Input data
nele = 18;
nnode=10;
eps=0.01
delta =1e-6
ID = [1 3; 2 9; 1 4; 2 10; 3 5 ; 7 9; 4 6; 8 10; 3 6; 7 10; 5 7; 6 7 ; 6 8; 3 4; 9 10; 5 6; 7 8; 1 2 ] %8 9
dummyflag = [0 0 0 0 0   0 0 0 0 0   0 0 0 0 0   0 0  1 ];

x = [-5; 5; -3; -3; -1; -1; 1; 1; 3; 3];
y = [0; 0; 1.6;  -0.4;  1.2;  -0.8;  0.8; -1.2;  0.4;  -1.6];
qvizual = [1; 1; 1; 1; 1; 1; 1; 1; 1; 1; 1; 1; 1; -1; -1; -1; -1; -1]

Form_finding_plot2D(x,y,ID,qvizual,dummyflag)

C = zeros(nnode,nele);

 
for i=1:nele
    C(ID(i,1),i) = -1;
    C(ID(i,2),i) =  1;
end

% 2. Solution
% 2.1 solvers options
NUM_RUNS = 5                % number of iterations for log-det heuristics
rank_evol = zeros(NUM_RUNS,1)
W=eye(nnode);
%cvx_solver SDPT3
cvx_solver sedumi
%cvx_precision low
tot_it = 0; % accumulated iteration and cpu time for semi-definite programs
tot_time = 0;

% 2.2 loop over iterations for log-det heuristic 
% here 5 iterations are performed with a break condition on stagnation of
% rank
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
  Q(14,14) <= -eps 
  Q(15,15) <= -eps
  Q(16,16) <= -eps
  Q(17,17) <= -eps
  %Q(18,18) <= -eps
  C*Q*C' == semidefinite(nnode)
cvx_end
 tot_it = tot_it + cvx_slvitr;
 tot_time = tot_time + cvx_cputime;
 rank_evol(k,1) = rank(C*Q*C',1e-6);

 fprintf(1,'   found a solution with rank %d...\n', rank_evol(k,1));
% W =  inv(C*Q*C'+ delta*eye(nnode));
%  W(abs(W)<0.01/delta) = 0
W= sappinv(C*Q*C'+ delta*eye(nnode),C*C')
% W= sappinv(C*Q*C'+ delta*eye(nnode),C*C'*C*C')
 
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

% select nodes 1-3 as the free nodes-> they define the final geometry
% hardcoded nodal positions of nodes 1-3
rind = [1 2 3]

nind = 3

phi = e(:,(nnode-nind+1):nnode)

GeoK= phi(rind,1:nind)

svd(GeoK)
% linear solve
c1 = GeoK\[-5.0;5.0; -2.0]% alphas
c2 = GeoK\[0;0;1.4]% betas

% generation
xstar = phi*c1
ystar = phi*c2

% vizualization
Form_finding_plot2D(xstar,ystar,ID,qq,dummyflag)

% check of equilibrium for given force densities and found geometry!
% must be zero!
C*Q*C'*xstar

C*Q*C'*ystar

% write down the force densities to file
fileID = fopen('Ex4_logdet_wo_constr_res.txt','w');
fprintf(fileID,'%12.8f\n',full(diag(Q)));
fclose(fileID);

rank_evol

W=full(W)
