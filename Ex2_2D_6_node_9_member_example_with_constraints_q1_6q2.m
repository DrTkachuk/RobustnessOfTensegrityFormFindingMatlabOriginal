% For preprint: Anton Tkachuk, Robustness of rank minimization heuristics for form-finding of tensegrity structures
% Submitted to Computers & Structures in 2021
% Contact: anton.tkachuk@kau.se
% 2021-09-21

% 2D 9-member basic self-equilibrated tensegrity for testing influence of
% constraint on the robustness of force density recovery
% Node numbering does not coinside with the reference
% Wang, Yafeng, Xian Xu, and Yaozhi Luo. "Form-finding of tensegrity structures via rank minimization of
% force density matrix." Engineering Structures 227 (2021): 111419.

% Relies on CVX-packege for disciplined convex optimization
% Compatibility is checked for Version 2.2, Build 1148
% Calls 2D visualization function in Form_finding_plot2D.m
clear; close all;

% 1. Input and preprocessing
% 1.1 Input data
nele = 9;
nnode=6;
ID = [1 5; 2 6; 3 5; 4 6; 1 2; 3 4; 1 3; 2 4; 5 6;]
% dummy flag for vizualization - 1 means green dashed line or dummy truss
dummyflag = [0 0 0 0 0   0 0 0  1 ];
% regularization of force density
eps=0.01
% regularization of log-det heuristics
delta =1e-6
% number of runs for log-det heuristics, one run reduce to trace heuristics
NUM_RUNS = 5

C = zeros(nnode,nele);

% coordinates settings -- paper table 2 -- vizualization of
% topology/cable/truss assignemnt initial
x = [2 ; 5;  2 ; 5; 0; 7]
y = [2 ; 2; -2; -2; 0; 0]
qvizual = [1; 1; 1; 1; 1; 1; -1; -1; -1]

Form_finding_plot2D(x,y,ID,qvizual,dummyflag)

 
for i=1:nele
    C(ID(i,1),i) = -1;
    C(ID(i,2),i) =  1;
end

% 2. Solution
% 2.1 solvers options
NUM_RUNS = 5                % number of iterations for log-det heuristics
rank_evol = zeros(NUM_RUNS,1)
W=eye(nnode); % initial weighting matrix - identity
cvx_solver SDPT3
%cvx_solver sedumi
%cvx_precision low
tot_it = 0; % accumulated iteration and cpu time for semi-definite programs
tot_time = 0;

% 2.2 loop over iterations for log-det heuristic 
% here 5 iterations are performed w/o any break conditions
for k = 1:NUM_RUNS
cvx_begin 
  variable Q(9,9) diagonal
  minimize( trace(W*C*Q*C') )
  subject to
  Q(1,1) >= eps
  Q(2,2) >= eps
  Q(3,3) >= eps
  Q(4,4) >= eps
  Q(5,5) >= eps
  Q(6,6) >= eps 
  Q(7,7) <= -eps
  Q(8,8) <= -eps
  Q(9,9) <= -eps
  Q(1,1) == 6.0*Q(2,2)
  C*Q*C' == semidefinite(6)
cvx_end

 % show the rank after the first run -> trace heuristic result
 if (k==1)
     eig(C*Q*C')
     diag(Q/Q(1,1))
 end
 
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
q=diag(Q/Q(1,1))

% 3. Post-processing 
% generation of geometry - finding alphas and betas
[e,v] = svd(C*Q*C')
% select nodes 4-6 as the free nodes-> they define the final geometry
% hardcoded nodal positions of nodes 4-6
phi = e(:,4:6)

% linear solve
K_geom = phi(4:6,1:3)
svd(K_geom) % check that the matrix is not singular
alpha = K_geom\[5.25;0;7] % alphas
beta = K_geom\[-2.0;0.0;0.0] % betas

% generation of geometry
xstar = phi*alpha
ystar = phi*beta

% check of equilibrium for given force densities and found geometry!
% must be zero!
C*Q*C'*xstar
C*Q*C'*ystar
% vizualization
Form_finding_plot2D(xstar,ystar,ID,q,dummyflag)

% write down the force densities to file
fileID = fopen('Ex2_2D_6_node_tensegrity_with_q1_6q2_logdet_res.txt','w');
fprintf(fileID,'%12.8f\n',full(diag(Q)));
fclose(fileID);
