% For preprint: Anton Tkachuk, Robustness of rank minimization heuristics for form-finding of tensegrity structures
% Submitted to Computers & Structures in 2021
% Contact: anton.tkachuk@kau.se
% 2021-09-21

% 2D 10-member basic self-equilibrated tensegrity for testing influence of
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
nele = 10;
nnode=6;
% regularization of force density
eps=0.01
ID = [1 5; 2 6; 3 5; 4 6; 1 2; 3 4; 1 3; 2 4; 5 6; 2 3]
% dummy flag for vizualization - 1 means green dashed line or dummy truss
dummyflag = [0 0 0 0 0   0 0 0  1 0];

C = zeros(nnode,nele);


% coordinates settings -- paper table 2
  x = [2 ; 5;  2 ; 5; 0; 7]
  y = [2 ; 2; -2; -2; 0; 0]

 
for i=1:nele
    C(ID(i,1),i) = -1;
    C(ID(i,2),i) =  1;
end

% 2. Solution
% 2.1 solvers options

%cvx_solver sedumi
cvx_solver SDPT3
%cvx_precision low
tot_it = 0; % accumulated iteration and cpu time for semi-definite programs
tot_time = 0;

% 2.2 Calling semi-definite programing via SVX package
cvx_begin 
  variable Q(nele,nele) diagonal
  minimize( trace( C*Q*C') )
  subject to
  Q(1,1) >= eps
  Q(2,2) >= eps
  Q(3,3) >= eps
  Q(4,4) >= eps
  Q(5,5) >= eps
  Q(6,6) >= eps 
  Q(7,7) <= -eps
  Q(8,8) <= -eps
  %Q(9,9) <= -eps
  Q(10,10) >= eps 
  C*Q*C' == semidefinite(6)
cvx_end

% 2.3 Check the solution 
% now Q contans force densities on the diagonal
diag(Q)/Q(1,1)

 tot_it = tot_it + cvx_slvitr;
 tot_time = tot_time + cvx_cputime;
 recovered_rank = rank(C*Q*C',1e-6);
 
qq = diag(Q/Q(1,1))

eig(C*Q*C')

% 3. Post-processing 
% generation of geometry - finding alphas and betas
[e,v] = svd(C*Q*C')

% select nodes 4-6 as the free nodes-> they define the final geometry
% hardcoded nodal positions of nodes 4-6
rind = [4 5 6]

nind = 3

% linear solve
phi = e(:,(nnode-nind+1):nnode)

GeoK= phi(rind,1:nind)

svd(GeoK)

c1 = GeoK\[5.0; 0.0; 7.0] %alphas
c2 = GeoK\[-2.1;0;0] % betas

% generation
xstar = phi*c1 
ystar = phi*c2

% vizualization
Form_finding_plot2D(xstar,ystar,ID,qq,dummyflag)

% check of equilibrium for given force densities and found geometry!
% must be zero!
C*Q*C'*xstar

C*Q*C'*ystar

% compearing the minimum with the one obtained by log-det heuristic
fileID = fopen('Ex3_logdet_wo_dummy_res.txt','r');
qq_logdet = textscan(fileID,'%12.8f\n');
fclose(fileID);

obj_Tr = trace(C*Q*C')

obj_Logdet = trace(C*diag(qq_logdet{1})*C')

true_min_check = (obj_Tr < obj_Logdet)

digits(5)

latex(sym(qq','d'))