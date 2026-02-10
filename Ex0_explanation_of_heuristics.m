% For preprint: Anton Tkachuk, Robustness of rank minimization heuristics for form-finding of tensegrity structures
% Submitted to Computers & Structures in 2021
% Contact: anton.tkachuk@kau.se
% 2021-09-21

% 2D 6-member basic self-equilibrated tensegrity for explanation purposes
% Node numbering coinsides with the reference
% Wang, Yafeng, Xian Xu, and Yaozhi Luo. "Form-finding of tensegrity structures via rank minimization of
% force density matrix." Engineering Structures 227 (2021): 111419.

% Relies on CVX-packege for disciplined convex optimization
% Compatibility is checked for Version 2.2, Build 1148
% Calls 2D visualization function in Form_finding_plot2D.m
clear; close all;

% 1. Input and preprocessing
% 1.1 Input data
nele = 6;   % number of elements
nnode=4;    % number of nodes
eps=0.01    % tolerance in sign inequality for force densities
delta =1e-6 % tolerance for log-det heuristics
% connectivity of of members
ID = [1 3; 1 4; 2 3; 2 4; 1 2; 3 4; ]
% 1.2 convert connectivity to C matrix
C = zeros(nnode,nele);
for i=1:nele
    C(ID(i,1),i) = -1;
    C(ID(i,2),i) =  1;
end
% dummyflag tells whether it is a dummy member to convert tensegrity with
% bc to a self-equilibrated tensegrity
%  1 means green dashed line or dummy truss
dummyflag = [0 0 0 0 0 1];

% coordinates settings for vizualiation of reference structure
x = [3 ; 3;   0; 6]
y = [2 ; -2;  0; 0]
% vizualisation of the reference structure
 Form_finding_plot2D(x,y,ID,[1 1 1 1 -1 -1],dummyflag)
 
% 2. Solution

% 2.1 solvers options
NUM_RUNS = 5                % number of iterations for log-det heuristics
cvx_solver SDPT3
%cvx_precision low
W=eye(nnode); % initial weighting matrix - identity

% 2.2 loop over iterations for log-det heuristic 
% here 5 iterations are performed w/o any break conditions
for k = 1:NUM_RUNS
cvx_begin 
  variable Q(nele,nele) diagonal
  minimize( trace(W*C*Q*C') )
  subject to
  Q(1,1) >= eps
  Q(2,2) >= eps
  Q(3,3) >= eps
  Q(4,4) >= eps
  Q(5,5) <= -eps
  Q(6,6) <= -eps 
  C*Q*C' == semidefinite(nnode)
cvx_end
 % show the rank after the first run -> trace heuristic result
 if (k==1)
     eig(C*Q*C')
     diag(Q/Q(1,1))
 end
 
 fprintf(1,'   found a solution with rank %d...\n', rank(C*Q*C',1e-6));
W =  inv(C*Q*C'+ delta*eye(nnode));
end

% 2.3 Check the solution 
%see the force densities normalized with the q(1)
Q/Q(1,1)
% visualize the eigenvalues
eig(C*Q*C')

% 3. Post-processing 
% find eigenvalue and eigenvectors of the force density matrix
[e,v] = svd(C*Q*C')

% select nodes 2,3 and 4 as the free nodes-> they define the final geometry
 phi = e(:,2:4)

 % solve for coefficients c1==alpha, c2==beta
 c1 = phi(2:4,1:3)\[3;0;6]
 c2 = phi(2:4,1:3)\[-1.6;0;0]
 % recovering the geometry
 xstar = phi*c1
 ystar = phi*c2
% visualization of final geometry
 Form_finding_plot2D(xstar,ystar,ID,diag(Q),dummyflag)

 % save force densities to the file below (unscaled, i.e. depend on eps)
fileID = fopen('Ex0_2D_base_tensegrity_4_nodes_logdet_res.txt','w');
fprintf(fileID,'%12.8f\n',full(diag(Q)));
fclose(fileID);
 