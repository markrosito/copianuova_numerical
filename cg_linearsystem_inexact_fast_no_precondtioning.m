function [xk_old, k, result_norm] = ...
    cg_linearsystem_inexact_fast_no_precondtioning(external_point , ...
    gradf, eta, kmax)

%Modified CG with NO preconditioning
%
%INPUTS
% external_point = n-dimensional column vector (xk);
% gradf = function handle that describes the gradient of f;
% eta = positive real value , forcing parameter of INM condition ;
% kmax = maximum number of iterations .
%
% OUTPUTS
% xk_old = solution of the system ( descent direction pk ) ;
% k = index of the last iteration performed ;
% result_norm = norm of the final solution .
% MATRIX - FREE IMPLEMENTATION 
x0 = zeros(size(external_point)) ; 
% Starting point
xk_old = x0 ;
h = sqrt(eps) ;
gradf_ext_point = gradf(external_point) ; 
A_xk_old = (gradf(external_point+h*xk_old)-gradf_ext_point)/h; %Hessian

% INITIALIZATION
b = -gradf_ext_point; 
rk = b-A_xk_old;
pk = rk;
norm_b = norm(b);

k = 0;
% INM CONDITION 
% A_xk_old + gradf_ext_point = A_xk_old - b -> norm ( A_xk_old - b )= norm(rk)
result_norm = norm(rk) ;
while result_norm >= eta*norm_b && k<kmax
    A_pk = (gradf(external_point+h*pk)-gradf_ext_point)/ h;
    zk = A_pk;
    % NEGATIVE CURVATURE CHECK
    if pk'*zk <= eps*norm(pk)*norm(zk)
        disp("Direction of negative curvature") ; 
        if k == 0
            xk_old = - gradf_ext_point;
        end
        return ; % Return the previous iterate 
    end
    alphak = rk'*pk/(pk'*zk) ; % Update step
    xk_new = xk_old+alphak*pk ; % Computation of the new solution
    rk = rk-alphak*zk;
    betak = rk'*zk/(pk'*zk);
    pk = rk+betak*pk;
    % Update INM condition 
    result_norm = norm(rk);
    % Update descent direction pk
    xk_old = xk_new;
    k = k + 1;
end
end