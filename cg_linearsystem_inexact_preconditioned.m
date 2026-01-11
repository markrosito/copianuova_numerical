function [xk_old, k, result_norm] = ...
    cg_linearsystem_inexact_preconditioned(A_input, L, U, ...
    external_point, gradf, eta, kmax)
%Modified CG with preconditioning 
%
%INPUTS
% A_input = Hessian matrix;
% L = lower triangular marix of the incomplete LU factorization;
% U = upper triangular matric of the incomplete LU factorization 
% external_point = n - dimensional column vector ( xk ) ;
% gradf = function handle that describes the gradient of f ;
% eta = positive real value , forcing parameter of INM condition ; 
% kmax = maximum number of iterations .
%
% OUTPUTS 
% xk_old = solution of the system ( descent direction pk ) ; 
% k = index of the last iteration performed ;
% result_norm = norm of the final solution .

% PRECONDITIONING
gradf_ext_point = gradf(external_point);

A = U\(L\A_input) ; 
b = U\(L\- gradf_ext_point);
% INITIALIZATION
x0 = zeros(size(external_point)); % Starting point 
xk_old = x0 ;
A_xk_old = A * xk_old ; 
rk = b - A_xk_old ;
pk = rk ; 
norm_b = norm(b) ;
k = 0;

% INM CONDITION 
% A_xk_old + gradf_ext_point = A_xk_old - b -> norm ( A_xk_old - b )= norm(rk)
result_norm = norm(rk);
while result_norm >= eta*norm_b && k < kmax
    zk = A * pk;
% NEGATIVE CURVATURE CHECK
    if pk'*zk <= eps*norm(pk)*norm(zk)
        disp ("Direction of negative curvature") ; 
        if k == 0
            xk_old = - gradf_ext_point ;
        end
        return ; % Return the previous iterate
    end
    alphak = rk'*pk/(pk'*zk); % Update step 
    xk_new = xk_old+alphak*pk; % Computation of the new solution
    rk = rk - alphak*zk;
    betak = rk'*zk/(pk'*zk);
    pk = rk+betak*pk;
    
    % Update INM condition
    result_norm = norm(rk);
    % Update descent direction pk 
    xk_old = xk_new;
    k = k + 1;
end

end