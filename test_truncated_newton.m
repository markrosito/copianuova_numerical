clc; 
%TEST TRUNCATED NEWTON METHOD
%FUNCTION
f = @(x) rosenbrock(x);

%GRADIENT AND HESSIAN
gradf = @(x) grad_exact_rosenbrock(x);
Hessf = @(x) hess_exact_rosenbrock(x);

% STARTING POINT
x0 = [-1.2;1] ;

% PARAMETERS
% Newton
tolgrad = 1e-12; 
kmax = 1000;
% Backtracking 
rho = 0.5;
btmax = 30; 
% since rho =0.5 and in backtracking alpha_min = alpha * rho ^btmax;
% 0.5^30=10^( -9) --> good 

% Armijo
c1 = 1e-4; 
% Truncated
pcg_maxit = 50;

% Precondtioning
prec = true;
% Function handles for forcing term
fterm_linear = @(k, grad) 0.5;
fterm_suplin = @(k, grad) min(0.5, sqrt(norm(grad))); 
fterm_quadratic = @(k, grad) min(0.5, norm(grad));
fterms = fterm_quadratic;

% TRUNCATED NEWTON METHOD 
disp ("*** TRUNCATED NEWTON METHOD ***") 
tic
[ xk_trun, fk_trun, gradfk_norm_trun, k_trun, xseq_trun, btseq_trun, pcgiterseq_trun ] = ...
    truncated_newton_method ( prec , x0 , f , gradf , Hessf , kmax , ...
    tolgrad , c1 , rho , btmax , fterms , pcg_maxit );
toc 
disp(' ');
disp('*** TRUNCATED NEWTON FINISHED ***'); 
disp('*** TRUNCATED NEWTON RESULTS ***'); 
disp(' xk : ');
disp(xk_trun);

fprintf(' iterations : %d OVER %d\n', k_trun, kmax);

disp(' BACKTRACKING iterations : ');
disp(btseq_trun);
fprintf(' OVER %d\n', btmax);

disp(' INNER ( CG ) iterations : ');
disp(pcgiterseq_trun);

fprintf(' FINAL_VALUE : %.10e\n', fk_trun);
fprintf(' GRAD_F VALUE : %.10e\n', gradfk_norm_trun);