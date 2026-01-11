function [xk ,fk ,norm_gradfk, k, xseq, btseq, cgiterseq] = ...
    truncated_newton_method(preconditioning, x0, f, gradf, Hessf, kmax, ...
    tolgrad, c1, rho, btmax, fterms, cg_maxit)

%INPUTS
% preconditioning = specifies whether to use precondtitioning or not (t/f);
% x0 = n-dimensional column vector;
% f = function handle that describes a function R^n->R;
% gradf = function handle that describes the gradient of f;
% Hessf = function handle that describes the Hessian of f ;
% kmax = maximum number of iterations permitted ;
% tolgrad = value used as stopping criterion w . r . t . the norm of the
% gradient ;
% c1 = the factor of the Armijo condition that must be a scalar in (0,1);
% rho = fixed factor , lesser than 1 , used for reducing alpha0 ;
% btmax = maximum number of steps for updating alpha during the 
% backtracking strategy ;
% fterms = function handle that describes the forcing parameter etak;
% cg_maxit = maximum number of steps for the pcg method to find pk.
% 
% OUTPUTS
% xk = the last x computed by the function ;
% fk = the value f ( xk ) ;
% norm_gradfk = value of the norm of gradf ( xk ) ;
% k = index of the last iteration performed ;
% xseq = n - by - k matrix where the columns are the xk computed during the
% iterations ;
% btseq = 1 - by - k vector where elements are the number of backtracking
% iterations at each optimization step ;
% cgiterseq = 1 - by - k vector where elements are the number of iterations
% needed to find pk at each step

% Function handle for Armijo condition
armijo_f = @(fk, alpha, gradfk, pk) fk+c1*alpha*gradfk'*pk;

% INITIALIZATION
xseq = zeros(length(x0), kmax);
btseq = zeros(1, kmax);
cgiterseq = zeros(1, kmax);

xk = x0;
fk = f(xk) ; 
gradfk = gradf(xk);

% Define gradient norm for Stopping Criterion
norm_gradfk = norm(gradfk);
k = 0;
% OUTER ITERATIONS 
while k < kmax && norm_gradfk >= tolgrad
    % Forcing parameter
    etak = fterms(k, gradfk);
    % INNER ITERATIONS
    if preconditioning == false 
        [pk, iterk, ~] = cg_linearsystem_inexact_fast_no_precondtioning (xk , gradf, etak, cg_maxit);
    else 
        % PRECONDITIONING 
        Hessfk = Hessf(xk);
        [L, U] = ilu(sparse(Hessfk));
        [pk, iterk, ~] = cg_linearsystem_inexact_preconditioned(Hessfk, L, U, xk, gradf, etak, cg_maxit);
    end
    % We now have a descent direction pk

    % Set alpha = 1 since it is a Newton - based method
    alpha = 1;
    % Compute the new candidate xk
    xnew = xk+alpha*pk;
    % Compute the value of f in the candidate new xk 
    fnew = f(xnew);

    % BACKTRACKING WITH ARMIJO CONDITION 
    % Initialize number of backtracking steps
    bt = 0;
    while bt < btmax && fnew > armijo_f(fk, alpha, gradfk, pk) 
        % Update alpha
        alpha = rho * alpha;
        xnew = xk + alpha * pk;
        fnew = f(xnew);
        bt = bt + 1;
    end
    % Update values
    xk = xnew;
    fk = fnew;
    gradfk = gradf(xk);
    norm_gradfk = norm(gradfk);
    
    k = k + 1;
    % Storing results
    xseq(:, k) = xk; 
    btseq(k) = bt ;
    cgiterseq(k) = iterk ; 
end

% Slicing final results up to the final step k
xseq = xseq(:, 1:k);
btseq = btseq(1:k); 
cgiterseq = cgiterseq(1:k);
end