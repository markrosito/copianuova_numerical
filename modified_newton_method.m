function [xk, fk, norm_gradfk, k, xseq, btseq, jseq] = ...
    modified_newton_method(preconditioning, x0, f, gradf, Hessf , kmax, ...
    tolgrad, c1, rho, btmax)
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
% backtracking strategy .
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
% jseq = 1 - by - k vector where elements are the number of iterations needed
% to find a positive definite correction of the Hessian at each step.

% Function handle for Armijo condition
armijo_f = @(fk, alpha, gradfk, pk) fk+c1*alpha*gradfk'*pk;

% INITIALIZATION 
xseq = zeros(length(x0), kmax);

btseq = zeros(1,kmax);
jseq = zeros(1, kmax);
xk = x0; 
fk = f(xk); 
gradfk = gradf(xk);

% Max number of iteration to find Bk
max_j = 1000;
% Define gradient norm for Stopping Criterion 47 norm_gradfk = norm ( gradfk ) ;
k = 0;
norm_gradfk = norm(gradfk);
while k < kmax && norm_gradfk >= tolgrad
    % POSITIVE DEFINITE HESSIAN CHECK / SEARCH
    % Computing the Hessian
    Hessfk = Hessf(xk);
    %disp ("Hessian computed");
    % Definition of the Frobenius norm
    betak = norm(Hessfk, "fro") ;
    diag_elements = diag(Hessfk);
    if all(diag_elements) > eps 
        % All diag elements are strictly positive -> Hessian may be positive definite
        % -> set correction parameter to zero
        zetaj = 0;
    else % The matrix is surely not positive definite
        zetaj = betak/2;
    end 
    Bk = Hessfk + zetaj * eye(size(Hessfk));
    % Inizialitazion flag and counter 
    pos_def_flag = false;
    j = 0;
    while pos_def_flag ~= true && j < max_j
        try
            R = chol(sparse(Bk)); 
            pos_def_flag = true;
            %disp("Positive definite") ;
        catch
            % Bk is not positive definite , zetaj needs to be increased
            zetaj = max(2*zetaj, betak/2) ;
            % Update Bk
            Bk = Hessfk + zetaj * eye(size(Hessfk)); 
            j = j + 1;

        end
    end
    if j == max_j
        disp (" ! !!!! IMPOSSIBLE TO FIND A POS_DEF_MATRIX !!!!") ;
        jseq (k+1) = j;
        jseq = jseq(1);
        return
    end
    % We now have a positive definite matrix . 
    
    % NEWTON METHOD
    % Set alpha = 1 since it is a Newton - based method 
    alpha = 1;
    % Compute descent direction 
    if preconditioning == true
        [pk, ~] = pcg(Bk, -gradfk,[],[], R', R);
    else
        [pk, ~]=pcg(Bk, - gradfk);
    end
    
    % Compute the new candidate xk
    xnew = xk + alpha * pk ;
    % Compute the value of f in the new candidate xk
    fnew = f(xk);
        
    % BACKTRACKING WITH ARMIJO CONDITION 
    % Initialize number of backtracking steps 
    bt = 0;
    while bt < btmax && fnew > armijo_f(fk, alpha, gradfk, pk)
        % Update alpha
        alpha = alpha * rho ;
        xnew = xk + alpha * pk ;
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
    btseq(:, k) = bt ;
    jseq(k) = j ;
end
% Slicing final results up to the final step k 
xseq = xseq(:, 1:k);
btseq = btseq(1:k);
jseq = jseq(1:k);
end