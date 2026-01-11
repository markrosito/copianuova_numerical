clc;
%TEST MODIFIED NEWTON METHOD
%FUNCTION
f = @(x) rosenbrock(x) ; 
%GRADIENT AND HESSIAN
gradf = @(x) grad_exact_rosenbrock(x);
Hessf = @( x ) hess_exact_rosenbrock(x) ;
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
% Precondtioning
prec = true ;

% MODIFIED NEWTON METHOD
disp ("*** MODIFIED NEWTON METHOD ***") 
tic
[xk, fk, gradfk_norm, k, xseq, btseq, jseq ]=...
    modified_newton_method ( prec ,x0 , f , gradf , Hessf , kmax , ...
    tolgrad , c1 , rho , btmax ) ;
elapsed_time = toc;

 % --- CALCULATION OF EXPERIMENTAL CONVERGENCE RATE (p) ---
    p_est = NaN;
    
    % Servono almeno 4 punti salvati per avere 3 errori e calcolare p
    if size(xseq, 2) >= 4
        x_star = xseq(:, end);
        
        % 1. VETTORIZZAZIONE: Calcolo errori senza ciclo for (più veloce)
        % Calcola la norma di ogni colonna rispetto a x_star
        errors = vecnorm(xseq(:, 1:end-1) - x_star, 2, 1);
        
        % 2. FILTRO: Rimuoviamo errori troppo vicini allo zero macchina
        errors = errors(errors > 1e-10);
        
        if length(errors) >= 3
            % 3. CALCOLO VETTORIALE DI TUTTI I p
            % Numeratori: log(e_{k+1} / e_k)
            nums = log(errors(3:end) ./ errors(2:end-1));
            % Denominatori: log(e_k / e_{k-1})
            dens = log(errors(2:end-1) ./ errors(1:end-2));
            
            p_values = nums ./ dens;
            
            % 4. MEDIA (ROBUSTEZZA): Prendiamo la media degli ultimi valori validi
            % Questo evita che un singolo "singhiozzo" finale rovini il dato
            if ~isempty(p_values)
                % Usa gli ultimi 3 valori disponibili (o meno se non ce ne sono)
                idx_start = max(1, length(p_values)-2); 
                p_est = mean(p_values(idx_start:end));
            end
        end
    end

disp("*** MODIFIED NEWTON FINISHED ***"); 
disp("*** RESULTS SUMMARY ***");

% Use fprintf for controlled formatting
fprintf(' Elapsed Time        : %.4f seconds\n', elapsed_time);
fprintf(' Final Function Val  : %e\n', fk);
fprintf(' Final Gradient Norm : %e\n', gradfk_norm);
fprintf(' Iterations          : %d (Max: %d)\n', k, kmax);

% Convergence Rate
if ~isnan(p_est)
    fprintf(' Exp. Conv. Rate (p) : %.4f (Expected ~2.0 for Newton)\n', p_est);
else
    fprintf(' Exp. Conv. Rate (p) : N/A (Converged too fast or exact 0 error)\n');
end

% Vector printing handling (truncating for display if too long)
if length(xk) > 10
    fprintf(' Final xk (first 5)  : %s ...\n', mat2str(xk(1:5), 4));
    fprintf(' Final xk (norm)     : %e\n', norm(xk));
else
    fprintf(' Final xk            : %s\n', mat2str(xk, 4));
end

% Sequences
% Note: mat2str is safe inside fprintf %s provided the array isn't massive.
% If btseq is huge, consider summarizing it.
fprintf(' Backtracking seq    : %s\n', mat2str(btseq));
fprintf(' Pos. Def. seq       : %s\n', mat2str(jseq));
fprintf('______________________________________________________________')