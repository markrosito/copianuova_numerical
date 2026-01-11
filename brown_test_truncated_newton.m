clc;
clear; % Added clear to ensure workspace is clean

%% TEST TRUNCATED NEWTON METHOD
stud_id = [319706, 319707, 332152];
rng(min(stud_id));

% BROWN FUNCTION
f = @(x) brown1(x); 

% GRADIENT AND HESSIAN
gradf = @(x) grad_exact_brown1(x);
Hessf = @(x) findiff_Hess_brown1(gradf, x, 8, 'fixed'); 

% PARAMETERS 
% Newton
tolgrad = 1e-12; 
kmax = 1000;

% Backtracking 
rho = 0.5;
btmax = 30; 
% Since rho = 0.5 and alpha_min = alpha * rho^btmax;
% 0.5^30 = 10^(-9) --> good

% Armijo
c1 = 1e-4;

pcg_maxit = 50;

% Precondtioning
prec = false;
% Function handles for forcing term
fterm_linear = @(k, grad) 0.5;
fterm_suplin = @(k, grad) min(0.5, sqrt(norm(grad))); 
fterm_quadratic = @(k, grad) min(0.5, norm(grad));
fterms = fterm_quadratic;

%% CONFIGURATION
n = 1000;              % Assumed to be even

%% 1. BASE STARTING POINT GENERATION (x_bar)
% Formula for Problem 12:
% x_i = 0  if i is odd
% x_i = -1 if i is even
x_bar = zeros(n, 1);    % Initialize all to 0
x_bar(2:2:end) = -1;    % Overwrite even indices with -1

%% 2. STARTING POINTS MATRIX CREATION
% We create an N x 11 matrix (1 base point + 10 random points)
num_random_starts = 10;
total_points = num_random_starts + 1;

% Pre-allocate the matrix
starting_points_matrix = zeros(n, total_points);

% -- Column 1: The suggested base point --
starting_points_matrix(:, 1) = x_bar;

% -- Columns 2 to 11: Random points within the hypercube --
for col = 2:total_points
    % Generate a random offset in the range [-1, 1]
    random_offset = 2 * rand(n, 1) - 1;
    % The new point is x_bar + offset
    starting_points_matrix(:, col) = x_bar + random_offset;
end

%% APPLICATION OF THE METHOD TO EACH STARTING POINT
for i = 1:total_points
    % CURRENT STARTING POINT 
    x0 = starting_points_matrix(:, i);
    
    fprintf('\n========================================\n');
    fprintf('STARTING POINT %d of %d\n', i, total_points);
    fprintf('========================================\n');
    
    % MODIFIED NEWTON METHOD EXECUTION
    disp("*** RUNNING TRUNCATED NEWTON METHOD... ***") 
    tic
    [ xk_trun, fk_trun, gradfk_norm_trun, k_trun, xseq_trun, btseq_trun, pcgiterseq_trun ] = ...
    truncated_newton_method ( prec , x0 , f , gradf , Hessf , kmax , ...
    tolgrad , c1 , rho , btmax , fterms , pcg_maxit );
    elapsed_time = toc;
    
    % --- CALCULATION OF EXPERIMENTAL CONVERGENCE RATE (p) ---
    p_est = NaN;
    
    % Servono almeno 4 punti salvati per avere 3 errori e calcolare p
    if size(xseq_trun, 2) >= 4
        x_star = xseq_trun(:, end);
        
        % 1. VETTORIZZAZIONE: Calcolo errori senza ciclo for (più veloce)
        % Calcola la norma di ogni colonna rispetto a x_star
        errors = vecnorm(xseq_trun(:, 1:end-1) - x_star, 2, 1);
        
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


    % --- DISPLAY RESULTS ---
    disp("*** MODIFIED NEWTON FINISHED ***"); 
    disp("*** RESULTS SUMMARY ***");
    
    % Use fprintf for controlled formatting
    fprintf(' Elapsed Time        : %.4f seconds\n', elapsed_time);
    fprintf(' Final Function Val  : %e\n', fk_trun);
    fprintf(' Final Gradient Norm : %e\n', gradfk_norm_trun);
    fprintf(' Iterations          : %d (Max: %d)\n', k_trun, kmax);
    
    % Convergence Rate
    if ~isnan(p_est)
        fprintf(' Exp. Conv. Rate (p) : %.4f (Expected ~2.0 for Newton)\n', p_est);
    else
        fprintf(' Exp. Conv. Rate (p) : N/A (Converged too fast or exact 0 error)\n');
    end
    
    % Vector printing handling (truncating for display if too long)
    if n > 10
        fprintf(' Final xk (first 5)  : %s ...\n', mat2str(xk_trun(1:5), 4));
        fprintf(' Final xk (norm)     : %e\n', norm(xk_trun));
    else
        fprintf(' Final xk            : %s\n', mat2str(xk_trun, 4));
    end
    
    % Sequences
    % Note: mat2str is safe inside fprintf %s provided the array isn't massive.
    % If btseq is huge, consider summarizing it.
    fprintf(' Backtracking seq    : %s\n', mat2str(btseq_trun));
    fprintf(' Inner iterations    : %s\n', mat2str(pcgiterseq_trun));
    fprintf('______________________________________________________________')
end