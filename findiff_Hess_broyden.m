function [H] = findiff_Hess_broyden(gradf, x, k, type)
% FINDIFF_HESS_BROYDEN
% Computes the Hessian matrix for the Broyden Tridiagonal Function (Problem 31).
%
% STRUCTURE:
% The Hessian is PENTADIAGONAL (Bandwidth = 2).
% It uses "Coloring" with stride 5 (5 extra gradient evaluations).
%
% INPUTS:
%   gradf : Function handle for the gradient
%   x     : Current point (n x 1)
%   k     : Exponent for h calculation
%   type  : 'fixed' or 'variable'
%
% OUTPUT:
%   H     : Sparse Hessian Matrix (n x n)

    n = length(x);
    
    % --- COMPUTATION OF h (Increment) ---
    if strcmp(type, 'fixed')
        % h scalar (or constant vector)
        h = 10^(-k) * ones(n, 1);
    else
        % h variable vector
        % We add eps to avoid division by zero
        h = 10^(-k) * max(abs(x), eps);
    end
    
    % Accumulators for sparse matrix construction (Triplet format)
    rows_list = [];
    cols_list = [];
    vals_list = [];
    
    % Baseline gradient
    g0 = gradf(x);
    
    % Coloring Loop (Stride 5)
    for k_group = 1:5
        % Select indices for this group: k, k+5, k+10...
        indices = k_group:5:n;
        
        if isempty(indices)
            continue;
        end
        
        % Create perturbation vector
        p = zeros(n, 1);
        % Use the specific h values for the chosen indices
        p(indices) = h(indices);
        
        % Gradient evaluation
        g_perturbed = gradf(x + p);
        
        % Raw difference (without division yet)
        delta_g = g_perturbed - g0;
        
        % Extract relevant elements
        for j = indices
            % Define row range with boundary checks
            r_start = max(1, j - 2);
            r_end = min(n, j + 2);
            
            % Indices for the current column
            r_indices = (r_start:r_end)';
            
            % Values extracted from the difference vector
            % CRITICAL: Divide by h(j), which is the step used for variable x_j
            values = delta_g(r_indices) / h(j);
            
            % Append to lists
            rows_list = [rows_list; r_indices];
            cols_list = [cols_list; j * ones(length(r_indices), 1)];
            vals_list = [vals_list; values];
        end
    end
    
    % Construct the final sparse matrix
    H = sparse(rows_list, cols_list, vals_list, n, n);

end