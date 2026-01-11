function [H] = findiff_Hess_band_trig(gradf, x, k, type)
% FINDIFF_HESS_BAND_TRIG
% Computes the Hessian matrix for the Banded Trigonometric Problem (Problem 16).
%
% STRUCTURE:
% The Hessian is purely DIAGONAL. 
% Therefore, we only need 1 extra gradient evaluation to compute the whole matrix.
%
% INPUTS:
%   gradf : Function handle for the gradient
%   x     : Current point (n x 1)
%   k     : Exponent for h calculation (from assignment: 2, 4, 6, 8, 10, 12)
%   type  : String 'fixed' (fixed step) or 'variable' (variable step)
%
% OUTPUT:
%   H     : Sparse Diagonal Hessian Matrix (n x n)
    
    n = length(x);
    
    % --- COMPUTATION OF h (Increment) ---
    % Case 'fixed': h = 10^-k
    % Case 'variable': h_i = 10^-k * |x_i|
    
    if strcmp(type, 'fixed')
        h = 10^(-k) * ones(n, 1);
    else
        % h variable vector
        h = 10^(-k) * max(abs(x), eps);
    end
    
    % 1. Baseline gradient
    g0 = gradf(x);
    
    % 2. Single Perturbation
    % Since the matrix is diagonal, columns do not interfere with each other.
    % We perturb all variables simultaneously.
    p = h;  % h is already a vector
    
    % 3. Finite Difference Calculation (element-wise division)
    g_perturbed = gradf(x + p);
    diff_val = (g_perturbed - g0) ./ h;
    
    % 4. Build Sparse Diagonal Matrix
    % spdiags creates a sparse matrix using 'diff_val' as the main diagonal (0)
    H = spdiags(diff_val, 0, n, n);
end