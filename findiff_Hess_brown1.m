function [H] = findiff_Hess_brown1(gradf, x, k, type)
% FINDIFF_HESS_BROWN1
% Computes the Hessian of the Generalized Brown Function (Problem 12)
% exploiting the function structure (2 gradient calls).
%
% INPUTS:
%   gradf : Gradient function handle
%   x     : Current point (n x 1)
%   k     : Exponent for h calculation (from assignment: 2, 4, 6, 8, 10, 12)
%   type  : String 'fixed' (fixed step) or 'variable' (variable step)
%
% OUTPUT:
%   H     : Hessian Matrix (n x n)

    n = length(x);
    H = zeros(n, n); 
    
    % --- COMPUTATION OF h (Increment) ---
    % According to the assignment:
    % Case 'fixed': h = 10^-k
    % Case 'variable': h_i = 10^-k * |x_i|
    
    if strcmp(type, 'fixed')
        % h scalar (or constant vector)
        h = 10^(-k) * ones(n, 1);
    else
        % h variable vector
        % We add eps to avoid division by zero if x_i is zero
        h = 10^(-k) * max(abs(x), eps);
    end
    
    % Indices
    odd_idx = 1:2:n;      
    even_idx = 2:2:n;     
    
    % Baseline gradient
    g0 = gradf(x);
    
    % --- STEP 1: EVEN Columns Perturbation ---
    % Even variables interact only locally.
    p_even = zeros(n, 1);
    p_even(even_idx) = h(even_idx); % Vector perturbation
    
    g_even = gradf(x + p_even);    
    
    % Finite difference (note the use of ./ for element-wise division)
    diff_even = (g_even - g0) ./ h;
    
    % Fill matrix columns corresponding to even indices
    % H(even, even) -> Diagonal
    H(sub2ind([n,n], even_idx, even_idx)) = diff_even(even_idx);
    % H(odd, even) -> Local mixed terms
    H(sub2ind([n,n], odd_idx, even_idx)) = diff_even(odd_idx);
    
    
    % --- STEP 2: ODD Columns Perturbation ---
    % Odd variables influence both local terms and the global sum.
    p_odd = zeros(n, 1);
    p_odd(odd_idx) = h(odd_idx);               
    
    g_odd = gradf(x + p_odd);     
    
    % Vector finite difference
    diff_odd = (g_odd - g0) ./ h;
    
    % Fill the mixed terms (even, odd) - Local interaction
    H(sub2ind([n,n], even_idx, odd_idx)) = diff_odd(even_idx);
    
    % Fill the (odd, odd) block - Global Interaction (Dense)
    % We know analytically that the global term contributes +2 everywhere.
    H(odd_idx, odd_idx) = 2;
    
    % Correction of diagonal elements in the odd block.
    % diff_odd(i) contains: H_local(i,i) + Sum(H_global(i, j) * h(j)) / h(i)
    % Where H_global(i, j) is always 2 for odd indices.
    % Thus, the excess term is: (2 * sum(h_odd)) / h(i).
    % We must subtract this term and add the +2 of the correct diagonal.
    
    sum_h_odd = sum(h(odd_idx));
    
    % Generalized formula for variable step:
    % (Note: if h is constant, this formula reduces to the previous one)
    correction_term = (2 * sum_h_odd) ./ h(odd_idx);
    
    % The true diagonal is diff_odd minus the weighted sum contribution, plus the local 2
    % H_ii = diff_odd(i) - correction_term(i) + 2
    local_diag_values = diff_odd(odd_idx) - correction_term + 2;
    
    % Assign the correct values to the diagonal
    H(sub2ind([n,n], odd_idx, odd_idx)) = local_diag_values;

end