function [H] = hess_exact_broyden(x)
% HESS_EXACT_BROYDEN
% Computes the Exact Hessian matrix for the Broyden Tridiagonal Function (Problem 31).
%
% STRUCTURE:
% The Hessian is Pentadiagonal (Bandwidth = 2).
% Non-zero diagonals are at offsets: -2, -1, 0, +1, +2.
%
% OUTPUT:
%   H : Sparse Pentadiagonal Matrix (n x n)

    n = length(x);
    
    % Helper vectors for shifted x (handling boundaries with zeros)
    x_minus_1 = [0; x(1:end-1)];        % x_{k-1}
    x_plus_1  = [x(2:end); 0];          % x_{k+1}
    
    % Calculate the inner function f_k(x)
    % f_k = (3 - 2*x_k)*x_k - x_{k-1} - 2*x_{k+1} + 1
    fk = (3 - 2*x).*x - x_minus_1 - 2*x_plus_1 + 1;
    
    % --- 1. MAIN DIAGONAL (Offset 0) ---
    % Formula: (3 - 4*x_k)^2 - 4*f_k + 5
    diag_main = (3 - 4*x).^2 - 4*fk + 5;
    
    % --- 2. FIRST OFF-DIAGONAL (Offset +1: interaction k, k+1) ---
    % Formula derived from mixed derivatives: 4*x_{k+1} + 8*x_k - 9
    % We compute the vector for the super-diagonal.
    % Note: spdiags requires columns of length n. We pad accordingly.
    
    % Calculation for position (k, k+1)
    diag_super1_vals = 4*x_plus_1 + 8*x - 9;
    
    % Since this diagonal corresponds to k vs k+1, the last element is invalid/zero
    % but spdiags handles alignment.
    
    % --- 3. SECOND OFF-DIAGONAL (Offset +2: interaction k, k+2) ---
    % Formula: Constant value 2
    diag_super2_vals = 2 * ones(n, 1);
    
    % --- ASSEMBLE SPARSE MATRIX ---
    % spdiags takes a matrix B where columns are the diagonals, 
    % and a vector d specifying the offsets.
    
    % Prepare columns (B matrix).
    % MATLAB's spdiags fills diagonals by taking elements from the columns.
    % For symmetric matrices, we can define the lower diagonals as equal to upper ones.
    
    % Column for offset -2 (Sub-diagonal 2)
    c_sub2 = diag_super2_vals; 
    % Column for offset -1 (Sub-diagonal 1)
    % We shift data to align with spdiags requirements for lower diagonals
    c_sub1 = [0; diag_super1_vals(1:end-1)]; 
    % Column for offset 0
    c_main = diag_main;
    % Column for offset +1
    c_sup1 = diag_super1_vals;
    % Column for offset +2
    c_sup2 = diag_super2_vals;
    
    B = [c_sub2, c_sub1, c_main, c_sup1, c_sup2];
    d = [-2, -1, 0, 1, 2];
    
    H = spdiags(B, d, n, n);

end