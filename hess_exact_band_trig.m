function [H] = hess_exact_band_trig(x)
    % Exact Hessian for the Banded Trigonometric Problem
    % The Hessian matrix for this problem is DIAGONAL.
    % 
    % INPUT:
    %   x: n x 1 vector representing the current point
    % OUTPUT:
    %   H: n x n sparse diagonal matrix
    
    [n, number_of_points] = size(x);
    
    % Ensure x is processed as a single column vector
    % (Standard solvers typically evaluate one point at a time)
    if number_of_points > 1
        x = x(:, 1); 
    end
    
    % Create vector of indices [1; 2; ...; n]
    indices = (1:n)';
    
    % Reconstruct the "shifted" index vector used in the gradient
    % It corresponds to (i+1) for the first n-1 elements, and 0 for the last one.
    shifted_indices = [indices(1:end-1)+1; 0];
    
    % --- COMPUTE DIAGONAL ELEMENTS ---
    % We derive the diagonal terms by differentiating the gradient formula w.r.t x_i.
    % Gradient term: -(i-1)*cos(x) + i*sin(x) + shift*cos(x)
    % Derivative:    +(i-1)*sin(x) + i*cos(x) - shift*sin(x)
    
    diag_values = (indices - 1) .* sin(x) + ...
                  indices .* cos(x) - ...
                  shifted_indices .* sin(x);
    
    % --- BUILD SPARSE MATRIX ---
    % Use spdiags to create a sparse n x n matrix with 'diag_values' on the main diagonal
    H = spdiags(diag_values, 0, n, n);
end