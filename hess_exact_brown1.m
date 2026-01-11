function [H] = hess_exact_brown1(x)
    %% Generalization of the Brown function 1 - Exact Hessian
    % Input: 
    %   x: column vector (n x 1)
    % Output: 
    %   H: Hessian matrix (n x n)

    [n, ~] = size(x);

    % Initialize Hessian with zeros
    H = zeros(n, n);

    % Define indices for Odd and Even components
    odd_idx = 1:2:n;
    even_idx = 2:2:n;

    %% Diagonal Blocks
    % Calculate the common exponential term for the second derivatives
    exp_term = 400 .* exp(20 .* (x(odd_idx) - x(even_idx)));
    
    % Elements (Even, Even):
    % Contribution comes only from the exponential term
    lin_idx_even_even = sub2ind([n, n], even_idx, even_idx);
    H(lin_idx_even_even) = exp_term;

    % Elements (Odd, Odd) - Local contribution:
    % Exponential term + second derivative of (x-3)^2/1000 which is 0.002
    lin_idx_odd_odd = sub2ind([n, n], odd_idx, odd_idx);
    H(lin_idx_odd_odd) = exp_term + 0.002;

    % Elements (Odd, Even) and (Even, Odd) - Mixed local contribution:
    % Derivative of exp(...) wrt x_odd is (+), wrt x_even is (-).
    % Result is -400 * exp(...)
    lin_idx_odd_even = sub2ind([n, n], odd_idx, even_idx);
    lin_idx_even_odd = sub2ind([n, n], even_idx, odd_idx);
    
    H(lin_idx_odd_even) = -exp_term;
    H(lin_idx_even_odd) = -exp_term; % Symmetric

    % --- 2. GLOBAL PART (Odd-Odd Interaction) ---
    % The term (sum(x_odd - 3))^2 generates a second derivative equal to 2
    % for ANY pair of odd indices (j, k).
    % We add +2 to the submatrix corresponding to all odd indices.
    
    H(odd_idx, odd_idx) = H(odd_idx, odd_idx) + 2;

end
