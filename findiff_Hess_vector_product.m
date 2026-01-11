function [Hv] = findiff_Hess_vector_product(gradf, x, v, h)
% HESSIAN_VECTOR_PRODUCT_FD
% Computes the product of the Hessian matrix H(x) with a vector v
% using Finite Differences, WITHOUT explicitly building the matrix.
%
% METHOD:
% Approximates the directional derivative of the gradient:
% H(x) * v approx (gradf(x + h*v) - gradf(x)) / h
%
% COMPLEXITY:
% Memory: O(n) (Vector storage only)
% Time:   1 extra gradient evaluation per call.
% This allows the code to run efficiently on large scale problems (e.g. n=10^5).
%
% INPUTS:
%   gradf : Function handle for the gradient
%   x     : Current point (n x 1)
%   v     : Direction vector (n x 1)
%   h     : Finite difference step size
%
% OUTPUT:
%   Hv    : Resulting vector H*v (n x 1)

    % 1. Compute baseline gradient (often cached in optimized solvers)
    gx = gradf(x);

    % 2. Safety check for zero vector
    norm_v = norm(v);
    if norm_v < eps
        Hv = zeros(size(x));
        return;
    end
    
    % 3. Perturb the point along direction v
    x_perturbed = x + h * v;

    % 4. Compute gradient at the perturbed point
    g_perturbed = gradf(x_perturbed);

    % 5. Compute Finite Difference approximation
    Hv = (g_perturbed - gx) / h;

end