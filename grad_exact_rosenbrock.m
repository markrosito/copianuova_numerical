function [grad] = grad_exact_rosenbrock(x)
    % Computes the gradient of the Rosenbrock function
    % Input: x is a vector of 2 elements [x1, x2]
    % Output: g is a 2x1 column vector
    
    x1 = x(1);
    x2 = x(2);
    
    % Component 1: 400*x1^3 - 400*x1*x2 + 2*x1 - 2
    g1 = 400*x1^3 - 400*x1*x2 + 2*x1 - 2;
    
    % Component 2: 200*(x2 - x1^2)
    g2 = 200*(x2 - x1^2);
    
    % Return as a column vector
    grad = [g1; g2];
end