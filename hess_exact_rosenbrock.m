function [H] = hess_exact_rosenbrock(x)
    % Computes the Hessian matrix of the Rosenbrock function
    % Input: x is a vector of 2 elements [x1, x2]
    % Output: H is a 2x2 matrix
    
    x1 = x(1);
    x2 = x(2);
    
    % Matrix elements based on the formula
    h11 = 1200*x1^2 - 400*x2 + 2;
    h12 = -400*x1;
    h21 = -400*x1;
    h22 = 200;
    
    H = [h11, h12;
         h21, h22];
end