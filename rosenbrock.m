function f = rosenbrock(x)
    % Computes the value of the Rosenbrock function (n=2)
    % Input: x is a vector of 2 elements [x1, x2]
    
    x1 = x(1);
    x2 = x(2);
    
    % Formula: f = 100*(x2 - x1^2)^2 + (1 - x1)^2
    f = 100 * (x2 - x1^2)^2 + (1 - x1)^2;
end