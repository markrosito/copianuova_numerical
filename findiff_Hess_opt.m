function [Hessfx] = findiff_Hess_opt(gradf, x, h)
%Modified Finite Differences to compute the Hessian avoiding the 4 
%nested loop - far more efficient

%INPUTS
% gradf = function handle that describes the gradient of f;
% x = n-dimensional column vector;
% h = the finite difference step.
%
% OUTPUTS
% Hessfx = n - by - n matrix corresponding to the approximation of the Hessian
% of f in x .

% INITIALIZATION
n = length(x) ;
Hessfx = zeros(n); 
gradfx0 = gradf(x);
for j = 1:n 
    ej = zeros(n,1) ; 
    ej (j,:) = 1;
    Hessfx (:,j) = (gradf(x+h*ej)-gradfx0)/h; 
end