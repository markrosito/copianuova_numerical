function f = band_trig(x)
%Banded trigonometric problem
%[space dimension , number of points]
[n, number_of_points] = size(x);

%Array of indices from 1 to n 
indices = (1:n)';
% Compute the terms for the entire array 
terms = indices.*(ones(n, number_of_points)-cos(x)...
    +[sin(zeros(1, number_of_points)); sin(x(1:end-1, :))] ...
    -[sin(x(2:end, :)); sin(zeros(1, number_of_points))]);
% Compute final value
f = sum(terms, 1) ;
end