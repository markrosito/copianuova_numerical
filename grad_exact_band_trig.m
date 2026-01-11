function [grad] = grad_exact_band_trig(x)
%Banded trigonometric problem
%[space dimension , number of points]
[n, number_of_points] = size(x); 
%Array of indices from 1 to n
indices = (1:n)';
% Gradient
grad = -(indices-1).*cos(x)+indices.*sin (x)+ [indices(1:end-1)+1;...
    zeros(number_of_points,1)].*cos(x);
end