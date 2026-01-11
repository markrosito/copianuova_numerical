function [grad] = grad_exact_brown1(x)
%%Generalization of the Brown function - gradient 
%[space dimension , number of points]
[n, number_of_points] = size(x); 
%Odd terms
term1 = (x-3)./500-ones(n,number_of_points);
expterm = 20.*exp (20.*(x-[x(2:end); zeros(1,number_of_points)]));
sum2 = 2.*sum(x(1:2:end)-3,1);
sum_odd = term1+expterm+sum2;
odd_mapping = zeros(n,1) ;
odd_mapping (1:2:end) = 1;
% Even terms
sum_even = ones(n, number_of_points)-20.*exp(20.*([zeros(1,number_of_points); x(1:end -1)]-x));
even_mapping = zeros(n,1);
even_mapping (2:2:end) = 1; 
% Final gradient
grad = sum_odd.*odd_mapping+sum_even.*even_mapping ;
end