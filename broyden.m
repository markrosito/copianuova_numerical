function f = broyden(x)
%Broyden tridiagonal function
%[space dimension , number of points]
[n, number_of_points] = size(x);
%Compute x_k -1, x_k+1
xkminus1 = [zeros(1,number_of_points); x(1:end -1)];
xkplus1 = [x(2:end); zeros(1,number_of_points)];
% Compute internal term 
internal_term = (ones(n, number_of_points)*3-2.*x).*x-xkminus1-2.*xkplus1+ones(n,number_of_points);
internal_term = internal_term .^2;
% Compute final value 
f = 0.5*sum(internal_term, 1) ;
end