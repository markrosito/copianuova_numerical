function f = brown1(x)
%Generalization of the Brown function
%Compute first sum
term1 = ((x(1:2:end)-3).^2)./1000-x(1:2:end)+x(2:2:end); 
expterm = exp(20.*(x(1:2:end)-x(2:2:end)));
sum1 = sum(term1+expterm, 1);

%Compute second sum
term2 = (x(1:2:end)-3); 
sum2 = (sum(term2,1)).^2;

% Compute final value
f = sum1 + sum2 ; 
end