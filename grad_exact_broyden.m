function [grad] = grad_exact_broyden(x) 
%Broyden tridiagonal function - gradient 34 
x1 = x(1,:);
x2 = x(2,:);
x3 = x(3,:);
x4 = x(4,:);
xn = x(end ,:);

xnminus1 = x(end-1,:);
xnminus2 = x(end-2,:) ; 
xnminus3 = x(end-3,:) ; 

d_dx1 =((3-2*x1).*x1-2*x2+1).*(3-4*x1)-((3-2*x2).*x2-x1-2*x3+1);
d_dx2 =((3-2*x1).*x1-2*x2+1).*(-2)+((3-2*x2).*x2-x1-2*x3+1).*(3-4*x2)-((3-2*x3).*x3-x2-2*x4+1);

d_dxnminus1 = ((3-2*xnminus2).*xnminus2-xnminus3-2*xnminus1+1).*(-2)...
    +((3-2*xnminus1).*xnminus1-xnminus2-2*xn+1).*(3-4*xnminus1)-((3-2*xn).*xn-xnminus1+1);
d_dxn = ((3-2*xnminus1).*xnminus1-xnminus2-2*xn+1).*(-2)+((3-2*xn).*xn-xnminus1+1).*(3-4*xn);

d_dxi = ((3-2*x(2:end-3,:)).*x(2:end-3,:)-x(1:end-4,:)-2*x(3:end-2,:)+1).*(-2)...
    +((3-2*x(3:end-2,:)).*x(3:end-2,:)-x(2:end-3,:)-2*x(4:end-1,:)+1).*(3-4*x(3:end-2,:))...
    -((3-2*x(4:end-1,:)).*x(4:end-1,:)-x(3:end-2,:)-2*x(5:end,:)+1);

grad = [d_dx1; d_dx2; d_dxi; d_dxnminus1; d_dxn ];
end