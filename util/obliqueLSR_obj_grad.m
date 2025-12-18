function [f,g] = obliqueLSR_obj_grad(x,A,b)
% f(x) = 0.5*\| A(x.x) - b  \|_2^2
% g(x) = 2*(A'(A(x.x) - b ).*x)
% g = grad f(x), f = f(x)
Axb = A*x.^2 - b; 

g = 2*(A'*Axb).*x;
f = 0.5*norm(Axb)^2;

end