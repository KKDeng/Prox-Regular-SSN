function [g] = obliqueLSR_hess(x,u,data,A,b)
% g = Hess f(x)[u] = 2 [ A'(A(x.*x)-b).*u   + A'(A(u.*x+x.*u)).*x  ]

if isfield(data,'AtAxb')
    AtAxb = data.AtAxb;
else
    AtAxb = A'*(A*(x.*x) - b);
end



Aux = A*(u.*x + x.*u);

g = 2*(AtAxb.*u + (A'*Aux).*x);


end