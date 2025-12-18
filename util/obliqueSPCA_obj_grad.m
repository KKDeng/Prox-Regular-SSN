function [f,g] = obliqueSPCA_obj_grad(X,A,D)
% f(x) = 0.5*\| X'A'AX - D  \|_F^2
% g(x) = 2A'AX(X'A'AX - D)
% g = grad f(x), f = f(x)
% if isfield(data,'AX')
%     AX = data.AX;
% else
%     AX = A*X;
% end
% 
% if isfield(data,'AXD')
%     AXD = data.AXD;
% else
%     AXD = AX'*AX - diag(D);
% end


AX = A*X; 
AXD = AX'*AX - diag(D);
 

g = 4*A'*(AX*AXD);
f = 1*norm(AXD,'fro')^2;

end