function [g] = obliqueSPCA_hess(X,U,data,A,D)
% g = Hess f(x)[u] = 2[A'AU(X'A'AX - D) + A'AX(U'A'AX + X'A'AU)

if isfield(data,'AX')
    AX = data.AX;
else
    AX = A*X;
end

if isfield(data,'AXD')
    AXD = data.AXD;
else
    AXD = AX'*AX - diag(D);
end

AU = A*U;  AUAX = AU'*AX;

g = 4* (A'* ( AU * AXD + AX * (AUAX + AUAX') ));


end