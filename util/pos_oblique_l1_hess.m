function [ prox_U] = pos_oblique_l1_hess(X, U, t, lambda)
% prox_U =  D(X)[U], D(X) \in \partial prox_th(x), h(x) = lambda |x|_1,
% s.t. x\in OB
prox_U = zeros(size(X)); 

for i = 1:size(X,2)
    w =   abs(X(:,i)) - lambda*t;
    plusw = max(w,0);
    signw = (w>0);
    %negU = U(:,i).*max(sign(-w),0);
    if plusw ~= 0
    prox_U(:,i) = U(:,i).*signw/norm(plusw) - (U(:,i)'*plusw * plusw).*signw/norm(plusw)^3;
    else
        prox_U(:,i) = 0;
    end
end


end