function [ ret] = bec_oblique_hess(X, U, t, lambda)
% prox_U =  D(X)[U], D(X) \in \partial prox_th(x), h(x) = lambda |x|_1,
% s.t. x\in OB
% prox_U = zeros(size(X)); 
% 
% for i = 1:size(X,2)
%     x_plus = max(X(:,i),0);
%     prox_U(:,i) = U(:,i).*(X(:,i)>0)/norm(x_plus) - (x_plus*x_plus'*U(:,i)).*(X(:,i)>0)/norm(x_plus)^3;
% end
nrmX = norm(X);
prox_U = U/nrmX - (iprod(X,U)*X)/(nrmX.^3);


ret = prox_U;


end


function re = iprod(x,y)

re = real(sum(((x)).*y));

end