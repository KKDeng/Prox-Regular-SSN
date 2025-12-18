function [ prox_U] = pos_oblique_neg_hess(X, U, t, lambda)
% prox_U =  D(X)[U], D(X) \in \partial prox_th(x), h(x) = lambda |x|_1,
% s.t. x\in OB
% prox_U = zeros(size(X)); 
% 
% for i = 1:size(X,2)
%     x_plus = max(X(:,i),0);
%     prox_U(:,i) = U(:,i).*(X(:,i)>0)/norm(x_plus) - (x_plus*x_plus'*U(:,i)).*(X(:,i)>0)/norm(x_plus)^3;
% end

X_plus = max(X,0);  
nrmX = sqrt(sum(X_plus.*X_plus));
prox_U = (U.*(X>0))./nrmX - (sum(X_plus.*U).*X_plus).*(X>0)./(nrmX.^3);


end