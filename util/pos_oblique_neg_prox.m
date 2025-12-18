function [ prox_h] = pos_oblique_neg_prox(x, t,lambda)
% prox_h =  argmin 0.5 |y - x|^2 +  t*lambda * |Y|_1, s.t. Y\in oblique
prox_h = zeros(size(x));
n = size(x,2);
for i=1:n
    if max(x(:,i)) <=0
        [~,j] = min(x(:,i));
        prox_h(j,i) = 1;
    else
        prox_h(:,i) = max(x(:,i),0)/norm(max(x(:,i),0));
    end

end