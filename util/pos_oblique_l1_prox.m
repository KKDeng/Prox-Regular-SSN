function [ prox_h] = pos_oblique_l1_prox(x, t,lambda)
% prox_h =  argmin 0.5 |y - x|^2 +  t*lambda * |Y|_1, s.t. Y\in oblique
prox_h = zeros(size(x));
n = size(x,2);
for i=1:n
    w =  abs(x(:,i)) - lambda*t;
    [~,j] = max(w);
    if w(j)<=0
        prox_h(j,i) = sign(x(j,i));
    else
        prox_h(:,i) = max(w,0)/norm(max(w,0)).*sign(x(:,i));
    end
end

end