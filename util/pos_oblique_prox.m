function [ prox_h] = pos_oblique_prox(x, t,lambda)
% prox_h =  argmin 0.5 |y - x|^2 +  t*lambda * |Y|_1, s.t. Y\in oblique
prox_h = zeros(size(x));
n = size(x,2);
for i=1:n
    w = lambda*t - abs(x(:,i));
    flag = min(w) >= 0;
    negw = min(w,0);
    if flag
        [~,j] = min(w);
        prox_h(j,i) = sgn(x(j,i));
        fprintf('non-singleton\n')
    else
        prox_h(:,i) = -negw/norm(negw).*(sgn(x(:,i)));
    end
    
%     prox_h(:,i) = min(0, x(:,i) + t * lambda) + max(0, x(:,i) - t * lambda);
end


%     W = lambda*t - abs(X);
%     [minW,idx] = min(W);
%     flag = minW>=0;
%     negW = min(W,0);
%     prox_h = -negW./sqrt(sum(negW.*negW)).*sgn(X);
    
    function y = sgn(x)
        y = x;
        y(x >=0) = 1;
        y(x<0) = -1;
    end
end