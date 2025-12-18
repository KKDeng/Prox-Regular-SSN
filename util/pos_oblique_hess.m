function [ prox_U] = pos_oblique_hess(X, U, t, lambda)
% prox_U =  D(X)[U], D(X) \in \partial prox_th(x), h(x) = lambda |x|_1,
% s.t. x\in OB
%prox_U = zeros(size(X)); 
 
% for i = 1:size(X,2)
%     w = lambda*t - abs(X(:,i));
%     negw = min(w,0);
%     flag = sum(negw) < 0;
%     w2 = -negw.*sgn(X(:,i));
%     negU = U(:,i).*(w <= 0);
%     nrmw = norm(w2);
%     if flag
%         prox_U(:,i) = negU/nrmw - (negU'*w2 * w2)/(nrmw^3);
%     else
%         prox_U(:,i) = 0;
%     end  
% %     z = abs(X(:,i))-lambda*t;
% %     prox_U(:,i) = U(:,i).*(z>0); 
% end
% prox_U = prox_U/t;
    

    W = lambda*t - abs(X);
    negW = min(W,0);
    flag = sum(negW) >= 0;
    W2 = -negW.*sign(X);
    negU = U.*(W <= 0);
    nrmW = sqrt(sum(W2.*W2));
    prox_U = negU./nrmW -   sum(negU.*W2).*W2./(nrmW.^3); 
    prox_U(:,flag) = 0;
    

    function y = sgn(x)
        y = x;
        y(x >=0) = 1;
        y(x<0) = -1;
    end

end 