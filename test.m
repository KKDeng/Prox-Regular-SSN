%% tesrt
function test
x = randn(1000,1);
u = randn(1000,1);

f1 = prox(x);
for t = [1e-2, 1e-4, 1e-6, 1e-8]
    f2 = prox(x+t*u);
    err1 = (f2 - f1)/t;
    err2 = prox_jac(x,u);
    fprintf('errs are %.2e, %.2e, %.2e\n', norm(err1), norm(err2), norm(err1 - err2));
end

11


    function y = prox(x)
        y = x/norm(x,2);
    end
    
    function y = prox_jac(x,u)
        
        nrmx = norm(x,2);
        y = u/nrmx - x'*u*x/(nrmx^3);
    end

end