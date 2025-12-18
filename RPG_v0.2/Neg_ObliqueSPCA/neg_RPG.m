
function [xopt, iter, time, fv, nD, sparsity, avar, fs] = neg_RPG(Xinitial, A, Dsq, lambda, L, tol, maxiter)
% Min_{X \in Ob} \| X^T A^T A X - D^2\|_F^2 + lambda \|X\|_1

    fhandle = @(x)f(x, A, Dsq, lambda);
    gfhandle = @(x)gf(x, A, Dsq, lambda);
    
    [xopt, iter, time, fv, nD, fs] = MPGWH_solver(fhandle, gfhandle, Xinitial, A, Dsq, lambda, L, tol, maxiter);
    
    sparsity = sum(sum(xopt.main == 0)) / prod(size(xopt.main));

    % adjusted variance
    [Q, R] = qr(A * xopt.main, 0);
    avar = trace(R * R);
end

function [output, iter, time, fv, err, fs] = MPGWH_solver(fhandle, gfhandle, x0, A, Dsq, lambda, L, tol, maxiter)
    x1 = x0;
    iter = 0;
    err = inf;
    maxbtiter = 10;
    L0 = L;
    [fv1, x1] = fhandle(x1);
    Rgf1 = gfhandle(x1);
    fs(iter + 1) = fv1;
    fprintf('iter:%d, f:%e\n', iter, fv1);
    totalbt = 0;
    tic;
    while(iter < maxiter && err > tol)
        x2.main = proximalmap4(x1.main, Rgf1 / L, lambda / L);
        etax1 = Rinv(x1, x2);
        
        [fv2, x2] = fhandle(x2);
        
        alpha = 1;
        btiter = 0;
        while(fv2 - fv1 > - 0.0001 *  alpha * norm(etax1, 'fro')^2 && btiter < maxbtiter)
            alpha = alpha * 0.5;
            x2 = R(x1, alpha * etax1);
            [fv2, x2] = fhandle(x2);
            btiter = btiter + 1;
            totalbt = totalbt + 1;
        end
        if(btiter == maxbtiter)
%             fprintf('warning: line search reaches max number of iterations!\n');
        end
        Rgf2 = gfhandle(x2);
        
        iter = iter + 1;
        fs(iter + 1) = fv2;
        err = norm((x2.main - x1.main) * L, 'fro')^2;
        if(mod(iter, 500) == 0)
            fprintf('iter:%d, f:%e, err:%e, btiter:%d\n', iter, fv2, err, btiter);
        end
        x1 = x2;
        Rgf1 = Rgf2;
        fv1 = fv2;
%         if(btiter == 0)
%             L = L/1.01;
%         else
%             L = min(L0,L * 1.01);
%         end
    end
    fprintf('iter:%d, f:%e, err:%e, totalbt:%d\n', iter, fv2, err, totalbt);
    output = x1;
    fv = fv1;
    time = toc;
end

function output = Rinv(x, y)
    output = zeros(size(x.main));
    for i = 1 : size(output, 2)
        tmp = x.main(:, i)' * y.main(:, i);
        output(:, i) = (y.main(:, i) - x.main(:, i) * tmp) * acos(tmp) / sqrt(1 - tmp * tmp);
    end
end

function output = R(x, eta)
    output.main = zeros(size(eta));
    for i = 1 : size(output.main, 2)
        tmp = norm(eta(:, i));
        if(abs(tmp) < eps)
            output.main(:, i) = x.main(:, i) * cos(tmp) + eta(:, i);
        else
            output.main(:, i) = x.main(:, i) * cos(tmp) + eta(:, i) / tmp * sin(tmp);
        end
        output.main(:, i) = output.main(:, i) / norm(output.main(:, i));
    end
end

function [output, x] = f(x, A, Dsq, lambda)
    X = x.main;
    x.AX = A * X;
    x.XtAtAXmDsq = (x.AX' * x.AX - diag(Dsq));
    output =  norm(x.XtAtAXmDsq , 'fro')^2;
end

function output = gf(x, A, Dsq, lambda)
    X = x.main;
    Egf = 4 * A' * (x.AX * x.XtAtAXmDsq);
    output = Egf - X * diag(diag(X' * Egf));
end

% for Oblique manifold
function [output, aveiter] = proximalmap4(Y, etaY, lambda)
    output = zeros(size(Y));
    alliter = 0;
    for i = 1 : size(Y, 2)
        [output(:, i), iter] = proximalmap3(Y(:, i), etaY(:, i), lambda);
        alliter = alliter + iter;
    end
    aveiter = alliter / size(Y, 2);
end

% for sphere
%min_{x \in S^n} \|x\|_1 + \|Log_y(x) + etay\|^2 / 2 / lambda = \|x\|_1 + \| acos(x'y) * (I-y y')x / (sqrt(1 - (x'y)^2)) + etay \|_F^2 / 2 / lambda
function [output, iter] = proximalmap3(y, etay, lambda)
    err = inf;
    x = (y - etay) / norm(y - etay);
    xyold = x' * y;
    etayxold = 0;
    v = y - etay;
    %theta = min(pi-0.01, norm(etay));
    maxiter = 50;
    iter = 0;
    while(err > 1e-10 && iter < maxiter)
        x = proximalmap2(v, lambda);
        xynew = x' * y;
        acosxy = acos(xynew);
        sint = sqrt(1 - xynew * xynew);
        etayxnew = etay' * x;
        if(abs(sint) < 1e-10)
            v = (y - etay);
        else
            v = acosxy / sint * (y - etay) - (acosxy / sint * etayxnew * xynew / sint / sint - etayxnew / sint / sint) * y;
        end
        err1 = abs(xyold - xynew); err2 = abs(etayxold - etayxnew);
        err = max(err1, err2);
%         [(x - y * (y' * x)) * acosxy / sint, etay]%%-----
        
        xyold = xynew;
        etayxold = etayxnew;
%         x = proximalmap2(v, lambda);
        iter = iter + 1;
%         fprintf('iter:%d, fv:%e, x''y:%e, etay''x:%e err1:%e, err2:%e\n', iter, fprox3(x, y, lambda, etay), xynew, etayxnew, err1, err2);
    end
    output = x;
end

%min_{x \in S^n} \|x\|_1 + \|x - y\|^2 / 2 / lambda
function output = proximalmap2(x, lambda)
    
%     output = max(abs(Y) - lambda, 0) .* sign(Y);
%     
%     [maxv, idx] = max(abs(Y));
%     for i = 1 : size(Y, 2)
%         nn = norm(output(:, i));
%         if(nn ~= 0)
%             output(:, i) = output(:, i) / nn;
%         else
%             output(idx(i), i) = sign(Y(idx(i), i));
%         end
%     end
    
output = zeros(size(x));
n = size(x,2);
for i=1:n
    if max(x(:,i)) <=0
        [~,j] = min(x(:,i));
        output(j,i) = 1;
    else
        output(:,i) = max(x(:,i),0)/norm(max(x(:,i),0));
    end
end



end

