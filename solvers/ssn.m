function [x, out] = ssn(x, f, h, opts)
% semismooth regularized Newton Method for optimization problem
%   min f(x) + h(x)
%   x - prox_th(x - t \nabla f(x)) = 0
% Input:
%         x --- initial guess
%         f --- objective function and its gradient for f
%         h --- objective function and its proximal for h
%      opts --- options structure with fields
%               record = 0, no print out
%               maxit  max number of iterations
%               xtol   stop control for ||X_k - X_{k-1}||
%               gtol   stop control for the projected gradient
%               ftol   stop control for |F_k - F_{k-1}|/(1+|F_{k-1}|)
%                             usually, max{xtol, gtol} > ftol
%               gamma1, gamma2, gamma3 and gamma4 parameter for adjusting
%               the regularization parameter
%               tau    initial value of regularization parameter
%               solver_init solver for obtaining a good intial guess
%
% Output:
%         x --- solution
%         G --- gradient at x
%       out --- output information
% -----------------------------------------------------------------------
% Reference:
%  J. Hu, A. Milzark, Z. Wen and Y. Yuan
%  Adaptive Quadratically Regularized Newton Method for Riemannian Optimization
%
% Author: J. Hu, Z. Wen
%  Version 1.0 .... 2017/8
%
%  Version 1.1 .... 2019/9


%------------------------------------------------------------------------

if nargin < 3
    error('at least three inputs: [x, G, out] = arnt(x, fun, M, opts)');
elseif nargin < 4
    opts = [];
end

%-------------------------------------------------------------------------
% options for the trust region solver
if ~isfield(opts, 'gtol');           opts.gtol = 1e-6;  end % 1e-5
if ~isfield(opts, 'xtol');           opts.xtol = 1e-9;  end
if ~isfield(opts, 'ftol');           opts.ftol = 1e-16; end % 1e-13

if ~isfield(opts, 'eta1');           opts.eta1 = 1e-4;  end
if ~isfield(opts, 'eta2');           opts.eta2 = 0.75;   end
if ~isfield(opts, 'gamma1');         opts.gamma1 = 3; end
if ~isfield(opts, 'gamma2');         opts.gamma2 = 5; 2;   end
if ~isfield(opts, 'gamma3');         opts.gamma3 = 1.2;  end
if ~isfield(opts, 'gamma4');         opts.gamma4 = 1.3;  end
if ~isfield(opts, 'nu');             opts.nu = 2;  end
if ~isfield(opts, 'maxit');          opts.maxit = 200;  end
if ~isfield(opts, 'sub_maxit');      opts.sub_maxit = 100;  end
if ~isfield(opts, 'record');         opts.record = 0;   end
if ~isfield(opts, 'model');          opts.model = 1;    end
if ~isfield(opts, 'solver');         opts.solver = 1;    end
if ~isfield(opts, 't');              opts.t= 1;    end
if ~isfield(opts, 'eps');            opts.eps = 1e-14;  end
if ~isfield(opts, 'tau');            opts.tau = 0.1;     end
if ~isfield(opts, 'kappa');          opts.kappa = 0.1;  end
if ~isfield(opts, 'usenumstab');     opts.usenumstab = 1;  end
if ~isfield(opts, 'Ftol');           opts.Ftol = -inf;  end
if ~isfield(opts, 'proj');           opts.proj = @(z) z./sqrt(sum(z.*z));  end
if ~isfield(opts, 'solver_sub');  opts.solver_sub = @ProxGDBB;   end

if isfield(opts, 'recordFile')
    fid = fopen(opts.recordFile,'a+'); hasRecordFile = 1;
end


%--------------------------------------------------------------------------
% copy parameters
xtol    = opts.xtol;    gtol   = opts.gtol;    ftol   = opts.ftol;
eta1    = opts.eta1;    eta2   = opts.eta2;    usenumstab = opts.usenumstab;
gamma1  = opts.gamma1;  gamma2 = opts.gamma2;
maxiter = opts.maxit;   record = opts.record;
tau = opts.tau;

fun_extra = opts.fun_extra;

%---- If no initial point x is given by the user, generate one at random.
if ~exist('x', 'var') || isempty(x)
    error('Not implement');
end


%--------------------------------------------------------------------------
% Set default parameters for initial solver
if isfield(opts,'opts_init')
    opts_init = opts.opts_init;
end
if record >= 1
    opts_init.record = 1;
else
    opts_init.record = 0;
end
solver_init = opts.solver_init;
% solver_init = @ProxGDBB;
opts_init.tau = 1e-3;
opts_init.Ftol = opts.Ftol;
if opts.solver == 0  
    opts_init.gtol = opts.gtol;
end


% -------------------------------------------------------------------------

% out.nfe = 1;
timetic = tic();
% ------------
% Initialize solution and companion measures: f(x), fgrad(x)

if ~isempty(solver_init)
    if strcmp(func2str(solver_init), 'ProxGD') || strcmp(func2str(solver_init), 'ProxGDBB')
        if opts_init.record
            fprintf('initial solver\n');
        end
        t1 = tic; [x,~, outin] = feval(solver_init, x, f, h,   opts_init); t2 = toc(t1);
    else
        error('wrong initial solver!!');
    end
    
    out.nfe = outin.nfe + 1;
    out.x0 = x;
    out.intime = t2;
else
    out.x0 = x; out.nfe = 1; out.intime = 0;
end

% compute function value and Euclidean gradient
[f1,~] = f.obj_grad(x, f.data{:});
F = f1 + h.obj(x,h.data{:});
% F = outin.fval;
lambda = 0.1;
lambda = 1;
nu = opts.nu; 0.999;
%alpha = 0.1;
%beta = 1 / alpha / 100;
[n, p] = size(x);
nrmG = 1;
z = x;
data.XP = z; data.t = opts.t; data.sigma = 0.00;
if ~isempty(fun_extra)
    data = fun_extra(data);
end
[Fz, data] = grad_ARNT(z, data, f, h);
nFz = norm(Fz, 'fro');
N_count = 0;
%% checking gradient for the smooth part
% u = randn(n,p);
% [~, g1] = f.obj_grad(z, f.data{:});
% Ju = f.hess(z, u, data, f.data{:});
% for t = [1e-2, 1e-4,1e-5, 1e-6, 1e-7,1e-8,1e-9, 1e-10, 1e-12, 1e-14]
%     [~, g2] = f.obj_grad(z + t*u, f.data{:});
%     err1 = (g2 - g1)/t;
%     err2 = Ju;
%     err = (g2 - g1)/t - Ju;
%     fprintf('errors are %.2e, %.2e, %.2e \n', norm(err1,'fro'), norm(err2,'fro'), norm(err,'fro'));
% end

%% checking gradient for the proximal operator
% u = randn(n,p);
% Ju = hess_ARNT(z, u, data, f, h);
% for t = [1e-2, 1e-4, 1e-6, 1e-8, 1e-10]
%     Fz2 = grad_ARNT(z + t*u, data, f, h);
%     err1 = (Fz2 - Fz)/t;
%     err2 = Ju;
%     err = (Fz2 - Fz)/t - Ju;
%     fprintf('errors are %.2e, %.2e, %.2e \n', norm(err1,'fro'), norm(err2,'fro'), norm(err,'fro'));
% end

% %% checking the proximal operator
% F1 = h.prox(z, data.t, h.data{:});
% u = randn(n,p);
% for t = [1e-2, 1e-4, 1e-6, 1e-8]
%     F2 = h.prox(z + t*u, data.t, h.data{:});
%     Ju = h.hess(z, u, data.t, h.data{:});
%     err1 = norm(F2 - F1, 'fro')/t;
%     err = (F2 - F1)/t - Ju;
%     fprintf('errors are %.2e, %.2e \n', err1, norm(err,'fro'));
% end


nnls = 20;
xi = zeros(nnls, 1);% for non-monotonic linesearch
xi(1) = nFz;
sub_maxit = opts.sub_maxit;
arrF = zeros(maxiter,1);
arrnFz = zeros(maxiter,1);
arrtime = zeros(maxiter,1);
arrF(1) = F; arrnFz(1) = nFz;
sub_iter = 0;
times = 1;cout = 0;
while(nFz > gtol && times < maxiter && opts.solver && F>opts.Ftol+1e-14) % while not converge, find d and update z
    mu = lambda * max(min(nFz, 0.1), 1e-11);
    data.sigma = 1e-2; %data.XP = z;
    data.sigma = 0;
    %     if ~isempty(fun_extra)
    %         data = fun_extra(data);
    %         Axhandle = @(d) hess_ARNT(z, d, data, f, h) + mu * d;
    %     else
    %
    %     end
    Axhandle = @(d) hess_ARNT(z, d, data, f, h) + mu * d;
    [d, CGiter, tag] = myCG(Axhandle, -Fz, tau,  lambda*nFz, sub_maxit); % update d
    sub_iter = sub_iter + CGiter;
    u = z + d;
%     [f1,~] = f.obj_grad(u, f.data{:});
%     newF = f1 + h.obj(u,h.data{:}); kk = 1;
%     while newF > F  + min(1e-4,1e-2*nFz) && kk<0
%         u = opts.proj(z + 0.2^kk*d); 
%        [f1,~] = f.obj_grad(u, f.data{:});
%         newF = f1 + h.obj(u,h.data{:});
%         kk = kk +1;
%     end
    %u = z + 0.2^(kk-1)*d;
    [Fu, data] = grad_ARNT(u, data, f, h);
    nFu = norm(Fu, 'fro');
%     nu = 1e10;
    if(nFu < nu * max(xi) )
        z = u;
        Fz = Fu;
        nFz = nFu;
        xi(mod(times, nnls) + 1) = nFz;
        status = 'success';
        cout = cout+1;
    else
        rho = - iprod(Fz, d) / norm(d, 'fro')^2;
        if(rho >= eta1)
            v = z - iprod(Fu, (z - u)) / nFu^2 * Fu;
            [Fv, data] = grad_ARNT(v, data, f, h);
            nFv = norm(Fv, 'fro');
            if(nFv <= nFz)
                z = v;
                Fz = Fv;
                nFz = nFv;
                status = 'safegard success projection';
            else
                z = z -  data.t*Fz;
                [Fz, data] = grad_ARNT(z, data, f, h);
                nFz = norm(Fz, 'fro');
                status = 'safegard success fixed-point';
            end
        else
            %                 fprintf('unsuccessful step\n');
            status = 'safegard unsuccess';
            data = rmfield(data,'g1');
        end
        if(rho >= eta2)
            lambda = max(lambda / 4, 1e-5);
        elseif(rho >= eta1)
            lambda = (1 + gamma1) / 2 * lambda;
        else
            lambda = (gamma1 + gamma2) / 2 * lambda;
        end
    end
    
    %     [f1, g1] = f.obj_grad(z,f.data{:});
    data.XP = z;
    if ~isempty(fun_extra)
        data = fun_extra(data);
    end
    %f2 = h.obj(z,h.data{:});
    z1 = opts.proj(z);%z./sqrt(sum(z.*z));
    %z = z1;
    [f1,~] = f.obj_grad(z1, f.data{:});
    F = f1 + h.obj(z1,h.data{:});
    %F = data.f1 + f2; 
    arrF(times+1) = F;
    arrnFz(times+1) = nFz;
    arrtime(times+1) = toc(timetic);
    nrmG = nFz/(1+norm(z,'fro')); % kkt residual
%     if CGiter <=1 || tag==0
%         data.t = 1e-1;
%         N_count = N_count + 1;
%     else
%         data.t = 1;
%         N_count = 0;
%     end
    
    if strcmp(status,'success')
        data.t = data.t*1.02;
    else
        data.t = data.t/1.02;
    end

    
    
    out.nfe = out.nfe + 1;
    
    fprintf(['iter:%d, F:%.13e, nFz:%.2e, nrmG:%.2e, CG: %d,  xi:%.2e, %d %.6f' status '\n'], times, F, nFz, nrmG, CGiter, max(xi), tag, data.t);
    times = times + 1;
    %     if N_count >=3
    %         opts_init.maxit = 1000;
    %         [z,~, outin] = feval(solver_init, z, f, h,   opts_init);
    %         Fz = grad_ARNT(z, data, f, h);
    %         nFz = norm(Fz, 'fro');
    %         break;
    %     end
    
    
end
x = z; 
% [~, g1] = f.obj_grad(x, f.data{:});
% x = h.prox(x -  g1, 1, h.data{:});
x = opts.proj(x);
[f1,~] = f.obj_grad(x, f.data{:});
F = f1 + h.obj(x,h.data{:});
plot(log10(arrnFz(1:times)))


timetoc = toc(timetic);

% store the iter. info.
out.nFz = nFz;
out.sub_iter = sub_iter;
out.arrF = arrF;
out.arrnFz = arrnFz;
out.arrtime = arrtime;
out.nrmG = nrmG;
out.fval = F;
out.iter = times;
out.time = timetoc;

if ~isempty(solver_init)
    out.iter = outin.iter;
    out.arrtime = outin.time ;
    out.arrnFz = outin.nFz;
    out.arrF = outin.fvec; 
end


end



function a = iprod(x,y)
a = real(sum(sum(conj(x).*y)));
%a = sum(sum(x.*y));
end

function [g,data] = grad_ARNT(X, data, f, h)

% call f
[f1,  g1] = f.obj_grad(X, f.data{:});
g = X - h.prox(X - data.t * g1, data.t, h.data{:});

g = g/data.t;
data.f1 = f1; data.g1 = g1;  % store the information of f at x

end

function hh = hess_ARNT(X, U, data, f, h)

if isfield( data, 'g1')
    grad = data.g1;
else
    [~,  grad] = f.obj_grad(X, f.data{:});
end

prox = U - data.t * f.hess(X, U, data, f.data{:});
hh = U - h.hess(X - data.t * grad ,prox, data.t, h.data{:});

%hh = U - data.t * f.hess(X, h.hess(X - data.t * grad ,U, data.t, h.data{:}), data, f.data{:}); 

hh = hh /data.t + data.sigma*U;


end

function [output, k, tag] = myCG(Axhandle, b, tau, lambdanFz, maxiter)
is_print = 0;
x = zeros(size(b));
r = b;
p = r;
k = 0;
tag = 1;
nrmr = norm(r, 'fro'); rr0 = iprod(r,r);
while(nrmr > tau * min(lambdanFz *norm(x,'fro'), 1e-3) && k < maxiter)
    Ap = Axhandle(p);
    pAp = iprod(p, Ap);
    cur = pAp/norm(p,'fro')^2;
    if cur < 1e-8
        if k == 0
            x = b;
        end
        fprintf('negative curvature\n');
        tag = 0;
        break;
    end
    
    alpha = rr0 / pAp;
    x = x + alpha * p;
    r = r - alpha * Ap;
    nrmr = norm(r,'fro'); 
    if is_print
        fprintf('cur and residual are %.2e, %.2e\n', cur, nrmr);
    end
    rr =  iprod(r,r);
    beta = rr / rr0; 
    p = r + beta * p;
    rr0 = rr;
    k = k + 1;
end
output = x;
if k == 0
    output = b;
end






end






