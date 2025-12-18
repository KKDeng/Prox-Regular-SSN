function [x, out] = RNewton(x0, egrad, rgrad, H, M, opts)
% termination rule
if ~isfield(opts, 'gtol');      opts.gtol = 1e-7;  end % 1e-5
if ~isfield(opts, 'eta');      opts.eta = .2;  end % 1e-5
if ~isfield(opts, 'rhols');     opts.rhols  = 1e-4;   end
if ~isfield(opts, 'maxit_sub'); opts.maxit_sub  = 200;   end
if ~isfield(opts, 'maxit'); opts.maxit  = 200;   end
if ~isfield(opts, 'usezero');    opts.usezero = 1;      end
if ~isfield(opts, 'record');    opts.record = 0;      end
% if ~isfield(opts, 'recordFile'); opts.recordFile = './record/noneig.txt'; end

% copy parameters
rhols = opts.rhols;
eta = opts.eta;
inner = M.inner;
gtol = opts.gtol;

% numerical stability
if isfield(opts, 'rreg')
    rreg = opts.rreg;
else
    rreg = 0;
end


% data structure of x0
if isstruct(x0)
    matX0 = x0.matX;
end

% set the initial iter. no.
out.nfe = 0; out.fval0 = 0;
% pcg; return -1 if the Hessian is indefinite
[deta,negcur,iters,err,pHp,resnrm,flag,mark,out_cg] = pcgw(x0,H,M,egrad,M.lincomb(x0,-1,rgrad),opts,gtol);

% record the iter. info.
out.nfe = out.nfe + iters;
out.iter = iters;
out.flag = flag;
out.tau = mark;
out.deta = deta;

% record the detailed iter. info.
if opts.record
    fprintf('%.2f, ', resnrm(2:end)./resnrm(1:end-1));
    fprintf('\n');
end
%%%%%%%%%%%%%%%%%%%%%%%%

% judge whether to use the negative direction
if mark > 1e-10 % if a not too small negative curvature is encoutered, combine it to get a new direction
    gcur = inner(x0, rgrad,negcur);
    % negcur = -sign(gcur) * negcur;
    deta = M.lincomb(x0, 1, deta, gcur/pHp, negcur);
end

% inner product between gradient and descent direction
geta = inner(x0, rgrad,deta);

% Armijo search with intial step size 1
nls = 1; deriv = rhols*geta; step = 1;
while 1
    x = M.retr(x0, deta, step);
    if isstruct(x)
        matX = x.U*x.S*x.V';
        x.matX = matX;
        xx0 = matX - matX0;
        Hxx0 = H(xx0);
    else
        xx0 = x - x0;
        Hxx0 = H(xx0);
    end
    
    f = iprod(egrad,xx0) + .5*iprod(Hxx0,xx0);
    out.nfe = out.nfe + 1;

    if f - rreg <= step*deriv || nls >= 5
        break;
    end
    step = eta*step;
    nls = nls + 1;
end

% print iter. info.
out.fval = f; opts.record = 1;
if opts.record
    fprintf('f: %1.6e tol: %1.1e geta: %1.1e err: %1.1e pHp: %1.1e iters: %2d nls: %d flag: %2d step: %1.1e\n', ...
        full(f), gtol, geta, err, pHp, iters, nls, flag, step);
end

end

function a = iprod(x,y)
a = real(sum(sum(conj(x).*y)));
%a = sum(sum(x.*y));
end


function  q = precondfun(r)

precond = 0;
%if isfield(par,'precond'); precond = par.precond; end

if (precond == 0)
    q = r;
    %    elseif (precond == 1)
    %       q = L.invdiagM.*r;
    %    elseif (precond == 2)
    %      if strcmp(L.matfct_options,'chol')
    %         q(L.perm,1) = mextriang(L.R, mextriang(L.R,r(L.perm),2) ,1);
    %      elseif strcmp(L.matfct_options,'spcholmatlab')
    %         q(L.perm,1) = mexbwsolve(L.Rt,mexfwsolve(L.R,r(L.perm,1)));
    %      end
    %      if isfield(par,'sig')
    %         q = q/par.sig;
    %      end
end
end

function [deta,negcur, iter,err,pHp,resnrm, flag,mark, out] = pcgw(x,H,M,grad,r,opts,tol)
if ~isfield(opts, 'maxit_sub'); opts.maxit_sub  = 200;   end
if ~isfield(opts, 'maxit');  opts.maxit  = 200;   end
if ~isfield(opts, 'minit');  opts.minit  = 1;   end
if ~isfield(opts, 'stagnate_check');  opts.stagnate_check  = 50;   end
if ~isfield(opts, 'record'); opts.record  = 0;   end
if ~isfield(opts, 'usezero'); opts.usezero  = 1;   end

% copy parameters
maxit = opts.maxit;
minit = opts.minit;
stagnate_check = opts.stagnate_check;
record = opts.record;
zero = M.zerovec(x); % zero element in the tangent space
mark = 0; f_CG = 0;
alpha = 0; beta = 0;

% initial point
usezero = 1;
if usezero
    deta = zero;
    Hdeta = zero;
else
    deta = opts.deta;
    Hdeta = H(deta);
    Hdeta = M.ehess2rhess(x,grad,Hdeta,deta);
    r = r - Hdeta;
    deta = zero;
end

% set the initial iter. no.
r0 = r; z = precondfun(r);
p = z;
err = M.norm(x, r); resnrm(1) = err; minres = err;
rho = M.inner(x,r,z);
negcur = zero;
flag = 1;

% PCG loop
for iter = 1:maxit
    % Eclidean Hessian
    Hp = H(p);
    % Riemannian Hessian
    rHp = M.ehess2rhess(x,grad,Hp,p);
    pHp = M.inner(x, p, rHp);
    
    nrmp = M.norm(x,p)^2;
    scalenrmp = 1e-10*nrmp;
    
    % check the stopping criterion, construct the new direction if stopped
    if pHp <= scalenrmp
        if record; fprintf('iter: %d, pHp: %e\n', iter, pHp); end
        flag = -1; fprintf('flag-1 negative curvature\n');
        if iter == 1; deta = p;
        else
            if pHp <= -scalenrmp
                negcur = p; mark = -pHp/nrmp; % mark = 0;
            end
        end
        break;
    end
    
    if abs(pHp) < 1e-25
        
        fprintf('pHp is small \n');
        break;
    else
        alpha = rho/pHp;
        
        if iter == 1
            deta = M.lincomb(x,alpha,p);
            Hdeta = M.lincomb(x,alpha,rHp);
        else
            deta = M.lincomb(x,1,deta, alpha ,p);
            Hdeta = M.lincomb(x,1,Hdeta,alpha,rHp);
        end
        f_CG_new = - M.inner(x,deta,r0) + .5*M.inner(x,deta,Hdeta);
        
        if f_CG_new > f_CG
            fprintf('no decrease in PCG\n'); break; 
        else
            f_CG = f_CG_new;
        end
        r = M.lincomb(x, 1, r ,-alpha, rHp);
    end
    
    % residual
    err = M.norm(x,r); resnrm(iter+1) = err;
    
    if record
        fprintf('iter: %d, alpha: %1.2e, rHp, %1.2e, pHp: %e, err: %e\n', iter, alpha, rHp, pHp, err);
    end
    
    % check stagnate and stopping criterion
    if (err < minres); minres = err; end
    if (err < tol) && (iter > minit);
        fprintf('accuracy \n'); break; end
    if (iter > stagnate_check) && (iter > 10)
        ratio = resnrm(iter-9:iter+1)./resnrm(iter-10:iter);
        if (min(ratio) > 0.97) && (max(ratio) < 1.03)
            flag = -2;
            fprintf('stagnate check \n');
            break;
        end
    end
    %%-----------------------------
    if abs(rho) < 1e-25
        flag = -3;
        fprintf('flag-3 rho is small\n');
        break;
    else
        z = precondfun(r);
        rho_old = rho;
        rho = M.inner(x,r,z);
        beta = rho/rho_old;
        p = M.lincomb(x,1,z, beta, p);
    end
    
end
out.alpha = alpha;
out.beta = beta;
end

