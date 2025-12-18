function [X, G, out] = OptManiMultiBallGBB_TR(X, fun, opts, varargin)
% Regularized Newton Method

%-------------------------------------------------------------------------
% options for the trust region solver
if ~isfield(opts, 'gtol');     opts.gtol = 1e-6;  end % 1e-5
if ~isfield(opts, 'xtol');     opts.xtol = 1e-9;  end
if ~isfield(opts, 'ftol');     opts.ftol = 1e-13; end % 1e-13

if ~isfield(opts, 'eta1');     opts.eta1 = 1e-2;  end
if ~isfield(opts, 'eta2');     opts.eta2 = 0.9;   end
if ~isfield(opts, 'gamma1');   opts.gamma1 = 0.5; end
if ~isfield(opts, 'gamma2');   opts.gamma2 = 1;   end
if ~isfield(opts, 'gamma3');   opts.gamma3 = 10;  end

if ~isfield(opts, 'maxit');    opts.maxit = 200;  end
if ~isfield(opts, 'record');   opts.record = 0;   end
if ~isfield(opts, 'model');    opts.model = 1;    end

if ~isfield(opts, 'eps');      opts.eps = 1e-14;  end
if ~isfield(opts, 'tau');      opts.tau = 1;      end
if ~isfield(opts, 'solver_init'); opts.solver_init = @OptManiMulitBallGBB;   end
if ~isfield(opts, 'solver_sub');  opts.solver_sub = @OptManiMulitBallGBB;   end
% if ~isfield(opts, 'recordFile'); opts.recordFile = './record/ncm/ncmtest1.txt'; end

if isfield(opts, 'recordFile')
    fid = fopen(opts.recordFile,'a+');
end

%-------------------------------------------------------------------------------
% copy parameters
xtol    = opts.xtol;    gtol   = opts.gtol;    ftol = opts.ftol;
eta1    = opts.eta1;    eta2   = opts.eta2;
gamma1  = opts.gamma1;  gamma2 = opts.gamma2;  gamma3 = opts.gamma3;
maxit   = opts.maxit;   record = opts.record;
eps   = opts.eps;       tau = opts.tau;

solver_init = opts.solver_init;
solver_sub  = opts.solver_sub;
% fun_TR = opts.fun_TR;

%-------------------------------------------------------------------------
% nrmx = norm(X,'fro'); if abs(nrmx - 1)> eps; X = X/nrmx; end;

if record
    fprintf('----------- OptM_TR For Spherical Constraints ----------- \n');
    fprintf('%4s \t %10s \t %10s \t  %10s \t %10s \t %10s \t %10s \t %10s\n', ...
        'Iter', 'f(X)', 'nrmG', 'XDiff', 'FDiff', 'mdiff', 'ratio', 'tau');
end
if isfield(opts,'recordFile')
    fprintf(fid,'----------- OptM_TR For Spherical Constraints ----------- \n');
    fprintf(fid,'%4s \t %10s \t %10s \t  %10s \t %10s \t %10s \t %10s \t %10s\n', ...
        'Iter', 'f(X)', 'nrmG', 'XDiff', 'FDiff', 'mdiff', 'ratio', 'tau');

end

t0 = tic;
%-------------------------------------------------------------------------
% OptM for Good init-data
% opts_init.tau   = opts.opts_init.tau;
% opts_init.maxit = opts.opts_init.maxit;
% opts_init.gtol  = opts.opts_init.gtol;
% opts_init.xtol  = opts.opts_init.xtol;
% opts_init.ftol  = opts.opts_init.ftol;
% opts_init.record = opts.opts_init.record;
% 
% 
% [X, ~,out_init]= feval(solver_init, X, fun, opts_init, varargin{:});
% 
% out.iter_init = out_init.itr;
% out.nfe_init  = out_init.nfe;
% out.time_init = toc(t0);

%-------------------------------------------------------------------------
[F, G] = feval(fun, X, varargin{:});
out.nfe = 1;

XtG = dot(X,G,1);
PG = bsxfun(@times, XtG, X) - G;
nrmG = norm(PG, 'fro');

XP = X;  FP = F;

%------------------------------------------------------------------
% OptM for subproblems in TR
opts_sub.tau   = opts.opts_sub.tau;
opts_sub_maxit = opts.opts_sub.maxit;
opts_sub_gtol  = opts.opts_sub.gtol;
opts_sub.xtol  = opts.opts_sub.xtol;
opts_sub.ftol  = opts.opts_sub.ftol;
opts_sub.record = opts.opts_sub.record;
% opts_sub.recordFile = './record/ncm/ncmtest1.txt';

for iter = 1:maxit
    if nrmG>=1
        opts_sub.maxit = opts_sub_maxit(1);
    elseif nrmG>=1e-2
        opts_sub.maxit = opts_sub_maxit(2);
    else
        opts_sub.maxit = opts_sub_maxit(3);
    end    
%     opts_sub.gtol = max(min(0.1*nrmG, 0.01),opts_sub_gtol);
    opts_sub.gtol = max(min(0.1*nrmG),opts_sub_gtol);
    
    % additional data
    TrRho = tau; % remark: ...
    data.TrRho = TrRho;
    data.XP = XP;     
    data.XtX = XP'*XP;
    
    if length(varargin) < 2
        data.gg = data.XtX - varargin{1};
        data.G = 2*XP*data.gg;
    else
        data.gg = varargin{2}.*(data.XtX - varargin{1});
        data.G = 2*(XP*(varargin{2}.*data.gg));
    end
    
    fun_TR = @(X) opts.fun_TR(X, data);
    [X, ~, out_sub] = feval(solver_sub, XP, fun_TR, opts_sub);
    
    out.iter_sub(iter) = out_sub.itr;
    out.nfe_sub(iter)  = out_sub.nfe;
    
    %------------------------------------------------------------------
    % compute F and G
    [F, G] = feval(fun, X, varargin{:});
    out.nfe = out.nfe + 1;
    
    redf = FP - F;
    mdiff = out_sub.fval0 - out_sub.fval;
    ratio = redf/mdiff;
    
    XDiff = norm(X-XP,'inf');
    FDiff = abs(redf)/(abs(FP)+1);
    
    % accept X
    if ratio >= eta1
        XP = X;  FP = F;
        XtG = dot(X,G,1);
        PG = bsxfun(@times, XtG, X) - G;
        nrmG = norm(PG, 'fro');
   
    end
    
    % added ------------------------------------
    out.nrmGvec(iter) = nrmG;
    out.fvec(iter) = FP;
    out.time_sub(iter) = toc(t0);
    
    
    % ---- record ----
    if record
        fprintf('iter: %3d, F: %14.13e, nrmG: %3.2e, XDiff: %3.2e, FDiff: %3.2e, mdiff: %3.2e, ratio: %3.2e, tau: %3.2e\n', ...
            iter, F, nrmG, XDiff, FDiff, mdiff, ratio, tau);
    end
    if isfield(opts,'recordFile')
        fprintf(fid,'iter: %3d, F: %14.13e, nrmG: %3.2e, XDiff: %3.2e, FDiff: %3.2e, mdiff: %3.2e, ratio: %3.2e, tau: %3.2e\n', ...
            iter, F, nrmG, XDiff, FDiff, mdiff, ratio, tau);
    end
    
    % ---- termination ----
    if nrmG <= gtol || ( (FDiff <= ftol) && ratio > 0 )
        out.msg = 'optimal';
        if nrmG  < gtol, out.msg = strcat(out.msg,'_g'); end
        if FDiff < ftol, out.msg = strcat(out.msg,'_f'); end
        break;
    end
    
    if ratio >= eta2
        tau = max(gamma1*tau, 1e-16);
    elseif ratio >= eta1
        tau = gamma2*tau;
    else
%                 tau = min(gamma3*tau, 1);
        tau = min(gamma3*tau);
        
    end
    
   
end % end outer loop

out.XDiff = XDiff;
out.FDiff = FDiff;
out.nrmG = nrmG;
out.fval = F;
out.iter = iter;

if isfield(opts, 'recordFile')
    fclose(fid);
end

end

function a = iprod(x,y)
    a = real(sum(sum(conj(x).*y)));
end
