function [x, f, out] = RGBB(x, fun, M, opts, varargin)

% Riemannian gradient method with BB step size

% termination rule
if ~isfield(opts, 'gtol');      opts.gtol = 1e-6;  end % 1e-5
if ~isfield(opts, 'xtol');      opts.xtol = 1e-6;  end % 1e-6
if ~isfield(opts, 'ftol');      opts.ftol = 1e-13; end % 1e-13

% parameters for control the linear approximation in line search,
if ~isfield(opts, 'alpha');     opts.alpha  = 1e-3;   end
if ~isfield(opts, 'rhols');     opts.rhols  = 1e-6;   end
if ~isfield(opts, 'eta');       opts.eta  = 0.2;      end
if ~isfield(opts, 'gamma');     opts.gamma  = 0.85;   end
if ~isfield(opts, 'STPEPS');    opts.STPEPS  = 1e-10; end
if ~isfield(opts, 'nt');        opts.nt  = 3;         end % 3
if ~isfield(opts, 'maxit');     opts.maxit  = 200;   end
if ~isfield(opts, 'eps');       opts.eps = 1e-14;     end
if ~isfield(opts, 'record');    opts.record = 0;      end
if ~isfield(opts, 'model');     opts.model = 1;       end
if ~isfield(opts, 'radius');    opts.radius = 1;      end
if isfield(opts, 'nt');         opts.nt = 5;          end
% if ~isfield(opts, 'recordFile'); opts.recordFile = './record/noneig.txt'; end


if isfield(opts, 'recordFile')
    fid = fopen(opts.recordFile,'w+');
end

if ~exist('x', 'var') || isempty(x)
    x = problem.M.rand();
end
% xx = x;

% copy parameters
gtol = opts.gtol;
xtol = opts.xtol;
ftol = opts.ftol;
maxit = opts.maxit;
rhols = opts.rhols;
eta   = opts.eta;
eps   = opts.eps;
gamma = opts.gamma;
record = opts.record;
nt = opts.nt;
alpha = opts.alpha;

[f,ge] = feval(fun, x, varargin{:});

% xtg = dot(x,ge,1);   gg = dot(ge,ge,1);
% xx = dot(x,x,1);    xxgg = xx.*gg;
% g = bsxfun(@times, xtg, x) - ge;   

g = M.egrad2rgrad(x,ge);

if isstruct(g)
    ambient_g = M.tangent2ambient(x,g);
    matG = ambient_g.U*ambient_g.S*ambient_g.V';
    nrmG = norm(matG,'fro');
else
    nrmG = norm(g,'fro');
end

% nrmG = M.norm(x, g);

if isstruct(x)
    matX = x.U*x.S*x.V';
end

out.nfe = 1;

Q = 1; Cval = f;

%% Print iteration header if debug == 1
if (record >= 1)
    fprintf('%4s \t %10s \t %10s \t  %10s \t %10s \t %10s \t %10s \t %10s\n', ...
        'Iter', 'f(X)', 'Cval', 'nrmG', 'XDiff', 'FDiff', 'nls', 'alpha');
end

if isfield(opts,'recordFile')
    fprintf(fid,'%4s \t %10s \t %10s \t  %10s \t %10s \t %10s \t %10s \t %10s\n', ...
        'Iter', 'f(X)', 'Cval', 'nrmG', 'XDiff', 'FDiff', 'nls', 'alpha');
end

if record == 10; out.fvec = f; end
out.msg = 'exceed max iteration';

for iter = 1:maxit
    
    xp = x; gp = g; fp = f; 
    if isstruct(x) matXP = matX; end 
    if isstruct(g) matGP = matG; end
    nls = 1; deriv = rhols*nrmG^2; 
    d = M.lincomb(x, -1, g);
    while 1
        
%         alpha2 = alpha/2;     beta = (1+(alpha2)^2*(-xtg.^2+xxgg));
%         a1 = ((1+alpha2*xtg).^2 -(alpha2)^2*xxgg)./beta;
%         a2 = -alpha*xx./beta;
%         x = bsxfun(@times, a1, xp) + bsxfun(@times, a2, gp);
        
        x = M.retr(xp, d, alpha);

        [f,ge] = feval(fun, x, varargin{:});
        
        out.nfe = out.nfe + 1;
        if f <=  Cval - alpha*deriv || nls >= 5
            break
        end
        alpha = eta*alpha;
        nls = nls+1;
    end
    
%     xtg = dot(x,ge,1);   gg = dot(ge,ge,1);   
%     xx = dot(x,x,1);    xxgg = xx.*gg;
%     dtX = bsxfun(@times, xtg, x) - ge;  
%     gold = g;
%     g = dtX;
    g = M.egrad2rgrad(x,ge); 
    
    if isstruct(g)
        ambient_g = M.tangent2ambient(x,g);
        matG = ambient_g.U*ambient_g.S*ambient_g.V';
        nrmG = norm(matG,'fro');
    else
        nrmG = M.norm(x,g);
    end
    % nrmG = M.norm(x,g);
    
    out.nrmGvec(iter) = nrmG;

    if record == 10; out.fvec = [out.fvec; f]; end
    
    if isstruct(x)
        matX = x.U*x.S*x.V';
        s = matX - matXP;
    else
        s = x - xp;
    end

    % s = M.lincomb(x,1,x,-1,xp);
    % XDiff = M.norm(x,s)/alpha;
    
    XDiff = norm(s,'inf')/alpha; % (relative Xdiff) ~ g
    FDiff = abs(f-fp)/(abs(fp)+1);
    
    % ---- record ----
    if (record >= 1)
        fprintf('%4d \t %14.13e \t %14.13e \t %3.2e \t %3.2e \t %3.2e \t %2d \t %3.2e\n', ...
            iter, f, Cval, nrmG, XDiff, FDiff, nls, alpha);
    end
    if isfield(opts,'recordFile')
        fprintf(fid,'%4d \t %14.13e \t %14.13e \t %3.2e \t %3.2e \t %3.2e \t %2d \t %3.2e\n', ...
            iter, f, Cval, nrmG, XDiff, FDiff, nls, alpha);
    end
    
    crit(iter) = FDiff;
    mcrit = mean(crit(iter-min(nt,iter)+1:iter));
    
    % ---- termination ----
    if nrmG < gtol || XDiff < xtol || FDiff < ftol
        %     if nrmG < gtol || XDiff < xtol || mcrit < ftol
        %    if nrmG < gtol
        out.msg = 'converge';
        if nrmG  < gtol, out.msg = strcat(out.msg,'_g'); end
        if XDiff < xtol, out.msg = strcat(out.msg,'_x'); end
        %         if FDiff < ftol, out.msg = strcat(out.msg,'_f'); end
        if mcrit < ftol, out.msg = strcat(out.msg,'_mf'); end
        break;
    end
    
%     gp = M.transp(xp, x, gp);  
    if isstruct(g)
        y = matG - matGP;
    else
        y = g - gp;
    end
        
    % y = M.lincomb(x,1,g,-1,gp);
    sy = abs(iprod(s,y));
%     alpha = 1e-3;
    if sy > 0;
        if mod(iter,2)==0; alpha = norm(s, 'fro')^2/sy;
        else alpha = sy/ norm(y, 'fro')^2; end
        % safeguarding on alpha
        alpha = max(min(alpha, 1e20), 1e-20);
    end
    Qp = Q; Q = gamma*Qp + 1; Cval = (gamma*Qp*Cval + f)/Q;
           
end
out.XDiff = XDiff;
out.FDiff = FDiff;
out.mcrit = mcrit;
out.nrmG = nrmG;
out.fval = f;
out.iter = iter;

function a = iprod(x,y)
% a = real(sum(sum(conj(x).*y)));
  a = sum(sum(x.*y));
end

end
