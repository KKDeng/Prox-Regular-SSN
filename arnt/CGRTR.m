function [x, g, out] = CGRTR(x, fun, H, M, opts, varargin )

% termination rule
if ~isfield(opts, 'gtol');      opts.gtol = 1e-8;  end % 1e-5
if ~isfield(opts, 'xtol');      opts.xtol = 1e-6;  end % 1e-6
if ~isfield(opts, 'ftol');      opts.ftol = 1e-13; end % 1e-13

% parameters for control the linear approximation in line search,
if ~isfield(opts, 'tau');       opts.tau  = 1e-3;     end
if ~isfield(opts, 'rhols');     opts.rhols  = 1e-4;   end
if ~isfield(opts, 'eta');       opts.eta  = 0.1;      end
if ~isfield(opts, 'gamma');     opts.gamma  = 0.85;   end
if ~isfield(opts, 'STPEPS');    opts.STPEPS  = 1e-10; end
if ~isfield(opts, 'nt');        opts.nt  = 3;         end % 3
if ~isfield(opts, 'maxit');     opts.maxit  = 100;   end
if ~isfield(opts, 'eps');       opts.eps = 1e-14;     end
if ~isfield(opts, 'record');    opts.record = 0;      end
if ~isfield(opts, 'model');     opts.model = 1;       end
if ~isfield(opts, 'radius');    opts.radius = 1;      end
% if ~isfield(opts, 'recordFile'); opts.recordFile = 'shapefit'; end


if isfield(opts, 'recordFile')
    fid = fopen(opts.recordFile,'a+');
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
% model  = opts.model;
% radius = opts.radius;
nt = opts.nt;
crit = ones(nt,1);
% ---------------------
init_stepsize = 1;
timetic = tic();

%% Initial function value and gradient
% prepare for iteration
[~,g1] = feval(fun, x, varargin{:});
g = M.egrad2rgrad(x,g1);
out.nfe = 1;
nrmG = norm(g(:),'fro');

out.fval0 = 0; xc = x; d =  -g;
Q = 1; Cval = 0;  f = 0; ge = g1; 


%% Print iteration header if debug == 1
if (record >= 1)
    fprintf('----------- OptM ----------- \n');
    fprintf('%4s \t %10s \t %10s \t  %10s \t %10s \t %10s \t %10s \t %10s\n', ...
        'Iter', 'tau', 'f(X)', 'nrmG', 'XDiff', 'FDiff', 'nls', 'feasi');
end
if isfield(opts,'recordFile')
    fprintf(fid,'----------- OptM ----------- \n');
    fprintf(fid,'%4s \t %10s \t %10s \t  %10s \t %10s \t %10s \t %10s \t %10s\n', ...
        'Iter', 'tau', 'f(X)', 'nrmG', 'XDiff', 'FDiff', 'nls', 'feasi');

end

if record == 10; out.fvec = f; end
out.msg = 'exceed max iteration';

alpha = init_stepsize;
% alpha = init_stepsize/nrmG;  % initial step size
store = []; % store for repeated computation
T1 = 0; T2 = 0; % time for retraction and ehess-matrix product
%% main iteration
for iter = 1 : maxit
    
    xp = x;     fp = f;   gp = g;    % dtXP =  dtX; % previous iteration info.
    nls = 1; deriv = rhols*nrmG^2; % for less computation
    
    % curvilinear search
    while 1

        t1 = tic;  x = M.retr(xp, d, alpha); t2 = toc(t1); T1 = T1 + t2; % retraction
        xt = x - xc; 
        t3 = tic; [Hxt] = H(xt); t4 = toc(t3); T2 = T2 + t4; % ehess-matrix product
        f = iprod(g1,xt) + .5*iprod(Hxt,xt); % subproblem obj. func. value
                 
        out.nfe = out.nfe + 1; % retraction, ehess-matrix product times
%         Cval = fp;
        if f <=  Cval - alpha*deriv || nls >= 5
            break
        end
        alpha = eta*alpha;
        nls = nls+1;
    end        
        
    ge = g1 + Hxt; % next iteration info.
    g = M.egrad2rgrad(x,ge);
    nrmG = norm(g(:),'fro');
%     fprintf('iter_sub \t f %1.4e \t nrmg %1.4e \t %1.2e\n', f, nrmG, alpha);
    
    d = M.transp(xp, x, d);
    gpold = M.transp(xp,x,gp);
    orth_grad = iprod(gpold,g)/nrmG^2;
    if orth_grad >= Inf
        d = -g;
    else
    s = x - xp;
    y = g - gpold;
    nrmy = norm(y,'fro');
    gty = iprod(g, y);
    dty = iprod(y, d);
    gtd = iprod(g,d);
    sty = iprod(s,y);
    beta = gty/dty - nrmy^2/dty^2*gtd;
%     beta = gty/dty;
    beta = max(0, beta);
    
%     beta = norm(gpold,'fro')^2/nrmG^2;

    d = M.lincomb(x, -1, g, beta, d);
    end
    
    gd = iprod(d,g);
    if gd >0
        d = -d;
    end
    
%     d = -g;
    % BB step size
%     s = x - xp;
    XDiff2 = norm(s,'fro')/alpha; % (relative Xdiff2) ~ g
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
    %     if nrmG < gtol || XDiff < xtol || FDiff < ftol
%     if nrmG < gtol || XDiff < xtol || mcrit < ftol
   if nrmG < gtol
        out.msg = 'converge';
        if nrmG  < gtol, out.msg = strcat(out.msg,'_g'); end
        if XDiff < xtol, out.msg = strcat(out.msg,'_x'); end
        %         if FDiff < ftol, out.msg = strcat(out.msg,'_f'); end
        if mcrit < ftol, out.msg = strcat(out.msg,'_mf'); end
        break;
    end
    
    % BB step size
    y = g - gp;
    sy = abs(iprod(s,y));
    sig = 0;
    if sy > 0;
        sig = 1;
        if mod(iter,2)==0; alpha = (norm(s(:),'fro')^2)/sy;
        else alpha = sy/(norm(y(:),'fro')^2); end
        % safeguarding on alpha
        alpha = max(min(alpha, 1e20), 1e-20);
    end 
    % nonmonotone parameters update
    Qp = Q; Q = gamma*Qp + 1; Cval = (gamma*Qp*Cval + f)/Q;
        
end
timetoc = toc(timetic);
% out.xtg = xtg; % Lagrangian multipliers of the constraints (=2\mu)
out.XDiff2 = XDiff2; % 2-norm
out.XDiff = XDiff;
out.FDiff = FDiff;
out.mcrit = mcrit;
out.nrmG = nrmG;
out.fval = f;
out.iter = iter;
out.flag = 0;
out.t1 = T1;
out.t2 = T2;
out.time = timetoc;
if isfield(opts, 'recordFile')
    fclose(fid);
end

function a = iprod(x,y)
a = real(sum(sum(conj(x).*y)));
end

end

