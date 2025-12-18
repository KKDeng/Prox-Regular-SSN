function [f,mu,xrms,yrms,Phi,data,Out,X] = GPE_FP2d_MG_Exam2(beta,Omega,init,solver,opts,N)
% Parameters:
%     beta = 100,500,1000
%     Omega = 0.00,0.25,0.50,0.60,0.70,0.80,0.90,0.95
%     init = 'a' | 'b' | 'c' | 'd'

gamma_x = 1;
gamma_y = 1;
alpha = 1.2;
kappa = 0.3;
data.gamma_x = gamma_x;
data.gamma_y = gamma_y;
data.alpha = alpha;
data.kappa = kappa;
data.Potential = @(x,y) (1-alpha) * (gamma_x^2*x.^2+gamma_y^2*y.^2)/2 + ...
    kappa * ((gamma_x^2*x.^2+gamma_y^2*y.^2)/2).^2;
data.beta = beta;
data.Omega = Omega;
data.init = init;

% if beta==500
%     L=10;
%     if Omega==0.9, L=12; end
%     if Omega==0.95,L=14; end
% end
% if beta==1000
%     L=12;
%     if Omega==0.9, L=13.9; end
%     if Omega==0.95,L=16; end
% end
L = 12;
data.xmin = -L;
data.xmax = L;
data.ymin = -L;
data.ymax = L;

% s0==N means not to use mesh refinement technique
s0 = 0; % Coarsest Mesh

if ~isfield(opts, 'mg'), opts.mg = 1; end
if opts.mg==0, s0 = N; end

Out.tsolve = 0;
k = 1;

for s=s0:N
    
    fprintf('Mesh = %d\n',s);
    
    % Initial value
    if s==s0
        % Prepare data
        data.Nx = 2^(4+s)+1;
        data.Ny = data.Nx;
        data = GPE_FP2d_Data(data);
        
        X0 = GPE_FP2d_Init(data);
        
    else
        X = reshape(X,data.Nx-1,data.Ny-1);
        X = X([1:end,1],:);
        X = X(:,[1:end,1]);
        [x,y] = meshgrid(data.x,data.y); % meshgrid for interp

        % re-Prepare data
        data.Nx = 2^(4+s)+1;
        data.Ny = data.Nx;
        data = GPE_FP2d_Data(data);
        
        % ---- mesh refinement ----
        [xi,yi] = meshgrid(data.x,data.y);
        X0 = ipermute(interp2(x,y,permute(X,[2 1]),xi,yi),[2 1]); % permute X to meshgrid
        X0 = X0(1:end-1,1:end-1);
        
        X0 = X0(:);
        
    end

    opts_s = opts;
    if s~=N % coarse mesh
        opts_s = opts.optc;
    end
    
    [X, ~, out]= feval(solver, X0, @GPE_FP2d_Func, opts_s, data);

    % Output for TR
    Out.tsolve = Out.tsolve + out.Cputime(end);
    Out.iters(k) = out.iter;
    Out.nfes(k) = out.nfe;
    
    % Output: OptM for Good init-data
    if isfield(out,'iter_init')
        Out.iter_inits(k) = out.iter_init;
    end
    if isfield(out,'nfe_init')
        Out.nfe_inits(k) = out.nfe_init;
    end
    
    % Output: OptMs for subproblems in TR
    if isfield(out,'iter_sub')
        Out.iter_subs(k) = sum(out.iter_sub);
        Out.iter_Subs{k} = out.iter_sub;
    end
    if isfield(out,'nfe_sub')
        Out.nfe_subs(k) = sum(out.nfe_sub);
        Out.nfe_Subs{k} = out.nfe_sub;
    end
    
    feasi = norm(sqrt(dot(X,X,1))-1);
    fprintf('LSGBB: f: %14.13e, cpu: %.4f, iter: %d, nfe: %d, ||Hx||: %3.2e, feasi: %e\n\n', out.fval, Out.tsolve, out.iter, out.nfe, out.nrmG, feasi);

    k = k + 1;

end
if isfield(out,'XDiff2'), Out.XDiff2 = out.XDiff2; end
Out.XDiff = out.XDiff;
Out.FDiff = out.FDiff;
if isfield(out,'mcrit'),  Out.mcrit  = out.mcrit;  end
Out.nrmG = out.nrmG;
Out.fval = out.fval;

% Print Energy and Chemical Potential
[f,~,mu,xrms,yrms] = GPE_FP2d_Func(X,data);
Nx = data.Nx;
Ny = data.Ny;
h = data.dx*data.dy;
Phi = zeros(Nx,Ny);
Phi(1:end-1,1:end-1) = reshape(X/sqrt(h),Nx-1,Ny-1);
fprintf('Beta = %.8f\nOmega = %.8f\nInit = ''%s''\n',data.beta,data.Omega,data.init);
fprintf('Maximum_Value_Square = %.8f\n',max(abs(Phi(:)).^2));
fprintf('Energy = %.8f\nChemical_Potential = %.8f\n',f,mu);
fprintf('Xrms = %.8f\nYrms = %.8f\n\n',xrms,yrms);

% % Plot eigenfunction
% figure(1);
% [x,y] = ndgrid(data.x,data.y);
% surf(x,y,abs(Phi).^2,'linestyle','none');
% view(2); colorbar;
% axis image;
