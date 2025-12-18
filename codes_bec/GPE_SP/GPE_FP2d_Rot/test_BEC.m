function test_BEC

% specify source folder
src = '../../..';


addpath(genpath(src));

save_root = strcat([src,'/results/bec/']);
if ~exist(save_root,'dir')
    mkdir(save_root);
end


save_root_res = strcat(save_root,'res/');
if ~exist(save_root_res,'dir')
    mkdir(save_root_res);
end

N = 4; % NDof = 2^(4+N)+1
% load('/Users/xmwu/Matlab/work/GPE_SP/GPE_FP2d_Rot/__data-TR-xtol-1e-08-A-N-4/Rot-FP2d-Bet-1000-Ome-0-95-Init-c.mat')

%--------------------------------------
beta_list = [500, 1000];
% beta_list = [100];
% beta_list = [500];
beta_list = 500:100:1000;
beta_list = 200:100:1000;
init_list = {'a', 'b'};%, 'b2', 'c', 'c2', 'd', 'd2'};
init_list = {'d','c2'};
% init_list = {X};

Omega_list = [0.25, 0.25, 0.50, 0.60, 0.70, 0.80, 0.9, 0.95];
%Omega_list = [0.25, 0.9, 0.95];
% Omega_list = [0.95];
 Omega_list = [0.0 0.1 0.25]; % 'd', 'c'
% Omega_list = [0.00, 0.25, 0.50, 0.60, 0.70, 0.80];

init_str = 'd';
%init_str = 'c';



%% step 2 -----------------------------
% solve the problem

seed = 2012345; rng('default')
fprintf('seed: %d\n', seed);
rand('state',seed); randn('state',seed^2);
table_str = '';
blen = length(beta_list);
olen = length(Omega_list);
ilen = length(init_list);

fid  = 1;%fopen(strcat(src,filesep, 'results/bec/0516-6_res_bec.txt'), 'w+');
isplot = 1;
for dbeta = 1:blen
    beta = beta_list(dbeta);
    
    for dinit = 1:ilen
        init = init_list{dinit};
        
        for dOmega = 1:olen
            Omega = Omega_list(dOmega);
            
            name = strcat('Rot-FP2d-Bet-',num2str(beta), ...
                '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
            
            fprintf(fid,strcat(name,'-N-',num2str(N)));
            fprintf(fid,'\n');
            
            gamma_x = 1;
            gamma_y = 1;
            
            % potenial 1
            alpha = 1.2;
            kappa = 0.3;
            data.gamma_x = gamma_x;
            data.gamma_y = gamma_y;
            data.alpha = alpha;
            data.kappa = kappa;
            data.Potential = @(x,y) (1-alpha) * (gamma_x^2*x.^2+gamma_y^2*y.^2)/2 + ...
                kappa * ((gamma_x^2*x.^2+gamma_y^2*y.^2)/2).^2;
            
            %   potenial 2
            %             data.gamma_x = gamma_x;
            %             data.gamma_y = gamma_y;
            %             data.Potential = @(x,y) (gamma_x^2*x.^2+gamma_y^2*y.^2)/2;
            
            data.beta = beta;
            data.Omega = Omega;
            data.init = init;
            
            if beta==500
                L=10;
                if Omega==0.9, L=12; end
                if Omega==0.95,L=14; end
                
            end
            if beta>=1000
                L=12;
                if Omega==0.9, L=14; end
                if Omega==0.95,L=16; end
            else
                L=10;
                if Omega==0.9, L=12; end
                if Omega==0.95,L=14; end
            end
            data.xmin = -L;
            data.xmax = L;
            data.ymin = -L;
            data.ymax = L;
            
            s0=N; %means not to use mesh refinement technique
            s0 = 0; % Coarsest Mesh
            
            % set the intial iter. no.
           tsolve_ssn = [];tsolve_pg = [];
            tsolve_ARNT = []; iters_ARNT = []; iters_in_ARNT = [];
            
            
            for s = s0:N
                
                fprintf('Mesh = %d\n',s);
                
                
                
                
                
%                 if exist('RandStream','file')
%                     RandStream.setGlobalStream(RandStream('mt19937ar','seed',seed));
%                 else
%                     rand('state',seed); randn('state',seed);
%                 end
                % M = spherecomplexfactory((data.Nx - 1)^2);
                opts.hess = @hess;
                opts.grad = [];
                opts.record = 0;
                opts.xtol = 0;1e-6;
                opts.ftol = 0;1e-8;0;
                opts.gtol = 1e-4;
                opts.maxit = 500;
                
                opts.fun_TR = [];
                opts.fun_extra = @fun_extra;
                opts.opts_init.record = 0;
                opts.solver_init = @OptManiMulitBallGBB;
                opts.opts_init.tau   = 1e-3;
                opts.opts_init.maxit = 2000;
                opts.opts_init.gtol  = opts.gtol*1e3; %1e-6;
                opts.opts_init.xtol  = opts.xtol*1e2;
                opts.opts_init.ftol  = opts.ftol*1e2;
                opts.opts_sub.record = 0;
                opts.solver_sub  = @RNewton;
                %                     opts.solver_sub  = @subsolver;
                %         opts.solver_sub  = @solver_sub;
                opts.opts_sub.tau    = 1e-3;
                opts.opts_sub.maxit  = [100,150,200,300,500];
                %         opts.opts_sub.maxit  = [100,300,400,800,1000];
                %         opts.opts_sub.maxit  = [200,200,500,800,1000];
                %         opts.opts_sub.maxit  = [100,100,100,200,200];
                %         dim = M.dim();
                %         opts.opts_sub.maxit = [dim,dim,dim,dim,dim];
                opts.opts_sub.gtol   = opts.gtol*1e0;
                opts.opts_sub.xtol   = opts.xtol*1e0;
                opts.opts_sub.ftol   = opts.ftol*1e0;
                opts.fun_TR = [];
                opts.tau = 10;
                opts.record = 1;
                opts.theta = 1;
                %         profile viewer on
                
               % recordname = strcat(src, filesep, 'record', filesep,'Bet-',num2str(beta), ...
               %     '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init_str,'.txt');
                %                     opts.recordFile = recordname;
                %                     opts.opts_init.recordFile = opts.recordFile;
                %                     opts.opts_sub.recordFile = opts.recordFile;
                
                % Coarse mesh
                opts.optc = opts;
                opts.optc.gtol = 1e-5;1e-6;
                opts.optc.xtol = 0;1e-5;
                opts.optc.ftol = 0;1e-8;1e-12;
                opts.optc.theta = 1;
                %     opts.optc.gtol = 1e-3;
                %     opts.optc.xtol = 1e-4;
                %     opts.optc.ftol = 1e-10;
                opts.optc.maxit = 200;
                
                opts.recordFile = 0; %strcat(src, filesep, 'record', filesep, 'Bet-',num2str(beta), ...
                %  '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init,'.txt');
                opts.optc.recordFile = 0;%strcat(opts.recordFile,'-c.txt');
                opts.optc.recordFile = 0;%opts.recordFile;
                
                if s~=N
                    opts_s = opts.optc;
                else
                    opts_s = opts;
                end
                
                % Initial value
                if s==s0
                    % Prepare data
                    data.Nx = 2^(2+s)+1;
                    data.Ny = data.Nx;
                    data = GPE_FP2d_Data(data);
                    
                    X0 = GPE_FP2d_Init(data);
                    
                else
                    data.Nx = 2^(2+s-1)+1;
                    data.Ny = data.Nx;
                    data = GPE_FP2d_Data(data);
                    
                    X = x_ARNT;
                    X = reshape(X,data.Nx-1,data.Ny-1);
                    X = X([1:end,1],:);
                    X = X(:,[1:end,1]);
                    [x,y] = meshgrid(data.x,data.y); % meshgrid for interp
                    
                    % re-Prepare data
                    data.Nx = 2^(2+s)+1;
                    data.Ny = data.Nx;
                    data = GPE_FP2d_Data(data);
                    
                    % ---- mesh refinement ----
                    [xi,yi] = meshgrid(data.x,data.y);
                    X0 = ipermute(interp2(x,y,permute(X,[2 1]),xi,yi),[2 1]); % permute X to meshgrid
                    X0 = X0(1:end-1,1:end-1);
                    
                    X0 = X0(:);
                end
                
                M = spherecomplexfactory((data.Nx - 1)^2);
                opts_s.gtol = 1e-1; [X0, ~, out_ARNT] = arnt(X0, @fun, M, opts_s); opts_s.gtol = 1e-6;
                %                     [a,b] = fun(X0); norm(b - real(sum(conj(X0).*b))*X0)
                %                     xf = X0 - 0.01*b;  norm(X0 - xf/norm(xf))
                % profile on
                t = tic; [x_ARNT, ~, out_ARNT] = arnt(X0, @fun, M, opts_s); time = toc(t); %profile viewer
                tsolve_ARNT = [tsolve_ARNT time];
                
                % load(strcat('results/arnt-',name), 'out_ARNT', 'tsolve_ARNT');
                OutIter_ARNT = out_ARNT.iter;
                InnerIter_ARNT = sum(out_ARNT.iter_sub);
                nfe_ARNT = out_ARNT.nfe;
                f_ARNT = out_ARNT.fval;
                nrmG_ARNT = out_ARNT.nrmG;
                % tsolve_ARNT = out_ARNT.time;
                
                iters_ARNT = [iters_ARNT out_ARNT.iter];
                iters_in_ARNT = [iters_in_ARNT InnerIter_ARNT];
                
%                 fprintf('ARNT|  f: %8.6e, nrmG: %2.1e, cpu: %4.2f, OutIter: %3d, InnerIter: %4d, nfe: %4d,\n',...
%                     f_ARNT, nrmG_ARNT, time, OutIter_ARNT, InnerIter_ARNT, nfe_ARNT);
%                 if s == N
%                     fprintf(fid,'ARNT & %14.8e &%4d(%4.0f) & \t %1.1e & \t %1.1e  &\t %8.1f \\\\ \\hline \n', f_ARNT, OutIter_ARNT, InnerIter_ARNT/OutIter_ARNT, nrmG_ARNT, out_ARNT.XDiff, sum(tsolve_ARNT));
%                     save(strcat(src,'/results/bec/arntl9-ref-mod8-',name), 'iters_ARNT','InnerIter_ARNT','x_ARNT','out_ARNT', 'tsolve_ARNT');
%                     
%                     
%                 end
                
                
                
                
                
                f = struct();
                f.obj_grad = @fun;
                f.hess = @hess;
                f.data = {};
                
                
                hh = struct();
                hh.obj  = @(x) 0;
                hh.prox = @(x,t) x/norm(x);
                hh.hess = @bec_oblique_hess;
                hh.data = {};
                
                
                
                
                
                
                optARNT.solver = 1; %0: proximal gradient; 1:Newton
                optARNT.record = 1;
                optARNT.gtol = 1e-5;
                optARNT.xtol = 1e-9;
                optARNT.ftol = 1e-9;
                optARNT.solver_init = []; @ProxGDBB;
                optARNT.opts_init.record = 1;
                optARNT.opts_init.tau   = 1e-6;%1e-3
                
                optARNT.opts_init.maxit = 100;
                optARNT.opts_init.gtol  = optARNT.gtol*1e2;
                
                optARNT.opts_init.xtol  = optARNT.xtol*1e-2;
                optARNT.opts_init.ftol  = optARNT.ftol*1e-2;
                optARNT.opts_init.alpha = 1/L;
                optARNT.solver_sub  = @RNewton;
                optARNT.opts_sub.record = 1;
                optARNT.opts_sub.maxitvec  = [100,110,120,150,150];
                %optARNT.opts_sub.maxitvec  = [20,25,30,30,30];
                optARNT.opts_sub.gtol   = optARNT.gtol*1e10;
                optARNT.opts_sub.xtol   = optARNT.xtol*1e0;
                optARNT.opts_sub.ftol   = optARNT.ftol*1e0;
                optARNT.fun_TR = @fun_sub;
                optARNT.fun_extra = @fun_extra;
                optARNT.tau = 1e-1;
                optARNT.usenumstab = 0;
                optARNT.recordFile = 'test_oblique.txt';
                optARNT.maxit = 500;
                optARNT.alpha = 1/L;
                optARNT.sub_maxit = 200;
                optARNT.proj = @normalize_columns;
                %optARNT.t = 0.01;  work for omega = 0.25;
                optARNT.t = 1e-2;
                optARNT.nu = 2;
                
                
                % ssn
                optARNT.solver_init = [];
                optARNT.solver = 1; %0: proximal gradient; 1:Newton
                optARNT.opts_init.maxit = 10000;
                optARNT.Ftol = -inf;
                % profile on
                [x_ssn, out_ssn] = ssn(X0, f, hh, optARNT);
                tsolve_ssn = [tsolve_ssn out_ssn.time];
                %profile viewer
                
                % proximal gradient
                optARNT.solver_init = @ProxGDBB;
                optARNT.solver = 0; %0: proximal gradient; 1:Newton
                optARNT.opts_init.maxit = 1000;
                optARNT.opts_init.ftol = 0;
                optARNT.Ftol = -inf;
                [x_pg, out_pg] = ssn(X0, f, hh, optARNT);
                tsolve_pg = [tsolve_pg out_pg.time];
                 
                
            end
            
            
            nFz_ssn = out_ssn.nFz; nrmG_ssn = out_ssn.nrmG; time_ssn = sum(tsolve_ssn); obj_ssn = out_ssn.fval;
            iter_ssn = out_ssn.iter; sub_iter_ssn = out_ssn.sub_iter; arrF_ssn = out_ssn.arrF;
            
            nFz_pg = out_pg.nFz; nrmG_pg = out_pg.nrmG; time_pg = sum(tsolve_pg); obj_pg = out_pg.fval;
            iter_pg = out_pg.iter; sub_iter_pg = out_pg.sub_iter; arrF_pg = out_pg.arrF;
            save_path = strcat(save_root_res,name,'.mat');
            
            
            
%             if isplot
%                 save_root1 = [save_root,num2str(beta),'_',num2str(Omega),'_'];
%                 plot_error(out_ssn.arrtime,out_ssn.arrnFz,out_pg.arrtime,out_pg.arrnFz,...
%                     ts_amapg, Ds_amapg, ts_arpg, Ds_arpg,iter_ssn,iter_pg,iter_amapg,iter_arpg,save_root1);
%                 plot_obj(out_ssn.arrtime,out_ssn.arrF, out_pg.arrtime,out_pg.arrF,...
%                     ts_amapg, fs_amapg, ts_arpg, fs_arpg,iter_ssn,iter_pg,iter_amapg,iter_arpg,save_root1);
%             end
            
            
            save(save_path,'iter_ssn','sub_iter_ssn','nrmG_ssn','nFz_ssn','arrF_ssn','obj_ssn','time_ssn', 'x_ssn', 'Omega','beta'...
                ,'iter_pg','sub_iter_pg','nrmG_pg','nFz_pg','arrF_pg','obj_pg','time_pg', 'x_pg','iters_ARNT','InnerIter_ARNT','x_ARNT','out_ARNT', 'tsolve_ARNT', 'tsolve_pg', 'tsolve_ssn');
            
            table_str = [table_str sprintf(' %d / %.2f / %s &  %.3f & %.8f & %d (%.1f) &    %.3f & %.8f & %d &   %.3f & %.8f & %d (%.1f)', ...
                beta,Omega,init,time_ssn,obj_ssn,iter_ssn, sub_iter_ssn/iter_ssn,time_pg,obj_pg,iter_pg,sum(tsolve_ARNT),f_ARNT,OutIter_ARNT, InnerIter_ARNT/OutIter_ARNT)];
            table_str = [table_str '\\ \hline' newline];
            fprintf('-------------------------------------------------------------------------------------------------------------\n')
            fprintf('     prox-gd                      prox-2nd                     ARNT       \n');
            fprintf('  time      obj                time      obj                time       obj    \n');
            fprintf('  %.3f   %.8e       %.3f   %.8e       %.3f   %.8e        %.3f   %.8e \n',time_pg,obj_pg,time_ssn,obj_ssn,sum(tsolve_ARNT),f_ARNT);
            fprintf('\n-------------------------------------------------------------------------------------------------------------\n')
            fprintf('end\n');
        end
    end
end

disp(newline);
disp(table_str);
save_path = strcat(save_root,'bec.txt');
fid = fopen(save_path,'w+');
fprintf(fid,'%s',table_str);

    function X = normalize_columns(X)
    norms = sqrt(sum(real(X).^2 + imag(X).^2, 1));
    X = bsxfun(@times, X, 1./norms);
    end
    
    
    function [f, g] = fun(X, ~)
    
    h = data.dx*data.dy;
    V = data.V;
    
    % Energy Function and Gradient in 1d
    % f = E(Phi)
    %   = (Phi,-Lap/2*Phi) + (Phi,V*Phi) + (|Phi|^4,1)*beta/2
    %     - (Phi,Lz*Phi)*Omega
    %
    % Let Phi = X/sqrt(h), then
    % f = E(X)
    %   = <X,-Lap/2*X> + <X,V*X> + <|X|^4,1>*beta/2/h
    %     - Omega*<X,Lz*X>
    %   = <Xs,lam2*Xs>/N + <X,V*X> + <|X|^4,1>*beta/2/h
    %     - Omega*[x*<Xsy,lamy*Xsy>/Ny - y*<Xsx,lamx*Xsx>/Nx]
    % g = G(X)
    %   = ifft(lam2*Xs) + V*X + |X|^2*X
    %     - Omega*[x*ifft(lamy*Xsy) - y*ifft(lamx*Xsx)]
    %
    
    Nx = data.Nx-1;
    Ny = data.Ny-1;
    Lx = data.xmax-data.xmin;
    Ly = data.ymax-data.ymin;
    
    x = data.x(1:end-1);
    y = data.y(1:end-1).';
    lamx = ([0:Nx/2-1, -Nx/2:-1]).'.*(2*pi/Lx);
    lamy = ([0:Ny/2-1, -Ny/2:-1]).*(2*pi/Ly);
    
    Xmat = reshape(X,Nx,Ny);
    Xsx = fft(Xmat,[],1);
    Xsy = fft(Xmat,[],2);
    
    lam2Xsx = bsxfun(@times,lamx.^2/2,Xsx);
    lam2Xsy = bsxfun(@times,lamy.^2/2,Xsy);
    lamXsx = bsxfun(@times,lamx,Xsx);
    lamXsy = bsxfun(@times,lamy,Xsy);
    VX = V.*X;
    
    f = sum(dot(Xsx,lam2Xsx,1))/Nx ...
        + sum(dot(Xsy,lam2Xsy,2))/Ny ...
        + X'*VX + sum(abs(X).^4)*beta/2/h ...
        - Omega*(sum(x.*dot(Xsy,lamXsy,2))/Ny...
        - sum(y.*dot(Xsx,lamXsx,1))/Nx);
    f = real(f);
    
    if nargout > 1
        g = ifft(lam2Xsx,[],1) + ifft(lam2Xsy,[],2) ...
            - Omega*(bsxfun(@times,x,ifft(lamXsy,[],2)) ...
            - bsxfun(@times,y,ifft(lamXsx,[],1)));
        g = 2*(g(:) + VX) + abs(X).^2.*X*(2*beta/h);
        %g = -g;
    end
    end
    
    
    
    function store = fun_extra(store)
    
    XP = store.XP;
    store.XSP = abs(XP).^2;
    end
    
    function hU = hess(X, U, store)
    
    V = data.V;
    h = data.dx*data.dy;
    
    XP = X;
    
    Nx = data.Nx-1;
    Ny = data.Ny-1;
    Lx = data.xmax-data.xmin;
    Ly = data.ymax-data.ymin;
    
    x = data.x(1:end-1);
    y = data.y(1:end-1).';
    
    
    lamx = ([0:Nx/2-1, -Nx/2:-1]).'.*(2*pi/Lx);
    lamy = ([0:Ny/2-1, -Ny/2:-1]).*(2*pi/Ly);
    
    Xmat = reshape(U,Nx,Ny);
    Xsx = fft(Xmat,[],1);
    Xsy = fft(Xmat,[],2);
    
    lam2Xsx = bsxfun(@times,lamx.^2/2,Xsx);
    lam2Xsy = bsxfun(@times,lamy.^2/2,Xsy);
    lamXsx = bsxfun(@times,lamx,Xsx);
    lamXsy = bsxfun(@times,lamy,Xsy);
    VU = V.*U;
    
    
    XSP = store.XSP;
    XtU = real((conj(XP).*U));
    
    hU = ifft(lam2Xsx,[],1) + ifft(lam2Xsy,[],2) ...
        - Omega*(bsxfun(@times,x,ifft(lamXsy,[],2)) ...
        - bsxfun(@times,y,ifft(lamXsx,[],1)));
    hU = hU(:) + VU;
    
    hU = 2*hU + (XSP.*U + 2*XtU.*XP)*(2*beta/h) + store.sigma*U;
    
    end
    
    
    
    function hU = hess1(X, U, store)
    
    V = data.V;
    h = data.dx*data.dy;
    
    XP = X;
    
    Nx = data.Nx-1;
    Ny = data.Ny-1;
    Lx = data.xmax-data.xmin;
    Ly = data.ymax-data.ymin;
    
    x = data.x(1:end-1);
    y = data.y(1:end-1).';
    
    
    lamx = ([0:Nx/2-1, -Nx/2:-1]).'.*(2*pi/Lx);
    lamy = ([0:Ny/2-1, -Ny/2:-1]).*(2*pi/Ly);
    
    Xmat = reshape(U,Nx,Ny);
    Xsx = fft(Xmat,[],1);
    Xsy = fft(Xmat,[],2);
    
    lam2Xsx = bsxfun(@times,lamx.^2/2,Xsx);
    lam2Xsy = bsxfun(@times,lamy.^2/2,Xsy);
    lamXsx = bsxfun(@times,lamx,Xsx);
    lamXsy = bsxfun(@times,lamy,Xsy);
    VU = V.*U;
    
    
    XSP = store.XSP;
    XtU = real((conj(XP).*U));
    
    hU = ifft(lam2Xsx,[],1) + ifft(lam2Xsy,[],2) ...
        - Omega*(bsxfun(@times,x,ifft(lamXsy,[],2)) ...
        - bsxfun(@times,y,ifft(lamXsx,[],1)));
    hU = hU(:) + VU;
    
    hU = 2*hU + (XSP.*U + 2*XtU.*XP)*(2*beta/h) + store.sigma*U;
    
    end
    
end
