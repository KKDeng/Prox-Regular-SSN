function Test_Oblique_neg_SPCA()
%% Sparse PCA on oblique manifold
%   \min_X 0.5*\| X'A'AX - D^2  \|_F^2 + lambda |X|_1, s.t. X\in Ob(n,p)
clear;
close all;
addpath('util');
addpath('solvers');
addpath (genpath('RPG_v0.2/Neg_ObliqueSPCA'))

save_root = strcat('results/oblique_neg_spca/');
if ~exist(save_root,'dir')
    mkdir(save_root);
end


save_root_res = strcat(save_root,'res/');
if ~exist(save_root_res,'dir')
    mkdir(save_root_res);
end



rng('default');
rng('shuffle');
seed = floor(rand() * 100000000);
fprintf('seed:%d\n', seed);
seed = 1;
rng(seed);

m = 50;
% m = 200;
n_set = [256;512;1024];
 n_set = 100:100:1000;
r_set = [5;15;30;25;30];   % rank
r_set = 5:5:30;   % rank


table_str = '';isplot = 1;
for id_n = 1:length(n_set)
    for id_r = 1:length(r_set)
        n = n_set(id_n);
        r = r_set(id_r);
        basename = ['spca_',num2str(n),'_',num2str(r)];
        
        A = randn(m, n);
     %    A = A - repmat(mean(A, 1), m, 1);
        A = A/norm(A,2);
        %A = A ./ repmat(sqrt(sum(A .* A)), m, 1);
        %A = A{1,1};
        [U, S, V] = svd(A, 'econ');
        PCAV = V(:, 1:r);
        %initx = PCAV;
        tmp = A * PCAV; maxvar = sum(tmp(:) .* tmp(:));
        D = diag(S(1:r, 1:r));
        Dsq = D.^2;
        lambda = 0.001;
        L = 2*svds(A,1)^2;
        PCAV(PCAV<0) = 0;
        Xinitial.main = PCAV;
        Lu = norm(Dsq)^2 * 5;
        Ll = Lu / 5;
        tol = 1e-6;
        tol = 1e-10*n*r;
        %tol = 1e-4;
        maxiter = 50000;
        
        
        
        f = struct();
        f.obj_grad = @obliqueSPCA_obj_grad;
        f.hess = @obliqueSPCA_hess;
        f.data = {A,Dsq};
        
        
        h = struct();
        h.obj  = @(x,lambda) 0;
        h.prox = @pos_oblique_neg_prox;
        h.hess = @pos_oblique_neg_hess;
        h.data = {lambda};
        
        % h.prox = @pos_oblique_neg_prox;
        % h.hess = @pos_oblique_neg_hess;
        % h.data = {lambda};
        
        % h.prox = @(x,t,lambda) sign(x).*max(abs(x)-t*lambda,0);
        % h.hess = @(x,u,t,lambda) u .*(abs(x)<t*lambda);
        % h.data = {lambda};
        
        
        
        optARNT.solver = 1; %0: proximal gradient; 1:Newton
        optARNT.record = 1;
        optARNT.gtol = tol;
        optARNT.xtol = 1e-9;
        optARNT.ftol = 1e-9;
        optARNT.solver_init = []; @ProxGDBB;
        optARNT.opts_init.record = 1;
        optARNT.opts_init.tau   = 1e-6;%1e-3
        
        optARNT.opts_init.maxit = 1000;
        optARNT.opts_init.gtol  = optARNT.gtol*1e10;
        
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
        optARNT.fun_extra = @(data) prepare_cache_ARNT(data, A,Dsq);
        optARNT.tau = 1e-1;
        optARNT.usenumstab = 0;
        optARNT.recordFile = 'test_oblique.txt';
        optARNT.maxit = 10000;
        optARNT.alpha = 1/L;
        optARNT.sub_maxit = 10;
        
         
         
         % initial solver    
%          optARNT.solver_init = @ProxGDBB;
%          optARNT.solver = 0; %0: proximal gradient; 1:Newton
%          optARNT.opts_init.maxit = 100;
%          optARNT.opts_init.ftol = 0;
%          optARNT.Ftol = -inf;
%          [x_pg, out_pg] = ssn(PCAV, f, h, optARNT);
        
         [xopt4] = neg_ARPG(Xinitial, A, Dsq, lambda, Ll, Lu, tol*1e4, maxiter, -inf);
         
         
         x_init = PCAV;  
         x_init = xopt4.main;
         
         % ssn
         optARNT.solver_init = [];
         optARNT.solver = 1; %0: proximal gradient; 1:Newton
         optARNT.opts_init.maxit = 10000;
         optARNT.Ftol = -inf;
         [x_ssn, out_ssn] = ssn(x_init, f, h, optARNT);
         
         
         % proximal gradient
         optARNT.solver_init = @ProxGDBB;
         optARNT.solver = 0; %0: proximal gradient; 1:Newton
         optARNT.opts_init.maxit = 10000;
         optARNT.opts_init.ftol = 0;
         optARNT.Ftol = out_ssn.fval;
         [x_pg, out_pg] = ssn(x_init, f, h, optARNT);

   %      Xinitial.main = x_init;
%          [xopt4, iter2, time4, fv4, nD, sparsity2, avar] = neg_ARPG(Xinitial, A, Dsq, lambda, Ll, Lu, tol, maxiter, out_ssn.fval);
%          
%          
%          
%          [xopt3, iter3, time3, fv3, nD, sparsity3, avar] = neg_AManPG(Xinitial, A, Dsq, lambda, Ll, Lu, tol, maxiter, out_ssn.fval);

        time4 = 0; fv4 = 0; time3 = 0; fv3 = 0;
       
        
        
        
        
        
        nFz_ssn = out_ssn.nFz; nrmG_ssn = out_ssn.nrmG; time_ssn = out_ssn.time; obj_ssn = out_ssn.fval;
        iter_ssn = out_ssn.iter; sub_iter_ssn = out_ssn.sub_iter; arrF_ssn = out_ssn.arrF;
        
        nFz_pg = out_pg.nFz; nrmG_pg = out_pg.nrmG; time_pg = out_pg.time; obj_pg = out_pg.fval;
        iter_pg = out_pg.iter; sub_iter_pg = out_pg.sub_iter; arrF_pg = out_pg.arrF;
        
         if isplot
             plot_obj_error(out_ssn.arrtime, out_ssn.arrF,out_ssn.arrnFz,...
                 out_pg.arrtime, out_pg.arrF,out_pg.arrnFz,iter_ssn,iter_pg,save_root);
         end
        
         
         save_path = strcat(save_root_res,basename,'.mat');
        save(save_path,'iter_ssn','sub_iter_ssn','nrmG_ssn','nFz_ssn','arrF_ssn','obj_ssn','time_ssn', 'x_ssn', 'n','r', 'lambda'...
            ,'iter_pg','sub_iter_pg','nrmG_pg','nFz_pg','arrF_pg','obj_pg','time_pg', 'x_pg');
         
        table_str = [table_str sprintf(' %d / %d /  %d &  %.3f & %.5e  &  %.3f & %.5e ', ...
            m,n,r,time_ssn,obj_ssn,time_pg,obj_pg)];
        table_str = [table_str '\\ \hline' newline];
        fprintf('-------------------------------------------------------------------------------------------------------------\n')
        fprintf('     prox-gd                      prox-2nd                      AManPG                         ARPG       \n');
        fprintf('  time      obj                time      obj                time       obj                 time       obj \n');
        fprintf('  %.3f   %.8e       %.3f   %.8e       %.3f   %.8e        %.3f   %.8e\n',time_pg,obj_pg,time_ssn,obj_ssn,time3,fv3,time4,fv4);
        fprintf('-------------------------------------------------------------------------------------------------------------\n')
        fprintf('end\n');
        
        
    end
end


disp(newline);
disp(table_str);
save_path = strcat(save_root,'spca.txt');
fid = fopen(save_path,'w+');
fprintf(fid,'%s',table_str);




    function data = prepare_cache_ARNT(data, A, Dsq)
        X = data.XP;
        
        AX = A*X;
        data.AX = AX;
        
        data.AXD = AX'*AX - diag(Dsq);
        
        
        
    end
end