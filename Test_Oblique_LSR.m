
function Test_Oblique_LSR()


%% Sparse PCA on oblique manifold
%   \min_X 0.5*\| A(x.x) - b  \|_F^2 + lambda |x|_1, s.t. X\in Ob(n,1)

clear;
close all;
addpath('util');
addpath('solvers');
addpath (genpath('RPG_v0.2'))

save_root = strcat('results/oblique_LSR/');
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

n = 256;
m = 20;

 m_set = [20;30;50];
 n_set = [1000;2000;3000;4000;5000];   % rank
% m_set = 50;
 n_set = 1000:200:5000;


table_str = ''; isplot = 1;
for id_m = 1:length(m_set)
    for id_n = 6:length(n_set)
        n = n_set(id_n);
        m = m_set(id_m);
        basename = ['lsr_',num2str(m),'_',num2str(n)];
        
        A = randn(m, n);
        %A = A - repmat(mean(A, 1), m, 1);
        A = A ./ repmat(sqrt(sum(A .* A)), m, 1);
        %A = A{1,1};
        x = rand(n,1); x(1:n/2) = 0; x = x/norm(x);
        b = A*(x.*x);
        lambda = 0.01;
        
        Xinit = rand(n,1);Xinit = Xinit/norm(Xinit);
        
        
        L = svds(A,1)^2;
        Xinitial.main = Xinit;
        Lu = L * 2;
        Ll = Lu / 2;
        tol = 1e-10*n*m;
        %tol = 1e-7*n*r;
        %tol = 1e-4;
        maxiter = 100000;
        
        
        
        f = struct();
        f.obj_grad = @obliqueLSR_obj_grad;
        f.hess = @obliqueLSR_hess;
        f.data = {A,b};
        
        
        h = struct();
        h.obj  = @(x,lambda) lambda*sum(sum(abs(x)));
        h.prox = @pos_oblique_prox;
        h.hess = @pos_oblique_hess;
        h.data = {lambda};
        
        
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
        optARNT.fun_extra = @(data) prepare_cache_ARNT(data, A,b);
        optARNT.tau = 1e-1;
        optARNT.usenumstab = 0;
        optARNT.recordFile = 'test_oblique.txt';
        optARNT.maxit = 10000;
        optARNT.alpha = 1/L;
        optARNT.sub_maxit = 20;

        
              
        %Xinitial = lsr_ARPG(Xinitial, A, b, lambda, Ll, Lu, tol*1e3, maxiter, -inf);

        
        Xinitial = lsr_ARPG(Xinitial, A, b, lambda, Ll, Lu, tol*1e3, maxiter, -inf);
         
         
         
         [x_arpg, iter_arpg, time_arpg, fv_arpg, nD_arpg, sp_arpg, avar_arpg,...
             fs_arpg, Ds_arpg, ts_arpg] = lsr_ARPG(Xinitial, A, b, lambda, Ll, Lu, tol*1e-1, maxiter, -inf);
         
         optARNT.Ftol = fv_arpg;
         
         
         optARNT.solver_init = [];
         [x_ssn, out_ssn] = ssn(Xinitial.main, f, h, optARNT);
         
         optARNT.solver_init = @ProxGDBB;
         optARNT.solver = 0; %0: proximal gradient; 1:Newton
         optARNT.opts_init.maxit = 10000;
         optARNT.opts_init.ftol = 0;
         [x_pg, out_pg] = ssn(Xinitial.main, f, h, optARNT);
         
         
          [x_amapg, iter_amapg, time_amapg, fv_amapg, nD_amapg, sp_amapg, avar_amapg,...
             fs_amapg, Ds_amapg, ts_amapg] = lsr_AManPG(Xinitial, A, b, lambda, Ll, Lu, tol*1e-1, maxiter, fv_arpg);

        
%          [xopt2, iter2, time2, fv2, nD, sparsity2, avar] = lsr_RPG(Xinitial, A, b, lambda, Lu, tol, maxiter);
%           [xopt4, iter4, time4, fv4, nD, sparsity4, avar] = lsr_ARPG(Xinitial, A, b, lambda, Ll, Lu, tol, maxiter, -inf);
%  
%          optARNT.Ftol = -inf;
%         
%          [x_ssn, out_ssn] = ssn(Xinit, f, h, optARNT);
%          
%          optARNT.solver = 0; %0: proximal gradient; 1:Newton
%          [x_pg, out_pg] = ssn(Xinit, f, h, optARNT);
%        
%          [xopt3, iter3, time3, fv3, nD, sparsity3, avar] = lsr_AManPG(Xinitial, A, b, lambda, Ll, Lu, tol, maxiter, fv2);
% 
%          [xopt4, iter4, time4, fv4, nD, sparsity4, avar] = lsr_ARPG(Xinitial, A, b, lambda, Ll, Lu, tol, maxiter, fv2);
%  


        
        nFz_ssn = out_ssn.nFz; nrmG_ssn = out_ssn.nrmG; time_ssn = out_ssn.time; obj_ssn = out_ssn.fval;
        iter_ssn = out_ssn.iter; sub_iter_ssn = out_ssn.sub_iter; arrF_ssn = out_ssn.arrF;
        
        nFz_pg = out_pg.nFz; nrmG_pg = out_pg.nrmG; time_pg = out_pg.time; obj_pg = out_pg.fval;
        iter_pg = out_pg.iter; sub_iter_pg = out_pg.sub_iter; arrF_pg = out_pg.arrF;
        
        if isplot
             save_root1 = [save_root,num2str(n),'_',num2str(m),'_'];
             plot_error(out_ssn.arrtime,out_ssn.arrnFz,out_pg.arrtime,out_pg.arrnFz,...
                 ts_amapg, Ds_amapg, ts_arpg, Ds_arpg,iter_ssn,iter_pg,iter_amapg,iter_arpg,save_root1);
             plot_obj(out_ssn.arrtime,out_ssn.arrF, out_pg.arrtime,out_pg.arrF,...
                 ts_amapg, fs_amapg, ts_arpg, fs_arpg,iter_ssn,iter_pg,iter_amapg,iter_arpg,save_root1);
         end
        
        save_path = strcat(save_root_res,basename,'.mat');
        save(save_path,'iter_ssn','sub_iter_ssn','nrmG_ssn','nFz_ssn','arrF_ssn','obj_ssn','time_ssn', 'x_ssn', 'n','m', 'lambda'...
            ,'iter_pg','sub_iter_pg','nrmG_pg','nFz_pg','arrF_pg','obj_pg','time_pg', 'x_pg',...
            'x_amapg', 'iter_amapg', 'time_amapg', 'fv_amapg', 'nD_amapg', 'sp_amapg', 'avar_amapg',...
            'x_arpg', 'iter_arpg', 'time_arpg', 'fv_arpg', 'nD_arpg', 'sp_arpg', 'avar_arpg');
        
        %table_str = [table_str basename];
        table_str = [table_str sprintf(' %d / %d  &  %.3f & %.5e  &  %.3f & %.5e &  %.3f & %.5e &  %.3f & %.5e ', ...
            m,n,time_ssn,obj_ssn,time_pg,obj_pg,time_amapg,fv_amapg,time_arpg,fv_arpg)];
        table_str = [table_str '\\ \hline' newline];
        fprintf('-------------------------------------------------------------------------------------------------------------\n')
        fprintf('     prox-gd                      prox-2nd                      AManPG                         ARPG       \n');
        fprintf('  time      obj                time      obj                time       obj                 time       obj \n');
        fprintf('  %.3f   %.8e       %.3f   %.8e       %.3f   %.8e        %.3f   %.8e\n',time_pg,obj_pg,time_ssn,obj_ssn,time_amapg,fv_amapg,time_arpg,fv_arpg);
        fprintf('-------------------------------------------------------------------------------------------------------------\n')
        fprintf('end\n');
    end
end



disp(newline);
disp(table_str);
save_path = strcat(save_root,'lsr.txt');
fid = fopen(save_path,'w+');
fprintf(fid,'%s',table_str);











    function data = prepare_cache_ARNT(data, A, b)
        
        x = data.XP;
        
        
        
        data.AtAxb = A'*(A*(x.*x) - b);
        
        
        
    end
end