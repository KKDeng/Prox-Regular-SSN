% function GPE_FP2d_Test_post
clear;
s1 = 1;
s2 = 500;

%--------------------------------------
beta_list = [100];
Omega_list = [0.95];
init_list = {'b2'};
algdir_list = {'TR-A'};

% beta_list = [500];
% Omega_list = [0.95];
% init_list =  {'c2'};
% algdir_list = {'TR-B'};

% beta_list = [1000];
% Omega_list = [0.95];
% init_list =  {'b'};
% algdir_list = {'TR-A'};

%--------------------------------------
% Set algorithm
alg = 'OptM';
% alg = 'TR';

if strcmp(alg,'OptM')
    solver = @OptManiMulitBallGBB;
elseif strcmp(alg,'TR')
    solver = @OptManiMulitBallGBB_TR;
    opts.fun_TR = @GPE_FP2d_Func_TR;
end

%--------------------------------------
% Options for solver
opts.gtol  = 0;
opts.xtol  = 0;
opts.ftol  = 0;
tau = 1e-3; % A:1e-3/B:0.5e-3
if strcmp(alg,'OptM')
    opts.record = 1;
    opts.tau = tau;
    opts.maxit = 10000;

elseif strcmp(alg,'TR')
    opts.record = 1;
    opts.tau = 1; % regularized parameter tau    
    opts.maxit = 1000;
    
    % Options for subsolvers
    opts.solver_init = @OptManiMulitBallGBB;
    opts.opts_init.tau   = tau;
    opts.opts_init.maxit = 100;
    opts.opts_init.gtol  = 1e-6;
    opts.opts_init.xtol  = 1e-6;
    opts.opts_init.ftol  = 0;
    
    opts.solver_sub  = @OptManiMulitBallGBB;
    opts.opts_sub.tau    = tau;
    opts.opts_sub.maxit  = [50,100,200];
    opts.opts_sub.gtol   = 1e-8;
    opts.opts_sub.xtol   = 1e-8;
    opts.opts_sub.ftol   = 0;
end

%--------------------------------------
% Set multigrid
% opts.mg = 1;

% append ftol
suffix = strcat('ftol-',num2str(opts.ftol));

%--------------------------------------
fdet = strcat('i-results-',alg,'-',suffix);
if exist(fdet,'dir') ~= 7, mkdir(fdet); end

rdet = strcat(fdet,filesep,'records');
if exist(rdet,'dir') ~= 7, mkdir(rdet); end
recordFile = strcat(rdet,filesep,'out-record-');

ddet = strcat('i-data-',alg,'-',suffix);
if exist(ddet,'dir') ~= 7, mkdir(ddet); end

fid_E = fopen(strcat(fdet,filesep,'out-sum-energy.txt'),'a+');
fid_T = fopen(strcat(fdet,filesep,'out-sum-cpu.txt'),'a+');
fid_It = fopen(strcat(fdet,filesep,'out-sum-iter.txt'),'a+');

olen =  length(Omega_list);

for dOmega = 1:olen
    beta = beta_list(dOmega);
    Omega = Omega_list(dOmega);
    init = init_list{dOmega};
    algdir = algdir_list{dOmega};
    
    fprintf(fid_E, '$\\beta=%5d$, $\\Omega=%.2f$, init=%4s \n', beta,Omega,init);
    fprintf(fid_T, '$\\beta=%5d$, $\\Omega=%.2f$, init=%4s \n', beta,Omega,init);
    fprintf(fid_It,'$\\beta=%5d$, $\\Omega=%.2f$, init=%4s \n', beta,Omega,init);
    
    % ==== Load Initial Data ====
    for s = s1:s2
        if s==1
            dname = strcat('data-',algdir,num2str(beta),'-ftol-1e-13',filesep,'Rot-FP2d-Bet-',num2str(beta), ...
                '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
            load(strcat(dname,'.mat'),'X','data');
        else
            dname = strcat(ddet,filesep,'Rot-FD2d-Bet-',num2str(beta), ...
                '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
            load(strcat(dname,'-',num2str(s-1),'.mat'),'X','data');
        end
        
        % recordFile
        opts.recordFile = strcat(recordFile,'Bet-',num2str(beta), ...
            '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init,'-',num2str(s),'.txt');

        ts = tic;
        [f,mu,xrms,yrms,Phi,data,out,X] = GPE_FP2d_Exam_post(X, data, solver, opts);
        tsolve = toc(ts);
        
        fprintf(fid_E, ' & %.8f ', f);
        fprintf(fid_T, ' & %.4f ', out.tsolve);
        fprintf(fid_It,' & %5d ', out.iter);
        
        % Transform to FD-Energy for comparison
        %     f_FD = GPE_FD2d_Func_chk(X,data);
        %     fprintf(fid_E, '(%.8f)', f_FD);
        
        % Plot eigenfunction
        fig = figure(1);
        [x,y] = ndgrid(data.x,data.y);
        surf(x,y,abs(Phi).^2,'linestyle','none');
        view(2); colorbar; colormap('jet');
        axis image;
        
        % save .fig
        fname = strcat(fdet,filesep,'Rot-FP2d-Bet-',num2str(beta), ...
            '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
        saveas(fig,strcat(fname,'-',num2str(s),'.fig'));
        
        % save .eps
        ttext = sprintf('\\beta = %d; \\Omega = %.2f; Init = %s',beta,Omega,init);
        title(ttext,'fontsize',16);
        print(fig, '-depsc',strcat(fname,'-',num2str(s),'.eps'));
        
        % save .mat
        dname = strcat(ddet,filesep,'Rot-FD2d-Bet-',num2str(beta), ...
            '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
        save(strcat(dname,'-',num2str(s),'.mat'),'f','mu','xrms','yrms','Phi','data','out','X','beta','Omega','init','solver','opts','tsolve');

    end
    
    fprintf(fid_E, '\n\n');
    fprintf(fid_T, '\n\n');
    fprintf(fid_It,'\n\n');
end

fclose(fid_E);
fclose(fid_T);
fclose(fid_It);
