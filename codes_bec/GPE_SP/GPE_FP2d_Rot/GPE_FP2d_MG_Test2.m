% function GPE_FP2d_MG_Test2
clear;
N = 5; % NDof = 2^(4+N)+1

%--------------------------------------
% beta_list = [500, 1000];
% beta_list = [100];
% beta_list = [500];
beta_list = [1000];

% init_list = {'a', 'b', 'b2', 'c', 'c2', 'd', 'd2'};
% init_list = {'TFA'};
% init_list = {'a', 'b', 'b2', 'c', 'c2', 'd', 'd2','r1','r2','r3','r4','r5','r6','r7','r8','r9','r10'};
init_list = {'r1','r2','r3','r4','r5','r6','r7','r8','r9','r10'};

% Omega_list = [0.00, 0.50, 1.00, 2.00, 2.50, 5.00];
Omega_list = [5.00];
% Omega_list = [2.00, 2.50, 5.00];

Omega_list = [0.25];
% Omega_list = [0.80];

%--------------------------------------
% Set algorithm
% alg = 'OptM';
alg = 'TR';

if strcmp(alg,'OptM')
    solver = @OptManiMulitBallGBB;
elseif strcmp(alg,'TR')
    solver = @OptManiMulitBallGBB_TR;
    opts.fun_TR = @GPE_FP2d_Func_TR;
end

%--------------------------------------
% Options for solver
tau = 1e-3;  % A:1e-3/B:0.5e-3

if strcmp(alg,'OptM')
    opts.record = 1;
    opts.tau = tau;
    opts.maxit = 4e4; % 4e4
    
    opts.gtol  = 0;
    opts.xtol  = 1e-8; % 1e-6
    opts.ftol  = 0;

    opts.optc = opts;

elseif strcmp(alg,'TR')
    opts.record = 1;
    opts.tau = 1; % regularized parameter tau    
    opts.maxit = 200; % 100 but 200 for test large Omega
    
    opts.gtol  = 0;
    opts.xtol  = 1e-5; % 1e-6 but 1e-5 for test large Omega
    opts.ftol  = 0;
    
    % Options for subsolvers
    opts.solver_init = @OptManiMulitBallGBB;
    opts.opts_init.tau   = tau;
    opts.opts_init.maxit = 100;
    opts.opts_init.gtol  = 1e-3;
    opts.opts_init.xtol  = 1e-4;
    opts.opts_init.ftol  = 1e-10;
    
    opts.solver_sub  = @OptManiMulitBallGBB;
    opts.opts_sub.tau    = tau;
    opts.opts_sub.maxit  = [50,100,200];
    % (tight setting)
%     opts.opts_sub.gtol   = 1e-8;
%     opts.opts_sub.xtol   = 1e-9;
%     opts.opts_sub.ftol   = 1e-14;
    
    % loose setting
    opts.opts_sub.gtol   = 1e-5;
    opts.opts_sub.xtol   = 1e-6;
    opts.opts_sub.ftol   = 1e-12;
%     opts.opts_sub.gtol   = 1e-3;
%     opts.opts_sub.xtol   = 1e-4;
%     opts.opts_sub.ftol   = 1e-10;
    
    % Coarse mesh
    opts.optc = opts;
    opts.optc.gtol = 1e-5;
    opts.optc.xtol = 1e-6;
    opts.optc.ftol = 1e-12;
%     opts.optc.gtol = 1e-3;
%     opts.optc.xtol = 1e-4;
%     opts.optc.ftol = 1e-10;
    
    % Coarse mesh subsolvers
    opts.optc.opts_sub.maxit = [50,100,200];
    % (tight setting)
%     opts.optc.opts_sub.gtol  = 1e-6;
%     opts.optc.opts_sub.xtol  = 1e-7;
%     opts.optc.opts_sub.ftol  = 1e-13;
    
    % loose setting
    opts.optc.opts_sub.gtol  = 1e-5;
    opts.optc.opts_sub.xtol  = 1e-6;
    opts.optc.opts_sub.ftol  = 1e-12;
%     opts.optc.opts_sub.gtol  = 1e-3;
%     opts.optc.opts_sub.xtol  = 1e-4;
%     opts.optc.opts_sub.ftol  = 1e-10;

end

%--------------------------------------
% Set multigrid
opts.mg = 1;

% append ftol
if tau==1e-3
    suffix = strcat('xtol-',num2str(opts.xtol),'-A-N-',num2str(N));
else
    suffix = strcat('xtol-',num2str(opts.xtol),'-B-N-',num2str(N));
end

%--------------------------------------
fdet = strcat('resultsT-',alg,'-',suffix);
if exist(fdet,'dir') ~= 7, mkdir(fdet); end

rdet = strcat(fdet,filesep,'records');
if exist(rdet,'dir') ~= 7, mkdir(rdet); end
recordFile = strcat(rdet,filesep,'out-record-');

ddet = strcat('dataT-',alg,'-',suffix);
if exist(ddet,'dir') ~= 7, mkdir(ddet); end

fid_E = fopen(strcat(fdet,filesep,'out-sum-energy.txt'),'a+');
fid_T = fopen(strcat(fdet,filesep,'out-sum-cpu.txt'),'a+');
fid_It = fopen(strcat(fdet,filesep,'out-sum-iter.txt'),'a+');

blen = length(beta_list);
olen = length(Omega_list);
ilen = length(init_list);

for dbeta = 1:blen
    beta = beta_list(dbeta);
    
    fprintf(fid_E, '$\\beta=%5d$ \n\n', beta);
    fprintf(fid_T, '$\\beta=%5d$ \n\n', beta);
    fprintf(fid_It,'$\\beta=%5d$ \n\n', beta);
    
    for dinit = 1:ilen
        init = init_list{dinit};
        
        fprintf(fid_E, '%4s ', init);
        fprintf(fid_T, '%4s ', init);
        fprintf(fid_It,'%4s ', init);
        
        for dOmega = 1:olen
            Omega = Omega_list(dOmega);

            % recordFile
            opts.recordFile = strcat(recordFile,'Bet-',num2str(beta), ...
                '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init,'.txt');
            opts.optc.recordFile = strcat(opts.recordFile,'-c.txt');
            
            [f,mu,xrms,yrms,Phi,data,out,X] = GPE_FP2d_MG_Exam2(beta,Omega,init,solver,opts,N);
            
            fprintf(fid_E, ' & %.8f ', f);
            fprintf(fid_T, ' & %.4f ', out.tsolve);
            fprintf(fid_It, ' & %5d ', out.iters(end));
            
            % Transform to FD-Energy for comparison
%             f_FD = GPE_FD2d_Func_chk(X,data);
%             fprintf(fid_E, '(%.8f)', f_FD);

            % Plot eigenfunction
            fig = figure(1);
            [x,y] = ndgrid(data.x,data.y);
            surf(x,y,abs(Phi).^2,'linestyle','none');
            view(2); colorbar;
            axis image;
            
            % save .fig
            fname = strcat(fdet,filesep,'Rot-FP2d-Bet-',num2str(beta), ...
                '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
            saveas(fig,strcat(fname,'.fig'));

            % save .eps
            ttext = sprintf('\\beta = %d; \\Omega = %.2f; Init = %s',beta,Omega,init);
            title(ttext,'fontsize',16); 
            print(fig, '-depsc',strcat(fname,'.eps'));

            % save .mat
            dname = strcat(ddet,filesep,'Rot-FP2d-Bet-',num2str(beta), ...
                '-Ome-',strrep(num2str(Omega,'%.2f'),'.','-'),'-Init-',init);
            save(strcat(dname,'.mat'),'f','mu','xrms','yrms','Phi','data','out','X','beta','Omega','init','solver','opts');
            
        end
        fprintf(fid_E, ' \\\\ \\hline \n');
        fprintf(fid_T, ' \\\\ \\hline \n');
        fprintf(fid_It,' \\\\ \\hline \n');
    end
    
    fprintf(fid_E, '\n');
    fprintf(fid_T, '\n');
    fprintf(fid_It,'\n');
end

fclose(fid_E);
fclose(fid_T);
fclose(fid_It);
