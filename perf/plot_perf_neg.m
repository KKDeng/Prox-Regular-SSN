%%plot_perf

close all;
clear all;
% name1 = 'oblique_l1_spca/';
 name1 = 'oblique_neg_spca/';
 
 data_dir = ['../results/',name1,'res/'];
 alm_name = dir(data_dir);

%-------------------------------------------------------------------------

figpath =  'result/';
name = strrep(name1,'/','');



%% 2018-07-version 

solver_range = {'ProxSSN','ProxGD'};
colname_range = {'ProxSSN','ProxGD'};

%   solver_range = {'MIALM','ManPG','ManPG-adap','SOC','PAMAL','Rsub'};
%  colname_range = {'MIALM','ManPG','ManPG-adap','SOC','PAMAL','Rsub'};


ind = 1:length(alm_name)-2;

perf_fig = {'relative-obj' ,'time'};
perf_fig_name = { '$\varphi(X) - \varphi_{\min}$','time'};
perf_id = 1:2;
suffix = '_mod';
nd = length(solver_range);  % ALSDP + ALSDP_gradient
%nd = 2;  % only ALSDP
nind = length(ind);  
nperf = length(perf_fig);
TTall = zeros(nind,nd,nperf);

%cd(datapath)
for k = 1:nind
    file = [data_dir,alm_name(k+2).name];        
    out = load(file);
    for j = 1:nd
        switch j
            case 1
                obj = out.obj_ssn;  time = out.time_ssn;      
           case 2
                obj = out.obj_pg;  time = out.time_pg; 
           case 3
                obj = out.fv_amapg;  time = out.time_amapg; 
           case 4
                obj = out.fv_amapg;  time = out.time_arpg; 
        end
       
        TTall(k,j,1) = obj;

        TTall(k,j,2) = time;
        
    end
    fmin = min(TTall(k,:,1));
    TTall(k,:,1) = TTall(k,:,1) - fmin + 1e-10;
end

%cd(current_path)
% hold on
% for i=1:7
%     
%     plot(ind,TTall(:,i,1));
%     
% end


for fidx = 1: length(perf_fig)

    TT = TTall(:,:,fidx);
    
    fig = figure(fidx);
    if strcmp(name1,'cms/')
        if fidx == 1
            perf(TT,1,2);
        else
            perf(TT,1,2);
        end
    else
        if fidx == 1
            perf(TT,1,exp(1));
        else
            perf(TT,1,exp(1));
        end
    end
    
    %if fidx == 2; xlim([0,6]); end
    %if fidx == 4; xlim([0,2]); end
    legend( colname_range, 'location','southeast');
    xlabel('not more than 2^x times worse than the best');
    ylabel('ratio of problems');
    title(sprintf('%s',perf_fig_name{fidx}),'interpreter','latex');
    set(gca,'fontsize',15)
    print(fig , '-depsc2', strcat(figpath,name, '_perf_cmp_',perf_fig{fidx},'.eps'));
            
end

return
