close all;
clear all;

% compare scale result(alm_result/re-scale_res) with sdpnal result (sdpnal_result/res)

%res = 'res'; % non-scale-res
res = 'oblique_l1_spca/res/'; %scale res
%res  = 'oblique_LSR/res/'; % scale  res with normS

save_root = ['../results/',res];

save = '../results/oblique_l1_spca/';
%save = '../results/oblique_LSR/';
alm_res_name = dir(save_root); 

nid = length(alm_res_name)-2;

app = 1.2;





%data_path = 'sdp_data/ncm/';



ssn = zeros(nid,7);
pg = ssn; amapg = ssn; arpg = ssn;
table_str = '';table_str_s = '';
for i = 1:nid
    basename1 = alm_res_name(i+2).name;
    load([save_root,basename1]);
    
    
    %r = m; % lsr
    
    
    ssn(i,:) = [n,r,iter_ssn,time_ssn,obj_ssn,nFz_ssn,sub_iter_ssn];
    pg(i,:) = [n,r,iter_pg,time_pg,obj_pg,nFz_pg,sub_iter_pg];
    amapg(i,:) = [n,r,iter_amapg,time_amapg,fv_amapg,nD_amapg,avar_amapg];
    arpg(i,:) = [n,r,iter_arpg,time_arpg,fv_arpg,nD_arpg,avar_arpg];
    
    
   
    
end
 %spca ---r
kk = 600; ii = 	1;  % 筛选第ii列中的元素
jj = 2; %按照第jj列排序

%  spca ---n
% kk = 20; ii = 2;  % 筛选第ii列中的元素
% jj = 1; %按照第jj列排序

%  lsr ---n
% kk = 30; ii = 2;  % 筛选第ii列中的元素
% jj = 1; %按照第jj列排序

mm = 4; nn = 5; %对第mm和nn列分别画图 

ssn1 = sortrows(ssn(ssn(:,ii)==kk,:),jj);
pg1 = sortrows(pg(pg(:,ii)==kk,:),jj);
amapg1 = sortrows(amapg(amapg(:,ii)==kk,:),jj);
arpg1 = sortrows(arpg(arpg(:,ii)==kk,:),jj);


lines   = {'k-' 'b--' 'r-.' 'c:' 'g-*' 'm-' 'r-'};
fig = figure(1);
clf;
plot(ssn1(:,jj),ssn1(:,mm),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
plot(pg1(:,jj),pg1(:,mm),lines{2},'LineWidth',2,'MarkerSize',3)
plot(amapg1(:,jj),amapg1(:,mm),lines{3},'LineWidth',2,'MarkerSize',3)
plot(arpg1(:,jj),arpg1(:,mm),lines{4},'LineWidth',2,'MarkerSize',3)

legend( {'ProxSSN','ProxGD','AManPG','ARPG'}, 'location','best');
%axis( [0 8 0 20] );
xlabel('p');
ylabel('time');
%title('The objective value compare');
set(gca,'fontsize',16);
print(fig, '-depsc2' , [save,'cpu_p_cmp_all.eps']);

    
   
A = [ssn1(:,nn),pg1(:,nn),amapg1(:,nn),arpg1(:,nn)]; 
fmin = (min(A'))';
A = A - repmat(fmin,1,size(ssn1,4));
A = A + 1e-10;
fig = figure(2);
clf;
semilogy(ssn1(:,jj),A(:,1),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
semilogy(pg1(:,jj),A(:,2),lines{2},'LineWidth',2,'MarkerSize',3)
semilogy(amapg1(:,jj),A(:,3),lines{3},'LineWidth',2,'MarkerSize',3)
semilogy(arpg1(:,jj),A(:,4),lines{4},'LineWidth',2,'MarkerSize',3)

legend( {'ProxSSN','ProxGD','AManPG','ARPG'}, 'location','best');
%axis( [0 inf 1e-11 1e1] );
%ylim([1e-11 inf])
xlabel('p');
ylabel('$\varphi(X) - \varphi_{\min}$','fontsize', 14,'interpreter','latex');
%title('The objective value compare');
set(gca,'fontsize',16);
print(fig, '-depsc2' , [save,'obj_p_cmp_all.eps']);





for i = 1:size(ssn,1)

    table_str = [table_str, sprintf('%d / %d & %d & %.3f  & %.5e & %.2e  & %.1f & %d & %.3f  & %.5e & %.2e  & %.1f & %d & %.3f & %.5e & %.2e  & %.1f & %d & %.3f  & %.5e & %.2e  & %.1f', ...
        [ssn(i,:), pg(i,3:end),amapg(i,3:end),arpg(i,3:end)])];
    table_str = [table_str ' \\ \hline' newline];
    
   
    
end



% print detail
newtable  = table_str;

newtable = strrep(newtable,'e-0','e-');
newtable = strrep(newtable,'e+0','e+');
newtable = strrep(newtable,'e-1','e-1');
newtable = strrep(newtable,'e+1','e+1');

save_path = strcat('result/','detail_',strrep(res,'/res/',''),'.txt');
fid = fopen(save_path,'w+');
fprintf(fid,'%s',newtable);






