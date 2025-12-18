close all;
clear all;

% compare scale result(alm_result/re-scale_res) with sdpnal result (sdpnal_result/res)

%res = 'res'; % non-scale-res
res = 'oblique_neg_spca/res/'; %scale res
%res  = 'oblique_LSR/res/'; % scale  res with normS

save_root = ['../results/',res];

save = '../results/oblique_neg_spca/';
%save = '../results/oblique_LSR/';
alm_res_name = dir(save_root); 

nid = length(alm_res_name)-2;

app = 1.2;





%data_path = 'sdp_data/ncm/';



ssn = zeros(nid,7);
pg = ssn; 
table_str = '';
for i = 1:nid
    basename1 = alm_res_name(i+2).name;
    load([save_root,basename1]);
    
    
    %r = m;
    
    
    ssn(i,:) = [n,r,iter_ssn,time_ssn,obj_ssn,nFz_ssn,sub_iter_ssn/iter_ssn];
    pg(i,:) = [n,r,iter_pg,time_pg,obj_pg,nFz_pg,sub_iter_pg];
   
    
   
    
end

   
kk = 30; ii = 2;  % 筛选第ii列中的元素
jj = 1; %按照第jj列排序
mm = 4; nn = 5; %对第mm和nn列分别画图 

ssn1 = sortrows(ssn(ssn(:,ii)==kk,:),jj);
pg1 = sortrows(pg(pg(:,ii)==kk,:),jj);


lines   = {'k-' 'b--' 'r-.' 'c:' 'g-*' 'm-' 'r-'};
fig = figure(1);
clf;
plot(ssn1(:,jj),ssn1(:,mm),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
plot(pg1(:,jj),pg1(:,mm),lines{2},'LineWidth',2,'MarkerSize',3)


legend( {'ProxSSN','ProxGD'}, 'location','best');
%axis( [0 8 0 20] );
xlabel('n');
ylabel('time');
%title('The objective value compare');
set(gca,'fontsize',16);
print(fig, '-depsc2' , [save,'cpu_n_cmp_all.eps']);

    
   

A = [ssn1(:,nn),pg1(:,nn)]; 
fmin = (min(A'))';
A = A - repmat(fmin,1,size(ssn1,4));
A = A + 1e-10;

fig = figure(2);
clf;
plot(ssn1(:,jj),A(:,1),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
plot(pg1(:,jj),A(:,2),lines{2},'LineWidth',2,'MarkerSize',3)


legend( {'ProxSSN','ProxGD'}, 'location','best');
%axis( [0 inf 1e-11 1e-3] );
%ylim([1e-11 1e-2])
xlabel('n');
ylabel('$\varphi(X) - \varphi_{\min}$','fontsize', 14,'interpreter','latex');
%title('The objective value compare');
set(gca,'fontsize',16);
print(fig, '-depsc2' , [save,'obj_n_cmp_all.eps']);





for i = 1:size(ssn,1)
n,r,iter_ssn,time_ssn,obj_ssn,nFz_ssn,sub_iter_ssn
    table_str = [table_str, sprintf('%d / %d  & %.2f  & %.6f & %.2e  & %d (%.1f) & %.2f  & %.6f & %.2e  & %d ' ...
        ,[ssn(i,[1,2,4,5,6,3,7]), pg(i,[4,5,6,3])])];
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






