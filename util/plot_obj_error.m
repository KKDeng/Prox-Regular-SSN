function plot_obj_error(ssn_time,fs_ssn, ssn_error,pg_time,fs_pg, pg_error, iter1,iter2,save_root)

colors  = ['m' 'b' 'r' 'c' 'k' 'g' 'y'];
lines   = [':' '-' '-.' '--','-','--',':'];
markers = ['x' '*' 's' 'd' 'v' '^' 'yo'];
lines   = {'k-' 'b--' 'r-.' 'c:' 'g-*' 'm-' 'r-'};


fsmin = min([fs_ssn(1:iter1); fs_pg(1:iter2)]);
fs_pg = fs_pg - fsmin + 1e-10; fs_ssn = fs_ssn - fsmin+1e-10;  

if fs_ssn(iter1) == 0
    fs_ssn(iter1) = fs_ssn(iter1) + 1e-14;
end
if fs_pg(iter2) == 0
    fs_pg(iter2) = fs_pg(iter2) + 1e-14;
end



fig = figure(1);
clf;
semilogy(ssn_time(1:iter1),fs_ssn(1:iter1),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
semilogy(pg_time(1:iter2),fs_pg(1:iter2),lines{2},'LineWidth',2,'MarkerSize',3)
legend( {'ProxSSN','ProxGD'}, 'location','best');
%axis( [0 1.2*max(pg_time) 0 0.8*max(log(pg_error))] );
xlabel('time elapsed (sec)');
ylabel('$\varphi(X) - \varphi_{\min}$','fontsize', 14,'interpreter','latex');
%title('The objective value compare');
set(gca,'fontsize',16);
print(fig, '-depsc2' , [save_root,'cpu_obj_cmp_all.eps']);



fig = figure(2);
clf;
plot(ssn_time(1:iter1),log10(ssn_error(1:iter1)),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
plot(pg_time([1:20,21:50:iter2,iter2]),log10(pg_error([1:20,21:50:iter2,iter2])),lines{2},'LineWidth',2,'MarkerSize',3)
legend( {'ProxSSN','ProxGD'}, 'location','best');
%axis( [0 1.2*max(pg_time) 0 0.8*max(log(pg_error))] );
xlabel('time elapsed (sec)');
ylabel('relative error');
%title('The objective value compare');
set(gca,'fontsize',16);
print(fig, '-depsc2' , [save_root,'cpu_error_cmp_all.eps']);
