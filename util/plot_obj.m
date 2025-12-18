function plot_obj(ts_ssn,fs_ssn, ts_pg,fs_pg, ts_amapg, fs_amapg, ts_arpg, fs_arpg,iter1,iter2,iter3,iter4,save_root)

colors  = ['m' 'b' 'r' 'c' 'k' 'g' 'y'];
lines   = [':' '-' '-.' '--','-','--',':'];
markers = ['x' '*' 's' 'd' 'v' '^' 'yo'];
lines   = {'k-' 'b--' 'r-.' 'c:' 'g-*' 'm-' 'r-'};

fsmin = min([fs_ssn(iter1), fs_pg(iter2), fs_amapg(iter3), fs_arpg(iter4)]);
fs_pg = fs_pg - fsmin; fs_ssn = fs_ssn - fsmin;  fs_amapg = fs_amapg - fsmin; fs_arpg = fs_arpg - fsmin;
if fs_ssn(iter1) == 0
    fs_ssn(iter1) = fs_ssn(iter1) + 1e-14;
end
if fs_pg(iter2) == 0
    fs_pg(iter2) = fs_pg(iter2) + 1e-14;
end
if fs_amapg(iter3) == 0
    fs_amapg(iter3) = fs_amapg(iter3) + 1e-14;
end
if fs_arpg(iter4) == 0
    fs_arpg(iter4) = fs_arpg(iter4) + 1e-14;
end



fig = figure(3);
clf;
semilogy(ts_ssn(1:iter1),fs_ssn(1:iter1),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
semilogy(ts_pg(1:iter2),fs_pg(1:iter2),lines{2},'LineWidth',2,'MarkerSize',3)
semilogy(ts_amapg(1:iter3),fs_amapg(1:iter3),lines{3},'LineWidth',2,'MarkerSize',3)
semilogy(ts_arpg(1:iter4),fs_arpg(1:iter4),lines{4},'LineWidth',2,'MarkerSize',3)

legend( {'ProxSSN','ProxGD','AManPG','ARPG'}, 'location','best');
%axis( [0 8 0 20] );
xlabel('time elapsed (sec)');
ylabel('$\varphi(X) - \varphi_{\min}$','fontsize', 14,'interpreter','latex');
%title('The objective value compare');
set(gca,'fontsize',14);
print(fig, '-depsc2' , [save_root,'cpu_obj_cmp_all.eps']);




