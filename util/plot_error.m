function plot_error(ssn_time,ssn_error, pg_time,pg_error,ts_amapg, Ds_amapg, ts_arpg, Ds_arpg, iter1,iter2,iter3,iter4,save_root)

colors  = ['m' 'b' 'r' 'c' 'k' 'g' 'y'];
lines   = [':' '-' '-.' '--','-','--',':'];
markers = ['x' '*' 's' 'd' 'v' '^' 'yo'];
lines   = {'k-' 'b--' 'r-.' 'c:' 'g-*' 'm-' 'r-'};





fig = figure(2);
clf;
plot(ssn_time(1:iter1),log10(ssn_error(1:iter1).^1),lines{1},'LineWidth',2,'MarkerSize',3);
hold on;
plot(pg_time([1:20,21:50:iter2,iter2]),log10(pg_error([1:20,21:50:iter2,iter2]).^1),lines{2},'LineWidth',2,'MarkerSize',3)
plot(ts_amapg(1:iter3),log10(Ds_amapg(1:iter3)),lines{3},'LineWidth',2,'MarkerSize',3);
plot(ts_arpg(1:iter4),log10(Ds_arpg(1:iter4)),lines{4},'LineWidth',2,'MarkerSize',3);

legend( {'ProxSSN','ProxGD','AManPG','ARPG'}, 'location','best');
%axis( [0 1.2*max(pg_time) 0 0.8*max(log(pg_error))] );
xlabel('time elapsed (sec)');
ylabel('relative error','fontsize', 14);
%title('The objective value compare');
set(gca,'fontsize',14);
print(fig, '-depsc2' , [save_root,'cpu_error_cmp_all.eps']);
