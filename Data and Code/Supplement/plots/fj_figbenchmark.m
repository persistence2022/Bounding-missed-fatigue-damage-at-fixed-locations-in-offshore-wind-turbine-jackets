function fj_figbenchmark(c,id)
assert(fj_hash(fullfile(c.root,'results','cost_checks','metrics.csv'))=="d174f51af43b48ba43a8ce6886494a8c09cd25a9fc53b633c4b23329c4813715",'Paired timing metrics have changed.')
b=fj_plate(c,id,3,59);K=b.c;
M=readtable(b.path('results/cost_checks/metrics.csv'),'TextType','string','VariableNamingRule','preserve');
assert(height(M)==88)
cohort=["T_D";"T_I";"R_D";"R_I";"W_D";"W_I";"X"];labels=replace(cohort,"_"," ");
meta=[zeros(height(M),1) M.batch M.comparison M.method M.median_s M.direct_s ...
    M.min_paired M.median_paired M.max_paired M.first_fraction M.first_faster M.first_beats_history M.system_load M.setup];
[yes,ci]=ismember(M.study,cohort);assert(all(yes));meta(:,1)=ci;
b.data('measurements',meta,'study batch comparison method median_s direct_s min_ratio median_ratio max_ratio first_fraction first_faster first_vs_history system_pct setup_s')
tones={K.gray,K.purple,K.green};lbl={'Single','Mixture','Spectrum'};pt={'^','s','o'};
phase={'Original','Repeat'};symbol={'s','o'};tint={K.gray,K.navy};hint=[1 2 3 4 5 6 7];
v=M(M.comparison==1,:);t=reshape(v.system_load,4,[])';s=reshape(v.direct_s,4,[])';z=median(t,2);
assert(isequal(v.study,repmat(repelem(cohort,4),2,1)))
x=(1:7)';w=reshape(z,7,2);u=reshape(s(:,1),7,2);
b.data('ab',[x w u],'study system_initial system_repeat direct_initial_s direct_repeat_s')
for j=1:2
    if j==1,unit='System CPU load (%)';q=w;else,unit='Exhaustive time (s)';q=u;end
    a=b.ax(char('a'+j-1),j,1,'',unit,[16 3.5 9 9]);
    for i=1:7,plot(a,x(i)+[-.12 .12],q(i,:),'-','Color',K.rule,'LineWidth',1.15);end
    h=gobjects(1,2);
    for k=1:2,h(k)=b.dot(a,x+.24*(k-1.5),q(:,k),tint{k},symbol{k},4.9);end
    set(a,'XLim',[.5 7.5],'XTick',hint,'XTickLabel',labels,'YLim',[-.03 1.11]*max(q(:)))
    b.key(a,h,phase);
end
lim=100*max([1;v.max_paired]);
for j=1:2
    a=b.ax(char('c'+j-1),j,2,'',[phase{j} ' time / full time (%)'],[16 3.5 9 9]);
    plot(a,[.5 7.5],[100 100],':','Color',K.axis,'LineWidth',.9)
    h=gobjects(1,3);
    for k=1:3
        q=v(v.method==k+1&v.batch==j,:);A=100*q.median_paired;L=100*q.min_paired;H=100*q.max_paired;
        h(k)=errorbar(a,x+.245*(k-2),A,A-L,H-A,'LineStyle','none','LineWidth',.95,'CapSize',3.6,...
            'Color',tones{k},'Marker',pt{k},'MarkerSize',4.15,'MarkerFaceColor','white');
    end
    set(a,'XLim',[.5 7.5],'XTick',hint,'XTickLabel',labels,'YLim',[0 lim*1.075])
    b.key(a,h,lbl);
end
q=M(M.method==4&M.comparison==2,:);loc=[2 4 6 7];x=(1:4)';
assert(isequal(q.study,repmat(cohort(loc),2,1)))
g=reshape(q.first_fraction*100,4,2);u=reshape(q.first_beats_history,4,2);
b.data('ef',[loc' g u],'study first_initial_pct first_repeat_pct crossover_initial crossover_repeat')
for j=1:2
    if j==1,unit='First batch / full time (%)';m=g;else,unit='Batches to beat spectrum';m=u;end
    a=b.ax(char('e'+j-1),j,3,'',unit,[16 3.5 9 9]);
    if j==1,plot(a,[.46 4.54],[100 100],':','Color',K.axis,'LineWidth',.9);end
    for i=1:4,plot(a,x(i)+[-.105 .105],m(i,:),'-','Color',K.rule,'LineWidth',1.2);end
    h=gobjects(1,2);
    for k=1:2,h(k)=b.dot(a,x+.21*(k-1.5),m(:,k),tint{k},symbol{k},5.4);end
    set(a,'XLim',[.46 4.54],'XTick',1:4,'XTickLabel',labels(loc),'YLim',[-.035 1.11]*max(m(:)))
    if j==2 && max(m(:))<=10,set(a,'YTick',0:max(m(:)));end
    b.key(a,h,phase);
end
b.finish()
end
