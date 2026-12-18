function fj_figgap(c,id)
b=fj_plate(c,id,3,60);K=b.c;
src="results/mapping/azimuth/256/";tag=src+"segment/";
A=b.read(src+"arcs.csv");A=A(A(:,8)==1,:);W=b.read(src+"weights.csv");
C=b.read(src+"bounds.csv");G=b.read("results/pairs/T_D_from_T_I/conditional/bands.csv");
S=b.read(tag+"switch.csv");T=b.read(tag+"profiles.csv");L=b.read(tag+"ends.csv");
law={'Air','CP','Free'};col={K.navy,K.purple,K.green};pt={'o','s','^'};ls={'-','--',':'};
a=b.ax('a',1,1,'Offset from reference angle (°)','',[17 5]);
h=gobjects(1,3);en=[18 52 46];ref=[354.375 315 185.625];v=[];
for j=1:3
    for k=1:3
        q=A(A(:,2)==k & A(:,4)==en(j),5);
        assert(max(abs(diff(q)-360/256))<1e-9)
        x=[min(q) max(q)+360/256]-ref(j);y=4-j-.216*(k-2);
        h(k)=plot(a,x,[y y],ls{k},'Color',col{k},'LineWidth',1.36,'Marker',pt{k},'MarkerSize',4.15,'MarkerFaceColor','white');
        v=[v;j k en(j) ref(j) x length(q)];
    end
end
set(a,'XTick',-15:5:25,'XLim',[-18 28],'YLim',[.47 3.53],'YTick',1:3,'YTickLabel',{'D  M58','I  M31','I  M36'})
b.key(a,h,law);
b.data('a',v,'end_index law section reference_deg low_offset high_offset arcs')
a=b.ax('b',2,1,'Loss in D (%)','',[14.5 4.1]);
lo=max(C(C(:,2)==52,5));hi=min(C(C(:,2)==18,4));assert(lo<.6 && .6<hi)
h(3)=b.band(a,lo*100,hi*100,[.36 3.64],K.pink);
v=[];
for k=1:3
    for j=1:2
        y=4-k+.17*(3-2*j);q=C(C(:,1)==k & C(:,2)==en(3-j),:);r=G(G(:,1)==k&G(:,2)==j,:);
        h(1)=plot(a,100*q(4:5),[y y],'-','Color',K.rule,'LineWidth',6);
        h(2)=plot(a,100*r(3:4),[y y],'-','Color',K.navy,'LineWidth',1.54);
        v=[v;k q(2) q(4:5) r(3:4) lo hi];
    end
end
set(a,'XTick',35:10:85,'XLim',[31 85.6],'YLim',[.36 3.64],'YTick',1:3,'YTickLabel',fliplr(law))
b.key(a,h,{'Outer bound','64 angles','Excluded'});
b.data('b',v,'law section left right grid_left grid_right gap_start gap_end')
a=b.ax('c',1,2,'Mean wind speed (m/s)','Realization',[14.5 4]);
g=gobjects(1,2);cc={K.navy,K.green};winds=(4:2:24)';v=[];
for j=1:2
    r=W(W(:,2)==en(j)&W(:,5)==1,:);u=r(r(:,1)==1,3:6);
    assert(isequal(r(:,3:6),repmat(u,3,1)))
    x=mod(u(:,1)-1,3)+7;v=[v;[repmat(en(j),11,1) winds u x]];
    g(j)=b.dot(a,winds,x,cc{j},pt{j},5.8,'white');
end
set(a,'XTick',4:2:24,'XLim',[2.95 25.05],'YTick',7:9,'YLim',[6.5 9.5],'YTickLabel',{'R07','R08','R09'})
b.key(a,g,{'Start at M36','Finish at M31'});
b.data('c',v,'section speed_m_s slot group share weight realization')
a=b.ax('d',2,2,'Path fraction','Peak difference (%)',[16.5 4.3]);
plot(a,[0 1],[0 0],'-','LineWidth',.78,'Color',K.rule);v=[];
for k=1:3
    q=T(T(:,1)==k,:);x=q(:,2);y=q(:,7:8)/max(q(:,[4 6]),[],'all')*100;
    v=[v;q y];
    b.line(a,x,y(:,1),col{k},ls{k},'none',[],.95);
    [~,mark]=min(abs(x-(.03*k:.21:.99)),[],1);
    h(k)=b.line(a,x,y(:,2),col{k},ls{k},pt{k},mark,1.12);
end
set(a,'XTick',0:.2:1,'XLim',[-.025 1.025],'YLim',[-22 22])
b.key(a,h,law);
b.data('d',v,'law fraction M36_low M36_high M31_low M31_high diff_min diff_max low_pct high_pct')
a=b.ax('e',1,3,'Path fraction at switch','',[14.5 4.6]);
q=[S(:,2:3) 100*S(:,4)];
for k=1:3
    y=4-k;x=q(k,1:2);
    h(k)=plot(a,x,[y y],'-','Color',col{k},'LineWidth',2,'Marker','|','MarkerSize',8.6);
    b.mark(a,mean(x),y+.27,sprintf('%.4f to %.4f',floor(x(1)*1e4)/1e4,ceil(x(2)*1e4)/1e4),K.ink);
end
set(a,'XLim',[.35 .64],'XTick',.35:.05:.60,'YLim',[.4 3.68],'YTick',1:3,'YTickLabel',fliplr(law))
b.key(a,h,law);
b.data('e',S,'law left right width slope_min jump_min jump_max')
a=b.ax('f',2,3,'Loss drop at switch (pp)','',[14.5 4.8]);
for k=1:3
    y=4-k;x=S(k,6:7)*100;
    h(k)=plot(a,x,[y y],ls{k},'Color',col{k},'LineWidth',1.33,'Marker',pt{k},'MarkerSize',4.7,'MarkerFaceColor','white');
    b.mark(a,mean(x),y+.27,sprintf('%.2f to %.2f',floor(x(1)*100)/100,ceil(x(2)*100)/100),K.ink);
end
set(a,'XLim',[29.25 31.75],'XTick',29.5:.5:31.5,'YLim',[.4 3.68],'YTick',1:3,'YTickLabel',fliplr(law))
b.key(a,h,law);
b.data('f',L,'law section slope_low slope_high left right arcs peak_low peak_high evaluated_low evaluated_high loss_low loss_high')
b.finish()
end
