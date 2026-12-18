function fj_figcycles(c,id)
b=fj_plate(c,id,3,58);K=b.c;src="results/synchronous/T/";
key="aligned_F05_R07";z=load(b.path(src+"histories/"+key+".mat"),'record');r=z.record;
assert(r.record=="F05_R07" && r.series=="aligned" && r.members(1)==26)
Q=b.read(src+"cycles/"+key+".csv");phi=[3 4];co={K.I,K.D};ls={'--','-'};p={'s','o'};
a=b.ax('a',0,1,'Time (s)','Effective stress (MPa)',[18 4]);
t=r.t;f=t>=100&t<=140;ts=t(f);
val=[r.effective_I(f,4) r.effective_D(f,4)];
h=gobjects(1,3);
for j=1:2,h(j)=b.line(a,ts,val(:,j),co{j},ls{j},p{j},100*j:400:numel(ts),.92);end
v=max(val,[],'all');u=min(val,[],'all');
set(a,'XLim',[100 140],'XTick',100:4:140,'YLim',[u-.07*(v-u) v+.07*(v-u)])
b.key(a,h(1:2),{'I at P4','D at P4'});b.data('a',[ts val],'time_s I_MPa D_MPa');
a=b.ax('b',1,2,'Time (s)','Effective stress (MPa)',[18 4]);
L=b.read('results/synchronous/section_matrix.csv');
u=r.cuts_D(f,:,1);H=u*L(:,2:7)';t=135;
x=H.*[1 cosd(t) sind(t)];assert(max(abs(sum(x,2)-val(:,2)))<1e-8)
q=ts<=110;pt={'o','s','^'};col={K.D,K.green,K.purple};style={'-','--',':'};
for k=1:3,h(k)=b.line(a,ts(q),x(q,k),col{k},style{k},pt{k},70*k:240:nnz(q),1.08);end
v=max(x(q,:),[],'all');u=min(x(q,:),[],'all');
set(a,'XLim',[100 110],'XTick',100:2:110,'YLim',[u-.08*(v-u) v+.08*(v-u)])
b.key(a,h,{'Axial','Cosine','Sine'});b.data('b',[ts(q) x(q,:) val(q,2)],'time_s axial cosine sine total');
a=b.ax('c',2,2,'Effective stress range (MPa)','Cycles at or above range',[18 4]);
T=[];w=0;
for j=1:2
    d=sortrows(Q(Q(:,1)==j & Q(:,2)==4,:),4,'descend');
    y=cumsum(d(:,3));w=max(w,max(d(:,4)));T=[T;d(:,[1 2 4 3]) y d(:,[8 9 10])];
    [~,ix]=unique(d(:,4),'last');ix=sort(ix);
    xs=repelem(d(ix,4),2);ys=repelem(y(ix),2);ys=[NaN;ys(1:end-1)];
    h(j)=b.line(a,xs,ys,co{j},ls{j},p{j},2*round(logspace(0,log10(length(ix)),7)),1.13);
end
set(a,'YScale','log','YMinorTick','off','YMinorGrid','off','YLim',[.33 max(T(:,5))*1.5],'XLim',[-.02 1.05]*w,...
    'YTick',[.5 1 10 100 1000 10000],'YTickLabel',{'0.5','1','10','100','1000','10000'})
b.key(a,h(1:2),{'I at P4','D at P4'});b.data('c',T,'path point range_MPa cycles cumulative air cp free');
for label=1:2
    a=b.ax(char('c'+label),label,3,'Effective stress range (MPa)',"Air damage at P"+string(phi(label))+" (%)",[18 4]);
    C=[];h=gobjects(1,2);w=0;knee=10^((16.13-12.48)/2);
    for j=1:2
        d=sortrows(Q(Q(:,1)==j & Q(:,2)==phi(label),:),4);
        y=cumsum(d(:,8));y=100*y/y(end);w=max(w,max(d(:,4)));
        [ux,ix]=unique(d(:,4),'last');z=y(ix);
        xs=repelem(ux,2);ys=repelem(z,2);ys=[0;ys(1:end-1)];
        h(j)=b.line(a,xs,ys,co{j},ls{j},p{j},unique(2*arrayfun(@(w)find(z>=w,1),[5 20 40 60 80 98])),1.12);
        C=[C;d(:,[1 2 4 8]) y];
    end
    plot(a,[knee knee],[0 100],':','Color',K.gray,'LineWidth',.92);
    set(a,'XLim',[-.03 1.06]*max(w,knee),'YLim',[-4 104],'YTick',0:20:100)
    b.key(a,h,{'I','D'});b.data(string(char('c'+label)),C,'path point range_MPa damage cumulative_pct');
end
b.finish()
end
