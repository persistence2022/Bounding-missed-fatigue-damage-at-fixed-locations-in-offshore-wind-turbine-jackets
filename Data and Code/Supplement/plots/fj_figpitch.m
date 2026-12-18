function fj_figpitch(c,id)
b=fj_plate(c,id,3,58);K=b.c;
base="results/local/clearance/";root=base+"R/";
M=b.read(root+"scores.csv");J=b.read(root+"summary.csv");
Z=b.read(root+"pitch/leave.csv");U=b.read(root+"pitch/grid.csv");V=b.read(root+"pitch/bound.csv");
A=b.ax('a',1,1,'Wall clearance threshold (mm)','Relative peak in air (%)',[17 4]);
B=b.ax('b',2,1,'Wall clearance threshold (mm)','Governing angle (°)',[17 4]);
c0={K.gray,K.purple,K.green};line0={':','--','-'};pt0={'^','s','o'};h=gobjects(1,3);result=[];
for j=1:3
    q=M(M(:,2)==j,:);y=q(:,28);
    for e=1:2
        x=q(:,e+4);t=unique([0;x(x>=0 & x<20);20]);
        [v,r]=max(y.*(x>=t'),[],1);assert(all(v>0))
        d=[t v' (q(r,3)-1)*360/1024 q(r,1)];keep=[diff(d(:,4))~=0;true];d=d(keep,:);
        d=[0 d(1,2:end);d];ratio=100*d(:,2)/v(1);
        result=[result;repmat([j e],height(d),1) d ratio];
        f=repelem(d(:,1),2);ix=repelem((2:height(d))',2);
        s=f(2:end-1);marker=2:2*max(1,floor(height(d)/5)):length(s)-1;
        if e==1
            h(j)=b.line(A,s,ratio(ix),c0{j},line0{j},pt0{j},marker,1.1);
        end
        if j==3
            marker=2:2*max(2,floor(height(d)/5)):length(s)-2;
            tint={K.green,K.red};lt={'-',':'};sy={'o','s'};
            t1(e)=b.line(B,s,d(ix,3),tint{e},lt{e},sy{e},marker+2*(e-1),1.1);
        end
    end
end
set(A,'XLim',[0 20.3],'YLim',[0 105],'XTick',0:4:20,'YTick',0:20:100);
set(B,'XLim',[0 20.3],'YLim',[104 221],'XTick',0:4:20,'YTick',110:20:210)
b.key(A,h,{'A   first','B   second','C   fourth'});
b.key(B,t1,{'C   lower bounds','C   upper bounds'});
b.data("ab",result,'order bound threshold_mm damage angle_deg position relative_pct');
a=b.ax('c',1,2,'Threshold cap (mm)','Minimum station count',[17 4]);
targets=[.99 .95 .90];col={K.navy,K.purple,K.green};pt={'o','s','^'};ls={'-','--',':'};
tab=[];labels={'99%','95%','90%'};
for j=1:3
    r=J(J(:,2)==2 & J(:,3)==targets(j),:);assert(all(r(:,7)==r(:,8)));
    h(j)=b.line(a,r(:,1),r(:,8),col{j},ls{j},pt{j},4:height(r),1.18);
    tab=[tab;r(:,[1 3 5 8 9])];
end
set(a,'XLim',[-.3 20.6],'YLim',[0 33],'XTick',[0 2 5 10 15 20],'YTick',0:5:30)
b.key(a,h,labels);b.data('c',tab,'cap_mm target inequalities count recovery');
a=b.ax('d',2,2,'Stations around the ring','Worst recovery (%)',[17 4]);q=U(U(:,1)==20,:);
r=tab(tab(:,1)==20,:);[~,idx]=ismember(r(:,4),q(:,2));assert(all(idx>0))
for k=1:height(r)
    x=idx(k);plot(a,[x x],100*[q(idx(k),3) r(k,5)],'Color',K.rule,'LineWidth',1.1);
end
h(1)=b.dot(a,idx,100*r(:,5),K.navy,'d',5.65);
h(2)=b.dot(a,1:height(q),100*q(:,3),K.I,'s',4.7,'white');
h(3)=b.dot(a,1:height(q),100*q(:,5),K.gray,'^',4);
set(a,'XLim',[.55 height(q)+.45],'XTick',1:height(q),'XTickLabel',string(q(:,2)),'YLim',[0 106],'YTick',0:20:100);
b.key(a,h,{'Selected','Best phase','Median'});
b.data("d",q,'cap_mm count best shift median worst origin')
b.data("d_selected",r,'cap_mm target inequalities count recovery')
a=b.ax('e',1,3,'Minimum spacing (grid steps)','Best worst recovery (%)',[17 4]);
colors={K.gray,K.red};marks={'s','o'};ls={'--','-'};
for g=1:2
    q=V(V(:,1)==(g-1)*20,:);
    h(g)=b.line(a,q(:,2),100*q(:,4),colors{g},ls{g},marks{g},1:height(q),1.16);
end
set(a,'XScale','log','XLim',[.92 68],'XTick',[1 2 4 8 16 32 64],'YLim',[36 104],'YTick',40:15:100)
b.key(a,h(1:2),{'0 mm cap','20 mm cap'});
b.data("e",V(:,1:6),'cap_mm steps spacing_deg recovery example_count limiting_row')
b.data("e_omit",Z(Z(:,4)<1,:),'cap_mm station angle_deg recovery_without critical_row')
a=b.ax('f',2,3,'','Margin (percentage points)',[17 4 9 10]);
tags=["R","R08","R09","R89","W"];axlab={'R07','R08','R09','R08+09','W'};
T=[];plot(a,[.55 5.45],[0 0],':','LineWidth',1.1,'Color',K.axis)
for k=1:5
    w=b.read(base+tags(k)+"/summary.csv");
    w=w(w(:,1)==20 & w(:,2)==2,:);assert(all(w(:,3)==targets'))
    T=[T;k*ones(3,1) w(:,[3 4 8 9]) 100*(w(:,9)-w(:,3))];
end
for k=1:3
    v=T(k:3:end,:);h(k)=b.dot(a,v(:,1)+.21*(k-2),v(:,6),col{k},pt{k},5.25);
end
L=min(T(:,6));U=max(T(:,6));span=max(U-L,1);
set(a,'XLim',[.45 5.55],'YLim',[min(L,0)-.12*span U+.12*span],'XTick',1:5,'XTickLabel',axlab)
b.key(a,h,labels);b.data("f",T,'group target scenarios fixed_count recovery margin_pp');
b.finish()
end
