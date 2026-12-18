function fj_figlocal(c,id)
b=fj_plate(c,id,3,58);K=b.c;
base="results/local/";tag="T";parts=base+tag+"/";same=base+"stations/"+tag+"/";
J=readtable(b.path(base+"locations.csv"),'TextType','string');
Y=readtable(b.path(parts+"fixed.csv"),'TextType','string');
assert(isequal(J.position,Y.position) && height(J)==4207)
P=b.read(parts+"maxima.csv");X=b.read(same+"path_change.csv");M=b.read(same+"beam_selection.csv");
types=["A","B","C"];colors={K.gray,K.purple,K.green};markers={'^','s','o'};ls={':','--','-'};
x=(0:1023)'*360/1024;
a=b.ax('a',0,1,'M26 angular station (°)','Annual damage in air',[17 4]);
H=nan(1024,3);sel=H;
for j=1:3
    q=find(J.construction==types(j));
    for r=reshape(q,1,[])
        k=J.point(r);
        if isnan(H(k,j))||Y.air_v8(r)>H(k,j),H(k,j)=Y.air_v8(r);sel(k,j)=r;end
    end
end
h=gobjects(3,1);
for j=3:-1:1
    v=find(isfinite(H(:,j)));v=v(8*j:round(length(v)/12):end);
    h(j)=b.line(a,x,H(:,j),colors{j},ls{j},markers{j},v,1.05);
    m=H(:,j);m(isnan(m))=-Inf;[~,r]=max(m);b.dot(a,x(r),H(r,j),colors{j},markers{j},4.6);
end
set(a,'XLim',[-1 361],'XTick',0:30:360,'YLim',[0 ceil(1.09*max(H,[],'all','omitnan')*2)/2]);
b.key(a,h,{'A   first','B   second','C   fourth'});
b.data("a",[x H sel],'angle_deg A B C position_A position_B position_C')
a=b.ax('b',1,2,'','Annual damage in air',[16.8 3.4 9 10]);
f=P(:,3)==1 & P(:,4)==1 & ismember(P(:,5),[7 8]);Z=sortrows(P(f,:),[1 2 5]);
assert(height(Z)==12)
p=reshape(Z(:,8),2,[])';A=1:6;labels={'A','A*','B','B*','C','C*'};
for j=A,plot(a,j+[.12 -.12],p(j,:),'-','LineWidth',1.6,'Color',K.rule);end
t=b.dot(a,A-.12,p(:,2),K.D,'o',5.35);q=b.dot(a,A+.12,p(:,1),K.I,'s',5.25,'white');
set(a,'XLim',[.5 6.5],'YLim',[0 ceil(1.1*max(p,[],'all')*2)/2],'XTick',A,'XTickLabel',labels)
b.key(a,[t q],{'Cut actions (D)','Interface (I)'});
b.data("b",Z(:,[1 2 5 6 7 8 9 10 11]),'order guard variant count position peak degrees host parent')
a=b.ax('c',2,2,'','Peak relative to A',[17 3.5 9 10]);
F=[];q=0;colnames=["air_v8","cp_v8","free_v8"];
for ord=2:3
    for guard=1:2
        for k=1:3
            f=J.construction==types(ord) & (guard==1|J.wall==1);
            Y0=Y.(colnames(k));
            r=X(X(:,1)==1&X(:,2)==ord&X(:,3)==guard&X(:,4)==1&X(:,5)==k&X(:,6)==8,:);
            other=f & J.parent~=0;assert(any(other) && height(r)==1)
            v=max(Y0(other))/r(12);q=q+1;
            assert(abs(max(v,r(15))-r(17))<1e-9)
            F=[F;ord guard k q r(15) v r(17)];
        end
    end
end
baseX=(1:4)';y=reshape(F(:,5:6),3,4,2);
pt={'o','s'};col={K.navy,K.green};h=gobjects(2,1);T=[];
plot(a,[.5 4.5],[1 1],':','Color',K.axis,'LineWidth',.88)
for j=1:2
    xoff=baseX+(j-1.5)*.31;
    lo=min(y(:,:,j),[],1)';hi=max(y(:,:,j),[],1)';
    for r=1:4,plot(a,[xoff(r) xoff(r)],[lo(r) hi(r)],'-','Color',col{j},'LineWidth',1.48);end
    h(j)=b.dot(a,xoff,squeeze(y(1,:,j)),col{j},pt{j},4.9,'white');
    T=[T;j+0*xoff xoff lo hi squeeze(y(1,:,j))'];
end
set(a,'XLim',[.5 4.5],'YLim',[-.10 ceil(max(F(:,5:6),[],'all')*2.18)/2],...
    'XTick',baseX,'XTickLabel',{'B','B*','C','C*'})
b.key(a,h,{'Matched to A','New readouts'});
b.data("c",F,'order guard law index matched new overall')
b.data("c_intervals",T,'domain x min max air')
a=b.ax('d',1,3,'','Shell peak retained (%)',[16.8 3.3 9 10]);
W=sortrows(M(M(:,3)==1 & M(:,4)==1 & M(:,5)==8,:),[1 2]);x=(1:6)';
assert(max(abs(W(:,21).*W(:,22)-W(:,23)))<1e-10)
for j=1:6,plot(a,j+[-.14 .14],100*W(j,[21 23]),'Color',K.rule,'LineWidth',2);end
h=b.dot(a,x-.14,100*W(:,21),K.gray,'s',5.25,'white');k=b.dot(a,x+.14,100*W(:,23),K.D,'o',5.15);
set(a,'XLim',[.5 6.5],'YLim',[50 91],'YTick',50:10:90,'XTick',x,'XTickLabel',labels)
b.key(a,[h k],{'Best on 64 angles','Beam choice'});
b.data("d",W(:,[1 2 7 8 12 14 16 17 18 21 22 23]),...
    "order guard available shell_pos raw_station raw_ratio feasible_station chosen_shell grid_best shell_grid_fraction choice_fraction full_fraction")
a=b.ax('e',2,3,'Equally spaced stations','Worst recovery (%)',[17 3.6]);
h=gobjects(2,1);col={K.navy,K.red};T=[];
for g=1:2
    R=b.read(same+"guard_"+g+"/grids.csv");r=R(R(:,1)==3,:);assert(all(r(:,2)==[8;16;32;64]))
    x=(1:4)'+(g-1.5)*.26;y=100*r(:,4);
    h(g)=errorbar(a,x,y,y-100*r(:,6),100*r(:,5)-y,...
        'Color',col{g},'Marker',pt{g},'MarkerSize',4.7,'MarkerFaceColor',col{g},...
        'LineStyle','none','CapSize',6,'LineWidth',1.1);
    T=[T;g+0*x x r(:,2:6)];
end
set(a,'XLim',[.5 4.5],'YLim',[-3 104],'XTick',1:4,'YTick',0:20:100,'XTickLabel',{'8','16','32','64'})
b.key(a,h,{'Open','Wall guard'});
b.data("e",T,'guard x count phases fixed best worst')
b.finish()
end
