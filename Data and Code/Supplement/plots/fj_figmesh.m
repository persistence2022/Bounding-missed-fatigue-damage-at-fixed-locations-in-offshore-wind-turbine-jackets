function fj_figmesh(c,id)
b=fj_plate(c,id,3,58);K=b.c;
root="results/local/";base=root+"T/";
M=b.read(base+"mesh.csv");F=b.read(base+"field.csv");S=b.read(base+"selection.csv");P=b.read(base+"maxima.csv");
C=b.read(base+"coverage.csv");sz=[12 9 6.75 5.0625];cats={'A','A*','B','B*','C','C*'};
tint={K.gray,K.purple,K.green};pt={'^','s','o'};ls={':','--','-'};
for g=1:2
    a=b.ax(char('a'+g-1),g,1,'Nominal edge size (mm)','Peak relative to fine mesh',[17 4]);
    r=M(M(:,2)==g & M(:,3)==1 & M(:,4)==1 & M(:,5)==2,:);
    r=sortrows(r,1);assert(height(r)==3&&all(abs(r(:,18)-r(:,14))<=1e-8))
    h=gobjects(3,1);z=[];plot(a,[.75 4.25],[1 1],':','Color',K.axis,'LineWidth',.92);
    for j=1:3
        v=r(j,11:14)/r(j,14);u=r(j,15:18)/r(j,14);
        for k=1:3,plot(a,[k k],[v(k) u(k)],'Color',tint{j},'LineWidth',.9);end
        h(j)=b.line(a,1:4,v,tint{j},ls{j},pt{j},1:4);
        q=find((v-u)>1e-6);b.dot(a,q,u(q),tint{j},pt{j},3.9);
        z=[z;repmat([j g],4,1) sz' r(j,7:10)' r(j,11:14)' r(j,15:18)' v' u'];
    end
    v=z(:,7:8);hi=max(v,[],'all');lo=min(v,[],'all');sp=max(.05,hi-lo);
    set(a,'XLim',[.75 4.25],'XTick',1:4,'XTickLabel',{'12','9','6.75','5.0625'},'YLim',[lo-.13*sp hi+.16*sp])
    if g==1,L={'A','B','C'};else,L={'A*','B*','C*'};end
    b.key(a,h,L);b.data(string(char('a'+g-1)),z,'order guard mesh_mm sampled_position sampled finest_choice peak_ratio common_ratio');
end
a=b.ax('c',1,2,'','Last mesh change (%)',[17 4 9 10]);tr=[];
r=sortrows(F(F(:,3)==1&F(:,4)==1&F(:,5)==2&F(:,6)==3,:),[1 2]);assert(height(r)==6)
sc=sortrows(M(M(:,3)==1 & M(:,4)==1 & M(:,5)==2,:),[1 2]);q=[abs(sc(:,21)) r(:,7) r(:,8)];assert(all(q(:)>=0))
g=bar(a,1:6,100*q,.86,'EdgeColor','none');g(1).FaceColor=K.navy;g(2).FaceColor=K.aqua;g(3).FaceColor=K.red;
set(a,'XLim',[.5 6.5],'XTick',1:6,'XTickLabel',cats,'YLim',[0 110*max(q,[],'all')])
b.key(a,g,{'Peak','L2 norm','Max norm'});
b.data('c',[r(:,1:2) sc(:,21) q],'order guard signed_peak peak l2 linf')
a=b.ax('d',2,2,'','Peak change from D (%)',[17 4 9 10]);
tint={K.I,K.purple,K.green};mk={'s','o','^'};h=gobjects(1,3);
plot(a,[.55 6.45],[0 0],':','Color',K.axis,'LineWidth',.95)
for j=1:3
    u=[7 9 10];r=sortrows(S(S(:,3)==1 & S(:,5)==u(j) & S(:,6)==8,:),[1 2 4]);
    q=reshape(r(:,12),3,6)'-1;assert(size(q,1)==6)
    x=(1:6)'+.21*(j-2);y=100*q;
    for k=1:6,plot(a,[x(k) x(k)],[min(y(k,:)) max(y(k,:))],'-','Color',tint{j},'LineWidth',1.24);end
    h(j)=b.dot(a,x,y(:,1),tint{j},mk{j},4.6,'white');
    tr=[tr;r(1:3:end,[1 2 5]) x q];
end
z=100*tr(:,5:7);lo=min(z,[],'all');hi=max(z,[],'all');sp=max(hi,0)-min(lo,0);
set(a,'XLim',[.5 6.5],'XTick',1:6,'XTickLabel',cats,'YLim',[min(lo,0)-.11*sp max(hi,0)+.12*sp])
b.key(a,h,{'I','U','E'});b.data('d',tr,'order guard alternative x air cp free');
a=b.ax('e',1,3,'','Fine mesh damage in air',[17 4 9 10]);
r=sortrows(P(P(:,4)==1 & P(:,5)==8 & P(:,3)~=1,:),[1 2 3]);assert(height(r)==12)
r1=r(1:2:end,:);r2=r(2:2:end,:);x=1:6;
for j=1:6,plot(a,[j j],[r1(j,8) r2(j,8)],'Color',K.rule,'LineWidth',1.65);end
h1=b.dot(a,x,r1(:,8),K.navy,'o',4.6);h2=b.dot(a,x,r2(:,8),K.green,'s',5.6,'white');
set(a,'XLim',[.5 6.5],'XTick',x,'XTickLabel',cats,'YLim',[-.04 1.09]*max(r(:,8)))
b.key(a,[h1 h2],{'Brace','Host'});b.data('e',r(:,[1 2 3 7:11]),'order guard side position peak angle_deg host parent');
a=b.ax('f',2,3,'Number of stations','Worst grid loss (%)',[17 4]);s=[];h=gobjects(1,2);
for j=1:2
    u=C(C(:,2)==j&C(:,3)==1,:);r=unique(u(:,6));z=[];
    for k=reshape(r,1,[])
        t=u(u(:,6)==k,:);assert(height(t)==18 && all(t(:,7)>0));
        [mx,sel]=max(t(:,12));z=[z;k mx t(sel,[1 4 5 8 10])];
    end
    cl={K.navy,K.red};h(j)=b.line(a,1:8,100*z(:,2),cl{j},ls{4-j},mk{3-j},1:8);
    s=[s;j+zeros(8,1) z];
end
set(a,'XLim',[.7 8.25],'XTick',1:8,'XTickLabel',string(r),'XTickLabelRotation',0,'YLim',[-4 105],'YTick',0:20:100);
b.key(a,h,{'Open','Wall guard'});b.data('f',s,'guard count loss order law variant choice optimum');
b.finish()
end
