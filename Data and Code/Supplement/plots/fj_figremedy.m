function fj_figremedy(c,id)
b=fj_plate(c,id,3,60);K=b.c;
base="results/local/clearance/";root=base+"joint/";
S=b.read(root+"summary.csv");A=b.read(root+"stations.csv");
C=b.read(root+"critical.csv");U=b.read(root+"one.csv");
sets=["R","R08","R09","R89","W","T"];labels={'R07','R08','R09','R08+09','W','T'};
plans={'Frozen','Extended','Reselected'};tint={K.gray,K.green,K.purple};pt={'s','o','^'};
levels={'99%','95%','90%'};tags={K.navy,K.purple,K.green};dash={'-','--',':'};
base0=A(A(:,1)==.99&A(:,2)==1,3);x=(1:6)';P=zeros(6,4);
for j=1:6
    d=b.read(base+sets(j)+"/scores.csv");k=26;if j==5,k=8;end
    ix=d(:,2)==2 & d(:,5)>=20;li=ix & ismember(d(:,3),base0);y=d(:,k);
    assert(nnz(li)==1 && li(1523) && all(d([877 1523],3)==[1;324]))
    assert(abs(max(y(ix))-y(877))<1e-12)
    P(j,:)=[y(877) y(1523) y(1523)/y(877) d(1523,5)];
end
a=b.ax('a',1,1,'','Annual CP damage',[17.5 4 9 9]);
for i=1:6,plot(a,i+[-.105 .105],P(i,[2 1]),'-','Color',K.rule,'LineWidth',1.24);end
h=gobjects(1,2);h(1)=b.dot(a,x-.105,P(:,2),K.gray,'s',4.9,'white');
h(2)=b.dot(a,x+.105,P(:,1),K.red,'o',4.85);
set(a,'XTick',x,'XTickLabel',labels,'XLim',[.45 6.55],'YLim',[.202 .262])
b.key(a,h,{'Station 324','Station 1 at 0°'});
b.data('a',[x P],'cohort zero station324 recovery clearance_mm')
a=b.ax('b',2,1,'Extra station angle (°)','Worst recovery (%)',[16.3 4]);
h=gobjects(1,3);q=[];
for k=1:3
    m=U(U(:,1)==S(k,1),:);v=mod((m(:,2)-1)*360/1024+180,360)-180;
    g=abs(v)<=4.3;u=m(g,:);[xx,ix]=sort(v(g));u=u(ix,:);
    assert(~any(u(:,3)));y=100*u(:,4);
    h(k)=b.line(a,xx,y,tags{k},dash{k},pt{k},k:3:numel(xx),1.8-.25*k);
    q=[q;[u xx]];
end
set(a,'XLim',[-4.45 4.45],'XTick',-4:2:4,'YLim',[87.6 100.5])
b.key(a,h,levels);
b.data('b',q,'threshold station original recovery angle_deg')
b.data('singles',U,'threshold station original recovery')
for i=1:3
    a=b.ax(char('b'+i),mod(i-1,2)+1,2+floor((i-1)/2),'',[levels{i} ' margin (pp)'],[16 4 9 9]);h=gobjects(1,3);
    plot(a,[.5 6.5],[0 0],'-','LineWidth',.9,'Color',K.axis);
    y=zeros(6,3);n=y;
    for k=1:3
        z=C(C(:,1)==S(i,1)&C(:,2)==k,:);assert(isequal(z(:,3),x))
        y(:,k)=100*(z(:,13)-z(:,1));n(:,k)=z(:,14);
    end
    for j=1:6,plot(a,j+.22*(-1:1),y(j,:),'-','LineWidth',.83,'Color',K.rule);end
    for k=1:3,h(k)=b.dot(a,x+.22*(k-2),y(:,k),tint{k},pt{k},4.52,'white');end
    m=max(y(:))-min(y(:));set(a,'XTick',x,'XTickLabel',labels,'XLim',[.46 6.54],'YLim',[min(y(:))-.105*m max(y(:))+.11*m])
    b.key(a,h,plans);
    b.data(char('b'+i),[x y n],'cohort frozen_pp extended_pp reselected_pp failed_frozen failed_extended failed_reselected')
end
a=b.ax('f',2,3,'Required recovery','Station count',[16 4 9 13.5]);x=1:3;
N=[S(:,2) S(:,2)+S(:,6) S(:,9)];hh=bar(a,x,N,.93,'EdgeColor','none');
for k=1:3
    hh(k).FaceColor=tint{k};
    for j=1:3,b.mark(a,j+.245*(k-2),N(j,k)+2.15,N(j,k),K.ink);end
end
set(a,'XTick',1:3,'XTickLabel',levels,'XLim',[.48 3.52],'YLim',[0 1.18*max(N(:))])
b.key(a,hh,plans);
b.data('f',[S(:,1) N S(:,[4 5 8 13])],'target frozen extended reselected failed added_lb reselected_lb single_options')
b.data('lists',A,'threshold policy station angle_deg original')
b.finish()
end
