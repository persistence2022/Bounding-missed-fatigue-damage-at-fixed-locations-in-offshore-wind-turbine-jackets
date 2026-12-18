function fj_figmargin(c,id)
b=fj_plate(c,id,2,63);K=b.c;
labels={'T D','T I','R D','R I','W D','W I','X'};studies=["T_D","T_I","R_D","R_I","W_D","W_I","X"];n=numel(studies);
tint={K.D,K.I};tag=["D","I"];M=[];stats=[];
for j=1:n
    src="results/studies/"+studies(j)+"/";
    q=b.read(src+"screening.csv");v=b.read(src+"membership_audit.csv");
    assert(all(v(:,2)~=0)&&all(isfinite(q(q(:,3)==0,9))))
    if j<=2
        a=b.ax(char('a'+j-1),j,1,"Initial ratio in "+tag(j),'Refined ratio',[16 4]);
        keep=q(:,7)==0 & isfinite(q(:,6));cut=q(:,7)==2;y=q(cut|keep,:);top=max(1.35,ceil(max(y(:,6))*10)/10+.02);
        b.band(a,0,1,[1 top],K.panel);
        plot(a,[0 1],[0 1],':','Color',K.gray,'LineWidth',1.05);
        plot(a,[0 1.01],[1 1],'--','Color',K.navy,'LineWidth',.84);
        h(1)=b.dot(a,q(keep,5),q(keep,6),K.gray,'o',2.6,'white');
        h(2)=b.dot(a,q(cut,5),q(cut,6),tint{j},'.',6.5);
        set(a,'XTick',0:.2:1,'XLim',[-.015 1.025],'YLim',[0 top],'YTick',0:.25:top);
        b.key(a,h,{'Count directly','Exclude'});
        b.data(string(char('a'+j-1)),y(:,[1 5 6 7 10 11 12]),'position initial refined category third fifth knots')
    end
    closev=1-v(v(:,2)==1,6);farv=v(v(:,2)==-1,5)-1;
    raw=q(q(:,3)==0&q(:,7)==1,9)-1;ref=q(q(:,7)==2,9)-1;
    allm={raw,ref,closev,farv};
    for k=1:4
        x=allm{k};assert(min(x)>0)
        M=[M;j k numel(x) min(x) median(x) max(x)];
    end
    ids=[q(q(:,3)==0&q(:,7)==1,1);q(q(:,7)==2,1);v(v(:,2)==1,1);v(v(:,2)==-1,1)];
    u=[raw;ref;closev;farv];f=[ones(size(raw));2*ones(size(ref));3*ones(size(closev));4*ones(size(farv))];
    stats=[stats;repmat(j,numel(u),1) f ids u];
end
b.data('gaps',stats,'study category position margin');b.data('bounds',M,'study category count min median max')
ylabels={'Exclusion margin','Classification margin'};tags={{'Initial','Refined'},{'Strict winner','Excluded'}};
colors={{K.navy,K.green},{K.green,K.red}};
for j=1:2
    a=b.ax(char('b'+j),j,2,'',ylabels{j},[17 4 9 10]);
    m=M(ismember(M(:,2),2*j+(-1:0)),:);ix=log10([m(:,4);m(:,5);c.margin]);
    y0=floor(min(ix))-.18;y1=ceil(max(ix))+.24;
    ticks=ceil(y0):2:y1;names=compose("1e%d",ticks);names(ticks==0)="1";names(ticks==-2)="0.01";set(a,'YScale','log','YMinorGrid','off','YMinorTick','off');
    plot(a,[.5 n+.5],c.margin*[1 1],':','Color',K.axis,'LineWidth',1.18)
    for k=1:2
        x=(1:n)'+.24*(k-1.5);w=m(k:2:end,:);
        for r=1:n,plot(a,[x(r) x(r)],w(r,[4 5]),'-','LineWidth',1.03,'Color',colors{j}{k});end
        h(k)=b.dot(a,x,w(:,4),colors{j}{k},'o',4.5,'white');
        b.dot(a,x,w(:,5),colors{j}{k},'s',4.2);
    end
    set(a,'XLim',[.5 n+.5],'XTick',1:n,'XTickLabel',labels,'YLim',10.^[y0 y1],'YTick',10.^ticks,'YTickLabel',names)
    b.key(a,h,tags{j});
end
b.finish()
end
