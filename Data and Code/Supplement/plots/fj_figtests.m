function fj_figtests(c,id)
b=fj_plate(c,id,2,63);K=b.c;src="results/reference_tests/";
M=readtable(b.path(src+"models.csv"),'TextType','string','VariableNamingRule','preserve');
R=b.read(src+"estimates.csv");P=b.read(src+"profiles.csv");
assert(height(M)==69 && all(R(:,5:6)==1,'all'))
g1=['s';'h';'a';'w'];tint={K.gray,K.navy,K.purple,K.green};mk={'^','s','d','o'};
for k=1:2
    if k==1
        labels={'0','22.5','45','90'};xl='Angle from saddle (°)';yl='Strain concentration factor';tags={'s144','a096','w096'};
        foot={'Test','Shell','4.25 mm','8.5 mm'};model={'Shell','0 mm','4.25 mm','8.5 mm'};
    else
        xl='Crown location';labels={'CE','CC','BE','BC'};yl='Axial stress (MPa)';tags={'s144','a096','w096'};
        foot={'Test','Shell','5 mm','10 mm'};model={'Shell','0 mm','5 mm','10 mm'};
    end
    a=b.ax(char('a'+k-1),k,1,xl,yl,[17 4]);h=gobjects(1,4);
    x=(1:4)';z=P(P(:,1)==M.model(find(M.group==k,1)),:);
    h(1)=errorbar(a,x-.30,z(:,6),z(:,7),'LineStyle','none','Color',K.ink,'CapSize',5,...
        'LineWidth',1.15,'Marker','o','MarkerSize',4.3,'MarkerFaceColor',K.ink);
    if k==2,plot(a,[.6 4.4],[0 0],':','Color',K.axis,'LineWidth',.9);end
    T=[x z(:,4:7)];
    for j=1:3
        idx=M.model(M.group==k&M.tag==tags{j});assert(isscalar(idx))
        w=P(P(:,1)==idx,:);assert(all(z(:,6)==w(:,6)));
        T=[T w(:,8)];
        s=[1 3 4];u=s(j);
        h(j+1)=b.dot(a,x+(j-1.5)*.20,w(:,8),tint{u},mk{u},5,'white');
    end
    lo=min([0;T(:,4)-T(:,5);min(T(:,6:8),[],2)]);hi=max([T(:,4)+T(:,5);max(T(:,6:8),[],2)]);
    set(a,'XLim',[.48 4.52],'XTick',x,'XTickLabel',labels,'YLim',[lo-0.06*(hi-lo) hi+.09*(hi-lo)]);
    b.key(a,h,foot);
    b.data(string(char('a'+k-1)),T,'category specimens locations mean sd shell mid_leg full_leg')
    a=b.ax(char('c'+k-1),k,2,'Signed peak bias (%)','Residual after scaling (%)',[17 4]);u=R(R(:,2)==k,:);h=gobjects(1,4);
    groups=zeros(height(u),1);
    for j=1:4
        ids=startsWith(M.tag(u(:,1)),g1(j));groups(ids)=j;
        h(j)=b.dot(a,100*u(ids,9),100*u(ids,14),tint{j},mk{j},5,'white');
    end
    assert(all(groups>0))
    x0=100*min(u(:,9));x1=100*max(u(:,9));
    set(a,'XLim',[x0-.1*(x1-x0) x1+.1*(x1-x0)],'YLim',[0 110*max(u(:,14))]);
    b.key(a,h,model);b.data(string(char('c'+k-1)),[u(:,1) groups u(:,[3 4 5 6 9 12 13 14 15 16])],...
        'model type measured predicted matched all_signs bias max_aligned multiplier minimax reference_radius prediction_radius')
end
b.finish()
end
