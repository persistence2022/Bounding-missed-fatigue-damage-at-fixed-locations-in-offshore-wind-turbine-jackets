function fj_figoperating(c,id)
b=fj_plate(c,id,3,58);K=b.c;v=(4:2:24)';
A=readtable(b.path('results/operating/states.csv'),'TextType','string','VariableNamingRule','preserve');
G=readtable(b.path('inputs/jobs.csv'),'TextType','string','VariableNamingRule','preserve');
A=A(A.window=="retained",:);[ok,idx]=ismember(G.series+"_"+G.record,A.series+"_"+A.record);assert(all(ok))
A=A(idx,:);assert(all(A.samples==60001))
o={K.navy,K.aqua,K.purple,K.I};mark={'o','s','^','d'};
ranges=[A.maximum_angle_rad A.maximum_mach];shares=[A.fraction_angle A.fraction_mach];
E=b.read('results/synchronous/T/time_association.csv');
lab1={'Peak rotation component (rad)','Peak Mach number'};threshold=[.4 .3];
for m=1:2
    a=b.ax(char('a'+m-1),m,1,'Mean wind speed (m/s)',lab1{m},[17 3]);
    y=threshold(m);plot(a,[3 25],[y y],':','Color',K.red,'LineWidth',1.02);h=gobjects(1,4);M=[];
    for j=1:4
        if j<4,l=find(G.series=="aligned"&G.realization==j+6);else,l=find(G.series=="oblique");end
        [t,ix]=sort(G.group(l));l=l(ix);assert(all(t==(1:11)'))
        x=v+.455*(j-2.5);z=ranges(l,m);
        h(j)=b.dot(a,x,z,o{j},mark{j},3.8,'white');q=z>y;b.dot(a,x(q),z(q),o{j},mark{j},3.8);
        M=[M;j+0*x v x z shares(l,m)];
    end
    set(a,'XLim',[2.86 25.14],'XTick',v,'YLim',[min([M(:,4);y])*.92 max([M(:,4);y])*1.06]);
    b.key(a,h,{'R07','R08','R09','W'});b.data(string(char('a'+m-1)),M,'batch speed_mps x maximum fraction');
    a=b.ax(char('c'+m-1),m,2,'','Share in air (%)',[17 3 9 10]);
    T=[];x=(1:4)';
    for s=[2,1]
        for radius=[0 16]
            r=E(E(:,1)==s & E(:,2)==1 & E(:,3)==radius & E(:,5)==m,:);
            assert(height(r)==1);T=[T;r];
        end
    end
    co={K.D,K.D,K.I,K.I};
    for j=1:4
        plot(a,[j j],100*T(j,[9 10]),'-','Color',co{j},'LineWidth',1.4);
        plot(a,j+[-.065 .065],100*T(j,10)*[1 1],'-','Color',co{j},'LineWidth',.97)
    end
    p=b.dot(a,x,100*T(:,8),K.navy,'o',4.6);
    q=b.dot(a,x+.19,100*T(:,7),K.red,'^',4.8,'white');
    r=b.dot(a,x-.19,100*T(:,12),K.gray,'s',4.9,'white');
    set(a,'XLim',[.5 4.5],'YLim',[-.06 1.12]*max([1;100*max(T(:,[7:10 12]),[],2)]),...
        'XTick',x,'XTickLabel',{'D all','D M26','I all','I M26'});
    b.key(a,[r p q],{'Records','Endpoint','Time'});
    b.data(string(char('c'+m-1)),T,'path law scope position mask annual exposure endpoint both span count record_share')
end
F=b.read('results/synchronous/T/phase.csv');
for m=1:2
    a=b.ax(char('e'+m-1),m,3,'','Excess in air (percentage points)',[18 3 9 10]);
    plot(a,[.55 4.45],[0 0],':','Color',K.rule,'LineWidth',.95);
    h=gobjects(1,3);T=[];x=(1:4)';
    for s=[2,1]
        for radius=[0 16]
            r=F(F(:,1)==s & F(:,2)==1 & F(:,3)==radius & F(:,5)==m,:);
            assert(height(r)==1);T=[T;r];
        end
    end
    col={K.navy,K.purple,K.green};pt={'o','s','^'};
    for j=1:3
        y=100*T(:,14+j);xx=x+.19*(j-2);
        for p=1:4,plot(a,[xx(p) xx(p)],[0 y(p)],'-','Color',col{j},'LineWidth',1.05);end
        h(j)=b.dot(a,xx,y,col{j},pt{j},4.4,'white');
    end
    z=100*T(:,15:17);mx=max(z,[],'all');mn=min(0,min(z,[],'all'));r=mx-mn;
    set(a,'XLim',[.55 4.45],'XTick',1:4,'XTickLabel',{'D all','D M26','I all','I M26'},'YLim',[mn-.08*r mx+.1*r])
    b.key(a,h,{'Endpoint','Both','Span'});
    b.data(string(char('e'+m-1)),T(:,[1:6 9:17]),'path law scope position mask annual endpoint both span base_endpoint base_both base_span excess_endpoint excess_both excess_span')
end
b.finish()
end
