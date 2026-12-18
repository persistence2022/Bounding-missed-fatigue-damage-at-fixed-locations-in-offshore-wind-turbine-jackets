function fj_figretention(c,id)
b=fj_plate(c,id,3,55);K=b.c;
names=["T_D","T_I","R_D","R_I","W_D","W_I","X"];tags={'T D','T I','R D','R I','W D','W I','X'};n=numel(names);
M=zeros(n,5);B=zeros(n,3);worst=zeros(n,3);aux=[];pilot=[];
for j=1:n
    src="results/studies/"+names(j)+"/";q=b.read(src+"scope/families.csv");
    H=b.read(src+"shared/status.csv");p=b.read(src+"product/status.csv");k=b.read(src+"budget/summary.csv");
    r=b.read(src+"comparisons/loss.csv");
    assert(isequal(H(:,1),q(:,1),p(:,1)) && all(q(:,11)==1))
    assert(all(H(:,2)~=0) && all(p(:,3)~=0) && all(q(:,7)==q(:,8)))
    M(j,:)=[sum(q(:,2)) sum(q(:,7)) sum(H(:,2)==1) sum(p(:,3)>0) height(q)];
    assert(all(diff(M(j,:))>=0)&&all(k(:,7)==1 & k(:,3)==k(:,4)))
    assert(max(abs(r(:,11)-r(:,12)))<1e-7)
    B(j,:)=k(:,4)';worst(j,:)=100*max(0,1-r([7 6 2],11))';
    aux=[aux;repmat(j,3,1) k(:,1:6)];
    pilot=[pilot;repmat(j,3,1) r([7 6 2],[1:4 6 7 11 12 13])];
end
b.data("minimum",aux,'study scenario requirement lower_count upper_count retained_lower retained_upper');
b.data("comparisons",pilot,'study list size eligible strict_missed five_fixed any_fixed_knee lower upper target');
a=b.ax('a',0,1,'','Governing positions',[17 3.6 9 8.6]);
v=bar(a,1:n,M,.91,'EdgeColor','none');
tones={K.gray,K.aqua,K.green,K.purple,K.navy};
for k=1:5,v(k).FaceColor=tones{k};end
drawnow
for k=1:5
    for j=1:n
        xp=v(k).XEndPoints(j);
        b.mark(a,xp,M(j,k)+max(M,[],'all')*.06,string(M(j,k)),K.ink,'center',8.25,'bold');
    end
end
set(a,'XLim',[.47 n+.53],'YLim',[0 1.165*max(M,[],'all')],'XTick',1:n,'XTickLabel',tags)
b.key(a,v,{'Fixed weights','Variable weights','Common knee','Common function','Variable functions'});
b.data("a",[(1:n)' M],'study nominal five_rules shared_knee shared_function free_function')
a=b.ax('b',1,2,'','Worst possible loss (%)',[17 3.6 9 9]);
v=bar(a,1:n,worst,.92,'EdgeColor','none');
colors={K.gray,K.purple,K.green};for k=1:3,v(k).FaceColor=colors{k};end
set(a,'XLim',[.48 n+.52],'YLim',[0 100],'XTick',1:n,'XTickLabel',tags,'YTick',0:20:100)
b.key(a,v,{'Fixed peaks','Record peaks','Eight angles'});
b.data("b",[(1:n)' worst],'study nominal_pct block_pct eight_pct')
a=b.ax('c',2,2,'','Minimum number of positions',[17.2 3.6 9 9]);
pt={'o','s','d'};g=gobjects(3,1);x=(1:n)';colors={K.navy,K.green,K.purple};
for j=1:n,plot(a,j+[-.236 0 .236],B(j,:),'-','Color',K.rule,'LineWidth',1.3);end
for k=1:3
    g(k)=b.dot(a,x+.236*(k-2),B(:,k),colors{k},pt{k},5.05);
end
set(a,'XLim',[.5 n+.5],'YLim',[0 max(B,[],'all')+1],'XTick',x,'XTickLabel',tags)
b.key(a,g,{'1% loss','5% loss','10% loss'});
b.data("c",[(1:n)' B],'study one five ten')
lc={K.navy,K.purple,K.green};sym={'o','s','^'};
for j=1:2
    src="results/studies/"+names(j)+"/";E=b.read(src+"exposure/radii.csv");
    E=E(E(:,3)==1&E(:,4)==1,:);assert(all(E(:,10)==1) && height(E)==12)
    letters=['D','I'];
    a=b.ax(char('c'+j),j,3,"Required loss in "+letters(j)+" (%)",'Minimum mass moved (%)',[17.2 3.6]);
    for k=1:3
        d=E(E(:,2)==k,:);
        z=(1:4)'+(k-2)*.158;
        assert(max(abs(100*d(:,6)-[0;1;5;10]))<1e-11)
        for b0=1:4
            plot(a,z(b0)*[1 1],[0 d(b0,12)*100],'-','Color',lc{k},'LineWidth',.92)
        end
        g(k)=b.dot(a,z,100*d(:,12),lc{k},sym{k},5.2);
    end
    cap=max(E(:,12))*100;u=10^floor(log10(cap));
    cap=ceil(1.09*cap/u*2)*u/2;
    set(a,'XLim',[.44 4.56],'XTick',1:4,'XTickLabel',{'0','1','5','10'},'YLim',[-.04*cap cap]);
    b.key(a,g,{'Air','CP','Free'});
    b.data(string(char('c'+j)),[E(:,2) 100*E(:,[6 11 12]) E(:,[7 15])],...
        'law threshold_pct lower_pct upper_pct initial critical')
end
b.finish()
end
