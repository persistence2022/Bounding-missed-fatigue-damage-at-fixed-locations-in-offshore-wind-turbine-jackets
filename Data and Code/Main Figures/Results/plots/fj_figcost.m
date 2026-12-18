function fj_figcost(c,id)
b=fj_plate(c,id,3,55);K=b.c;
runs=["T_D","T_I","W_D","W_I","X"];tags={'T D','T I','W D','W I','X'};ix=[2 4 5];
labels={'Single','Mixture','Spectrum'};tones={K.gray,K.purple,K.green};pt={'^','s','o'};
r=cell(1,5);time=zeros(5,3,4);query=zeros(5,3);components=zeros(5,4);tables=[];p=cell(1,3);overhead=zeros(3,1);
for j=1:5
    name="results/timing/"+runs(j)+"/";r{j}=b.read(name+"runs.csv");v=b.read(name+"summary.csv");u=r{j};
    assert(all(v(:,10)<1e-7) && numel(unique(u(:,2)))==4)
    counts=b.read("results/studies/"+runs(j)+"/screen_cost.csv");
    assert(isequal(v(2:4,2),counts(:,11)) && max(abs(v(2:4,3)-counts(:,13)))<1e-10)
    query(j,:)=100*v(2:4,3)';
    direct=u(u(:,4)==1,10);
    for k=1:3
        row=u(u(:,4)==k+1,:);
        assert(all(row(:,2)==(1:4)'))
        time(j,k,:)=100*row(:,10)./direct;
        tables=[tables;repmat([j k],4,1),row(:,[2 5 6]),direct,row(:,[10,12:15]),100*row(:,10)./direct];
    end
    components(j,:)=100*mean(row(:,12:15),1)/mean(row(:,10));
end
b.data("timing",tables,'study method round queries full direct_s seconds axes_s mixture_s bounds_s remaining_s paired_pct');
a=b.ax('a',1,1,'','Direct counts requested (%)',[16.9 3.7 9 9]);bars=bar(a,1:5,query,.92,'EdgeColor','none');
for k=1:3,bars(k).FaceColor=tones{k};end
set(a,'YLim',[0 ceil(max(query,[],'all')*1.06/10)*10],'XLim',[.45 5.55],'XTick',1:5,'XTickLabel',tags)
b.key(a,bars,labels);
b.data("a",[(1:5)' query],'study single_pct mixture_pct spectrum_pct')
a=b.ax('b',2,1,'','Time relative to full count (%)',[16.9 3.7 9 9]);
T=median(time,3);M=min(time,[],3);U=max(time,[],3);h=gobjects(3,1);
for k=1:3
    x=(1:5)'+.235*(k-2);
    h(k)=errorbar(a,x,T(:,k),T(:,k)-M(:,k),U(:,k)-T(:,k),'LineStyle','none','LineWidth',.97,'Color',tones{k},...
        'CapSize',3.8,'Marker',pt{k},'MarkerSize',4.45,'MarkerFaceColor','white');
end
plot(a,[.48 5.52],[100 100],':','Color',K.axis,'LineWidth',.8)
set(a,'YLim',[0 max(108,ceil(max(U,[],'all')*1.07))],'XLim',[.48 5.52],'XTick',1:5,'XTickLabel',tags)
b.key(a,h,labels);
b.data("b",[(1:5)' M T U],...
    'study single_min mixture_min spectrum_min single_median mixture_median spectrum_median single_max mixture_max spectrum_max')
a=b.ax('c',1,2,'','Spectrum method time (%)',[16.9 3.7 9 9]);
z=bar(a,1:5,components,'stacked','EdgeColor','none','BarWidth',.68);colors={K.navy,K.purple,K.green,K.aqua};
for k=1:4,z(k).FaceColor=colors{k};end
set(a,'XLim',[.45 5.55],'YLim',[0 102],'YTick',0:20:100,'XTick',1:5,'XTickLabel',tags)
b.key(a,z,{'Axes','Mix','Bounds','Extra'});
b.data("c",[(1:5)' components 100-sum(components,2)],'study axes_pct mix_pct bounds_pct extra_pct other_pct')
a=b.ax('d',2,2,'','Direct counts requested (%)',[16.9 3.7 9 9]);
cost=[];counts=zeros(3,3);qTime=zeros(3,3);
for j=1:3
    n=ix(j);name="results/timing_geometry/"+runs(n)+"/";
    p{j}=b.read(name+"summary.csv");u=b.read(name+"runs.csv");v=p{j};
    assert(all(v(:,9)<1e-7)&&numel(unique(u(:,2)))==4)
    overhead(j)=v(3,10);assert(v(4,10)==overhead(j))
    counts(j,:)=100*v(2:4,3)';
    assert(abs(counts(j,1)-query(n,3))<1e-12);
    qTime(j,:)=v(2:4,5)';
    for k=1:4
        row=u(u(:,4)==k,:);
        cost=[cost;repmat([n k],4,1) row(:,[2 5 6 10]),repmat(v(k,10),4,1)];
    end
end
b.data("geometry",cost,'study method round queries full seconds setup_s');
bars=bar(a,1:3,counts,.85,'EdgeColor','none');tones2={K.green,K.navy,K.red};methods={'Spectrum','Geometry','Both'};
for k=1:3,bars(k).FaceColor=tones2{k};end
set(a,'YLim',[0 ceil(max(counts,[],'all')*1.09/10)*10],'XLim',[.5 3.5],'XTick',1:3,'XTickLabel',tags(ix))
b.key(a,bars,methods);
b.data("d",[ix' counts],"study spectrum_pct geometry_pct both_pct")
a=b.ax('e',1,3,'','Time relative to full count (%)',[16.9 3.7 9 9]);
C=[];h=gobjects(3,1);empty=K.gray;mx=0;
for k=1:3
    for j=1:3
        w=p{j};v=qTime(j,k);x=j+.235*(k-2);s0=100*v/w(1,5);s1=100*(v+w(k+1,10))/w(1,5);
        mx=max(mx,s1);
        plot(a,[x x],[s0 s1],'-','LineWidth',1.35,'Color',tones2{k});
        if k>1,b.dot(a,x,s1,tones2{k},pt{k},4.9,'white');end
        h(k)=b.dot(a,x,s0,tones2{k},pt{k},4.9);
        C=[C;ix(j) k x s0 s1];
    end
end
plot(a,[.48 3.52],[100 100],':','LineWidth',.82,'Color',empty)
set(a,'XLim',[.48 3.52],'YLim',[0 ceil(mx*1.06/20)*20],'XTick',1:3,'XTickLabel',tags(ix))
b.key(a,h,methods);
b.data("e",C,'study method x repeated_pct first_pct');
a=b.ax('f',2,3,'Input batches on the same geometry','Average time per batch (%)',[16.9 3.7]);
x=(1:12)';j=3;w=p{j};P=100*(qTime(j,:)+w(2:4,10)'./x)/w(1,5);
styles={':','-','--'};
plot(a,[.75 12.25],[100 100],':','LineWidth',.82,'Color',empty)
for k=1:3,h(k)=b.line(a,x,P(:,k),tones2{k},styles{k},pt{k},1:2:12);end
set(a,'XLim',[.75 12.25],'YLim',[0 ceil(max(P,[],'all')*1.07/20)*20],'XTick',[1 2 4:2:12])
b.key(a,h,methods);
b.data("f",[x P],'batches spectrum_pct geometry_pct both_pct');
b.finish()
end
