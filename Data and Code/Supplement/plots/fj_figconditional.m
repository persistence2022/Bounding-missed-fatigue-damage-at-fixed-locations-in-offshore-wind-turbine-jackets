function fj_figconditional(c,id)
b=fj_plate(c,id,3,60);K=b.c;
names=["T_D_from_T_I","T_I_from_T_D"];path={'I to D','D to I'};
ton={K.navy,K.purple,K.green};ls={'-','--',':'};pt={'o','s','^'};lab={'Air','CP','Free'};
for j=1:2
    root="results/pairs/"+names(j)+"/";D=b.read(root+"bootstrap.csv");A=b.read(root+"conditional/bands.csv");
    Y=b.read(root+"point.csv");M=b.read(root+"conditional/samples.csv");M=M(M(:,2)==1,:);
    a=b.ax(char('a'+j-1),j,1,[path{j} ' loss (%)'],'Cumulative frequency (%)',[16.2 4.3]);
    x=100*A(:,3:4);xl=[floor(min(x(:))/5)*5-1 ceil(max(x(:))/5)*5+1];
    h=gobjects(1,3);out=[];raw=[];
    for k=1:3
        d=D(D(:,2)==k,:);u=100*sort(d(:,11));n=numel(u);assert(n==20000)
        edges=find(diff(u)>.1);r=unique([1;(50:50:n)';edges;edges+1]);q=u(r);y=r/n*100;
        h(k)=b.line(a,q,y,ton{k},ls{k},pt{k},round(numel(q)*((.008+.045*k):.205:.96)),1.35);
        out=[out;repmat(k,length(r),1) r q y];
        raw=[raw;d(:,[1 2 3 4 11])];
    end
    set(a,'XLim',xl,'YLim',[-3 103],'YTick',0:25:100)
    b.key(a,h,lab);
    b.data(char('a'+j-1),out,'law rank loss_pct frequency_pct')
    b.data("samples"+string(j),raw,'draw law reference selected loss')
    a=b.ax(char('c'+j-1),j,2,[path{j} ' loss (%)'],'',[16.2 4.3]);v=[];
    for k=1:3
        y=4-k;w=A(A(:,1)==k,:);
        for i=1:height(w)
            h(1)=plot(a,100*w(i,3:4),[y y],'-','Color',K.rule,'LineWidth',6.2);
        end
        w=M(M(:,1)==k,:);
        for i=1:height(w)
            h(2)=plot(a,100*w(i,[5 9]),[y y],'-','Color',K.navy,'LineWidth',1.9);
        end
        h(3)=b.dot(a,100*Y(k,10),y,K.red,'o',4.95,'white');
        v=[v;k 100*Y(k,10)];
    end
    set(a,'XLim',xl,'YLim',[.4 3.6],'YTick',1:3,'YTickLabel',fliplr(lab))
    b.key(a,h,{'Attainable','Resampled','Original'});
    b.data(char('c'+j-1),v,'law original_pct')
    b.data("sets"+string(j),A,'law interval minimum maximum cells')
    b.data("observed"+string(j),M,'law resampling end n minimum q025 median q975 maximum')
end
a=b.ax('e',1,3,'','Loss in D (%)',[16 4 9 9]);
B=b.read("results/pairs/T_D_from_T_I/conditional/boundary.csv");
E=b.read("results/studies/T_I/exposure/exposures.csv");G=b.read("results/studies/T_I/exposure/mapping.csv");
w=G(G(:,1)==2,5);h=gobjects(1,2);T=[];col={K.navy,K.green};
for j=1:3
    z=B(B(:,1)==j,:);r=unique(z(:,2));assert(numel(r)==1)
    plot(a,[j j],100*[min(z(:,8)) max(z(:,8))],'-','LineWidth',1.4,'Color',K.rule)
    for k=1:2
        q=z(z(:,5)==18+34*(k-1),:);assert(~isempty(q))
        h(k)=b.dot(a,j*ones(height(q),1),100*q(:,8),col{k},pt{k},5.25);
    end
    q=E(E(:,1)==r,:);p=accumarray(q(:,2),q(:,3),size(w));
    delta=.5*sum(abs(reshape(p-w,3,11)),1)';assert(abs(sum(delta)-z(1,3))<1e-8)
    T=[T;[j*ones(11,1) (4:2:24)' delta]];
end
set(a,'XLim',[.5 3.5],'XTick',1:3,'XTickLabel',lab,'YLim',[100*min(B(:,8))-5 100*max(B(:,8))+5])
b.key(a,h,{'Choose M36','Choose M31'});
b.data('e',B,'law id tv selected section factor target loss')
a=b.ax('f',2,3,'Mean wind speed (m/s)','Probability shifted (pp)',[16 4.3]);h=gobjects(1,3);
for k=1:3
    q=T(T(:,1)==k,:);x=q(:,2)+.45*(k-2);y=100*q(:,3);
    for i=1:length(x),plot(a,[x(i) x(i)],[0 y(i)],'-','Color',ton{k},'LineWidth',1.16);end
    h(k)=b.dot(a,x,y,ton{k},pt{k},3.85,'white');
end
set(a,'XLim',[2.9 25.1],'XTick',4:2:24,'YLim',[-.06 1.11]*max(100*T(:,3)))
b.key(a,h,lab);
b.data('f',T,'law speed_m_s allocated_tv')
b.finish()
end
