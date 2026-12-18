function fj_figacceleration(c,id)
b=fj_plate(c,id,2,63);K=b.c;src="results/mechanism/";
Y=b.read(src+"cost/formal.csv");H=b.read(src+"T/audit.csv");G=b.read(src+"cost/identities.csv");
assert(isequal(G,[9828 3490 0 192])&&all(Y(:,8)==0)&&height(Y)==54&&all(H(:,6)==0))
tags={'Full','Monotone test','Sign test'};tint={K.gray,K.purple,K.green};pt={'^','s','o'};
a=b.ax('a',1,1,'Mean wind speed (m/s)','Time for 512 counts (s)',[17.4 3.4]);
slots=[1 17 33];h=gobjects(1,3);T=[];tm=zeros(18,3);
for j=1:3
    v=sortrows(Y(Y(:,4)==j-1,:),[1 2]);tm(:,j)=v(:,10);
    [ok,ind]=ismember(v(:,1),slots);assert(all(ok))
    x=ind+.247*(j-2)+.026*(v(:,2)-3.5);
    h(j)=b.dot(a,x,v(:,10),tint{j},pt{j},3.6,'white');
    for k=1:3
        r=k+.247*(j-2);med=median(v(v(:,1)==slots(k),10));
        plot(a,r+[-.103 .103],[med med],'-','Color',tint{j},'LineWidth',1.23);
    end
    T=[T;[v x]];
end
set(a,'XLim',[.53 3.47],'XTick',1:3,'XTickLabel',{'4','14','24'},'YLim',[min(.26,.9*min(tm(:))) max(.712,1.045*max(tm(:)))],'YTick',.3:.1:.7)
b.key(a,h,tags);b.data('a',T,'slot block order method positions samples kept error aggregate seconds x')
a=b.ax('b',2,1,'Paired block','Time reduction (%)',[17 3.5]);
h=gobjects(1,2);x=(1:18)';v=100*(1-tm(:,2:3)./tm(:,1));
for j=1:2,plot(a,[6.5 6.5]*j-[j-1 j-1]*.5,[14 60],'-','Color',K.rule,'LineWidth',.84);end
for j=1:2,h(j)=b.dot(a,x+(j-1.5)*.18,v(:,j),tint{j+1},pt{j+1},4.55,'white');end
set(a,'XLim',[.35 18.65],'XTick',[1 3:3:18],'YLim',[min(15,min(v(:))-3) max(59,max(v(:))+3)],'YTick',20:10:50)
b.key(a,h,tags(2:3));b.data('b',[x tm v],'pair full monotone sign reduction_monotone reduction_sign')
a=b.ax('c',1,2,'','Samples retained (%)',[17.2 3.5 9 9]);h=gobjects(1,2);T=[];
label={'Nominal','Effective'};hue={K.gray,K.navy};m={'s','o'};
for i=1:2
    v=sortrows(H(H(:,2)==i,:),[3 1]);x=(1:8)'+.217*(i-1.5);
    y=100*reshape(v(:,4),33,8)/(60001*3840);
    r=[min(y,[],1)' median(y,1)' max(y,[],1)'];
    b.range(a,x,r(:,1),r(:,3),hue{i},1.05);
    h(i)=b.dot(a,x,r(:,2),hue{i},m{i},4);
    T=[T;[i*ones(8,1) (1:8)' x r]];
end
set(a,'XLim',[.5 8.5],'XTick',1:8,'XTickLabel',{'I','K','I+B','D','I−B','K−B','A','B'},'YLim',[1.9 8.2],'YTick',2:2:8)
b.key(a,h,label);b.data('c',T,'metric field x min_pct median_pct max_pct')
a=b.ax('d',2,2,'Samples retained (%)','Time for 3840 counts (s)',[17.2 3.5]);
Y=[H 100*H(:,4)/(60001*3840)];
for i=1:2
    v=Y(Y(:,2)==i,:);h(i)=b.dot(a,v(:,7),v(:,5),hue{i},m{i},2.85,'white');
end
set(a,'XLim',[2.1 8.05],'XTick',2.5:1:7.5,'YLim',[min(1.7,.92*min(Y(:,5))) max(4.95,1.05*max(Y(:,5)))],'YTick',2:.5:4.5)
b.key(a,h,label);b.data('d',Y,'slot metric field retained_samples seconds error retained_pct')
b.finish()
end
