function fj_figaugment(c,id)
b=fj_plate(c,id,2,63);K=b.c;
s="results/augmentation/";m=b.read(s+"design/summary.csv");
p=b.read(s+"transfer/summary.csv");assert(height(m)==39&&height(p)==72);
a=b.ax('a',1,1,'Fraction in record 1','Weighted count',[16 4]);
x=unique([(0:.01:1)';1/3;2/3]);q=[1+99*x 100-99*x 67+0*x 50+0*x];
h(1)=b.line(a,x,max(q(:,1:2),[],2),K.navy,'-','o',[1 11 21 31 42 62 73 83 93 103]);
h(2)=b.line(a,x,q(:,3),K.red,'--','s',6:10:length(x));
h(3)=b.line(a,x,q(:,4),K.gray,':','none',[],1.1);
set(a,'XTick',0:.2:1,'XLim',[-.02 1.02],'YLim',[42 104],'YTick',50:10:100)
b.key(a,h,{'Best of 1, 2','Site 3','Site 4'});
b.data("a",[x q max(q(:,1:2),[],2)./max(q,[],2)],'fraction site1 site2 site3 site4 recovered')
a=b.ax('b',2,1,'Target retention (%)','Locations retained',[16 4]);
g=[3:5;8:10;11:13];u=zeros(9,3);
for j=1:3
    for w=1:3
        y=m(m(:,3)==w & ismember(m(:,2),g(j,:)),:);
        assert(isequal(y(:,2)',g(j,:)))
        u((j-1)*3+w,:)=y(:,7)';
    end
end
cs={K.navy,K.green,K.purple};pt={'o','s','^'};idx=[1 2 3 4.8 5.8 6.8 8.6 9.6 10.6]';
for j=1:3
    h(j)=b.dot(a,idx+.295*(j-2),u(:,j),cs{j},pt{j},4.8,'white');
end
for j=1:2,plot(a,[1 1]*(3.9+3.8*(j-1)),[2 20],'-','Color',K.rule,'LineWidth',.7);end
for j=1:3
    names={'D','I','Both'};
    b.mark(a,idx(j*3-1),18.15,names{j},K.ink,'center',8.5,'bold');
end
set(a,'XTick',idx,'XTickLabel',repmat({'99','95','90'},1,3),'XLim',[.3 11.3],'YLim',[2 19.8],'YTick',4:4:16)
b.key(a,h,{'Reselect','Keep R','Union'});
b.data('b',[m(:,1:5) m(:,7:8) m(:,15:16)],'decision rule level target original size added separate_or_own joint')
pt={'v','o','s','d','^'};cs={K.gray,K.navy,K.green,K.red,K.purple};letters=["D","I"];
axeslist=gobjects(1,2);top=10;
for j=1:2
    a=b.ax(char('b'+j),j,2,"Target retention (%)","Worst loss in "+letters(j)+" (%)",[16 4]);axeslist(j)=a;
    y=zeros(3,5);data=[];cases=[g(j,1:2) 11 12];
    for t=1:3
        z=p(p(:,2)==j*3 & p(:,4)==t,:);assert(isequal(z(:,3)',cases))
        y(t,:)=100*(1-[z(1,11) z(:,7)']);
        data=[data;repmat(t,5,1) [0;z(:,3)] [z(1,10);z(:,6)] [z(1,11);z(:,7)] [z(1,12);z(:,8)]];
        plot(a,t+[-.41 .41],100*(1-z(1,5))*[1 1],':','Color',K.axis,'LineWidth',1.25)
    end
    for k=1:5,h(k)=b.dot(a,(1:3)'+(k-3)*.135,y(:,k),cs{k},pt{k},5.3,'white');end
    top=max([top;y(:)]);
    set(a,'XTick',1:3,'XTickLabel',{'99','95','90'},'XLim',[.5 3.5])
    b.key(a,h,{'R','Reselect','Keep','B1','B2'});
    b.data(string(char('b'+j)),data,'level rule size lower upper')
end
set(axeslist,'YLim',[-.045 1.09]*top)
b.finish()
end
