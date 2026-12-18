function fj_figinfluence(c,id)
b=fj_plate(c,id,3,56.5);K=b.c;src="results/observation/influence/";
U=b.read(src+"windows.csv");J=b.read(src+"weight.csv");P=b.read(src+"profile.csv");A=b.read(src+"delete_unit.csv");
sets={323:326,427:429};mark='abcdef';cls={K.navy,K.green};sym={'o','s'};ls={'-','--'};desc={'Cubic','Fifth power'};
for k=1:2
    r=sets{k};l=mark(k);
    a=b.ax(l,k,1,'Record number','Channel 2 (native units)',[17 4]);tab=[];
    for u=r
        q=U(U(:,1)==u,:);assert(height(q)==600 && isequal(q(:,2),(0:599)'))
        x=(q(:,2)+.5)/600*.94+u-.47;
        h1=patch(a,[x;flipud(x)],[q(:,8);flipud(q(:,10))],[1 1 1],'FaceColor',K.aqua,'EdgeColor','none');
        h2=b.line(a,x,q(:,4),K.navy,'-','none',[],.78);
        tab=[tab;q(:,[1 2 4 8 10]) x];
    end
    set(a,'XTick',r,'XLim',[min(r)-.5 max(r)+.5],'YLim',[-196 400],'YTick',-150:100:350)
    b.key(a,[h1 h2],{'One-second range','Mean'});
    b.data(l,tab,'block start_s mean2 min2 max2 plot_x')
end
a=b.ax('c',1,2,'Records in descending order','Cumulative share at 90° (%)',[17 4]);tab=[];h=gobjects(1,2);
set(a,'XScale','log','XLim',[.87 605],'XTick',[1 3 10 30 100 300],'XTickLabel',{'1','3','10','30','100','300'},'YLim',[0 106],'YTick',0:20:100)
for k=1:2
    q=J(J(:,1)==2*k+1,:);[v,w]=sort(q(:,8),'descend');z=cumsum(v);assert(abs(z(end)-1)<1e-10)
    t=(1:numel(v))';
    h(k)=b.line(a,t,z*100,cls{k},ls{k},sym{k},[1 3 10 30 100 300 475]);
    tab=[tab;q(w,[1 2 3 4 5 8]) t z];
end
b.key(a,h,desc);b.data('c',tab,'order block day file chunk fraction rank cumulative');
a=b.ax('d',2,2,'Contribution removed at 90° (%)','Lead over runner-up (%)',[17 4]);h=gobjects(1,2);
for k=1:2
    q=A(A(:,1)==2*k+1,:);assert(all(q(:,8)==90))
    h(k)=b.dot(a,q(:,5)*100,q(:,11)*100,cls{k},sym{k},3.7,'white');
end
set(a,'XLim',[-3 85],'XTick',0:20:80,'YLim',[0 1.1*max(A(:,11))*100])
b.key(a,h,desc);b.data('d',A(:,[1:5 8 11]),'order unit id removed fixed_share angle lead');
leg={'Record','Shape','File'};cc={K.D,K.purple,K.I};typ={'-','--',':'};pts={'o','s','^'};
for k=1:2
    l=mark(4+k);yl=["Relative cubic sum (%)","Relative fifth-power sum (%)"];
    a=b.ax(l,k,3,'Sensor direction (°)',yl(k),[17 4]);tab=[];g=gobjects(1,3);
    for u=1:3
        q=P(P(:,1)==2*k+1&P(:,2)==u&P(:,3)>=56&P(:,3)<=124,:);
        assert(max(q(:,4))>.9999)
        g(u)=b.line(a,q(:,3),q(:,4)*100,cc{u},typ{u},pts{u},u:3:height(q));
        [~,i]=max(q(:,4));b.dot(a,q(i,3),q(i,4)*100,cc{u},pts{u},4.35);
        tab=[tab;q];
    end
    set(a,'XLim',[54 126],'XTick',60:15:120,'YLim',[floor(min(tab(:,4))*10)*10-2 104])
    b.key(a,g,leg);b.data(l,tab,'order rule angle relative');
end
b.finish()
end
