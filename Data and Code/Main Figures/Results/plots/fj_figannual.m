function fj_figannual(c,id)
tag="T";
b=fj_plate(c,id,3,56);
K=b.c;core="results/studies/"+tag+"_";L=b.read(core+"D/locations.csv");
assert(isequal(L,b.read(core+"I/locations.csv")))
pair="results/pairs/"+tag+"_D_from_"+tag+"_I/";
P=b.read(pair+"point.csv");q=readtable(b.path(core+"D/records.csv"),'TextType','string');
assert(height(q)==33&&sum(q.weight)>52559.99 && max(q.group)==11)
ref=["D","I"];V=4:2:24;law={'Air','CP','Free'};lc={K.navy,K.purple,K.green};
annual()
b.finish()
    function annual
        ix=P(1,2:3);sel=L(ix,2);y=zeros(3840,2);u=zeros(11,2);
        for j=1:2
            s=b.read(core+ref(j)+"/fixed.csv");y(:,j)=s(:,4);
            rec=b.read(core+ref(j)+"/record_values.csv");rec=sortrows(rec(rec(:,1)==ix(j),:),2);
            assert(all(rec(:,2)==q.slot))
            u(:,j)=accumarray(q.group,q.weight.*rec(:,5));
            assert(abs(sum(u(:,j))/y(ix(j),j)-1)<1e-11)
        end
        assert(all(max(y)==[y(ix(1),1) y(ix(2),2)]))
        a=b.ax('a',0,1,'Brace end index','Annual damage in air',[17 3.5]);
        E=(1:60)';A=reshape(max(reshape(y,64,120),[],1),60,2);
        g=[10^(floor(log10(min(A,[],'all'))*2)/2-.08),10^(ceil(log10(max(A,[],'all'))*2)/2+.21)];
        sy=10.^(-3:2);
        set(a,'YScale','log','YMinorGrid','off','YLim',g,'YMinorTick','off','XLim',[0 61],'XTick',[1 5:5:60],...
            'YTick',sy,'YTickLabel',{'0.001','0.01','0.1','1','10','100'})
        for j=1:60,plot(a,[j j],A(j,:),'-','Color',K.rule,'LineWidth',1.02);end
        h=b.dot(a,E,A(:,1),K.D,'o',4.55);
        t=b.dot(a,E,A(:,2),K.I,'s',4.3,'white');
        for j=1:2
            k=sel(j);b.mark(a,k,A(k,j)*1.87,ref(j)+"  "+string(k),K.(ref(j)),'center',8.4,'bold');
        end
        b.key(a,[h t],{'Dynamic end actions (D)','Static transfer (I)'});
        b.data("a",[E L(1:64:end,3:4) A],'section joint member D I')
        ymax=ceil(max(y,[],'all')*1.04);
        for j=1:2
            k=sel(j);idx=(k-1)*64+[1:64 1];axisname=sprintf('Angle at J%d-M%d (°)',L(ix(j),3),L(ix(j),4));
            a=b.ax(char('a'+j),j,2,axisname,'Annual damage in air',[16.8 3.9]);
            x=(0:64)'*360/64;v=y(idx,:);
            q1=1:8:65;q2=5:8:65;if j==1,q1(abs(x(q1)-L(ix(j),6))<13)=[];else,q2(abs(x(q2)-L(ix(j),6))<13)=[];end
            h=b.line(a,x,v(:,1),K.D,'-','o',q1);
            t=b.line(a,x,v(:,2),K.I,'--','s',q2);
            col=K.(ref(j));p=b.dot(a,L(ix(j),6),y(ix(j),j),col,'d',6.25);
            set(a,'YLim',[0 ymax],'XLim',[0 360],'XTick',0:60:360)
            b.key(a,[h t p],{'D','I',"Global peak in "+ref(j)});
            b.data(string(char('a'+j)),[idx' x v],'position degrees D I')
        end
        a=b.ax('d',1,3,'Mean wind speed (m/s)','Share of annual damage (%)',[16.8 3.3]);
        g=100*u./sum(u,1);h=b.line(a,V,g(:,1),K.D,'-','o');t=b.line(a,V,g(:,2),K.I,'--','s');
        set(a,'XLim',[3.45 24.55],'XTick',V,'YLim',[0 5*ceil(max(g,[],'all')*1.05/5)])
        b.key(a,[h t],{'D at its peak','I at its peak'});
        b.data("d",[V' u g],'speed_mps D I D_pct I_pct')
        a=b.ax('e',2,3,'','Loss at transferred position (%)',[16.8 3.3]);
        R=b.read("results/pairs/"+tag+"_I_from_"+tag+"_D/point.csv");
        s=[P;R];x=[1:3 4.6:6.6];t=100*s(:,11:12);
        assert(max(abs(sum(t,2)-100*s(:,10)))<1e-9)
        item=bar(a,x,t,'stacked','BarWidth',.66,'EdgeColor','none');
        item(1).FaceColor=K.navy;item(2).FaceColor=K.orange;
        set(a,'YLim',[0 102],'XLim',[.28 7.32],'XTick',x,'XTickLabel',[law law],'YTick',0:20:100)
        text(a,[2 5.6],[-25 -25],{'I selected, D scored','D selected, I scored'},'HorizontalAlignment','center',...
            'FontSize',8.5,'FontName','Times New Roman','Color',K.ink,'Clipping','off');
        b.key(a,item,{'End','Angle within end'});
        b.data("e",[x' [ones(3,1);2*ones(3,1)] s(:,[1 2 3]) t],'x reference law best transferred end_loss_pct angle_loss_pct')
    end
end
