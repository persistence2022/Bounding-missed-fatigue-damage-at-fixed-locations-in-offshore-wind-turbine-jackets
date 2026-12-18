function fj_figtransfer(c,id)
b=fj_plate(c,id,3,58);K=b.c;
src="results/pairs/";x=(4:2:24)';tags=["D","I"];styles={'-','--'};symbols={'o','s'};col={K.D,K.I};
A=b.ax('a',1,1,'Mean wind speed (m/s)','Peak ratio in air',[17 4]);
B=b.ax('b',2,1,'Mean wind speed (m/s)','Location loss in air (%)',[17 4]);
h=gobjects(2,1);k=h;plot(A,[3 25],[1 1],':','Color',K.axis,'LineWidth',.9);stat=[];
for j=1:2
    s=tags(j);
    f=src+"W_"+s+"_from_R_"+s+"/";t=b.read(f+"individual.csv");
    q=t(t(:,2)==1,:);assert(all(q(:,1)==(1:11)'));
    h(j)=b.line(A,x,1./q(:,7),col{j},styles{j},symbols{j},1:11,1.13);
    k(j)=b.line(B,x,100*q(:,11),col{j},styles{j},symbols{j},1:11,1.13);
    stat=[stat;repmat(j,11,1) x q(:,[3 4 5 6]) 1./q(:,7) q(:,11:13)];
end
set(A,'XTick',x,'XLim',[3.3 24.7],'YLim',[.978 1.018],'YTick',.98:.01:1.01)
set(B,'XTick',x,'XLim',[3.3 24.7],'YLim',[-.024 .45],'YTick',0:.1:.4)
b.key(A,h,{'D   45° / 0°','I   45° / 0°'});b.key(B,k,{'D   0° to 45°','I   0° to 45°'});
b.data('ab',stat,'path speed_mps heading_site aligned_site heading_peak aligned_peak ratio loss end_loss angle_loss')
for j=1:2
    if j==1
        q=["W_D","R_D";"R_D","W_D";"W_I","R_I";"R_I","W_I"];
        labels={'RD to WD','WD to RD','RI to WI','WI to RI'};
    else
        q=["R_D","R_I";"R_I","R_D";"W_D","W_I";"W_I","W_D"];
        labels={'RI to RD','RD to RI','WI to WD','WD to WI'};
    end
    a=b.ax(char('b'+j),j,2,'','Worst choice loss (%)',[17 4 9 10]);r=[];
    for k=1:4
        root=src+q(k,1)+"_from_"+q(k,2)+"/";
        d=b.read(root+"point.csv");v=b.read(root+"common_knee.csv");t=b.read(root+"universal.csv");
        z=[max(d(:,10)) 1-v(1) 1-min(t(:,3))];assert(all(diff(z)>-1e-6));
        r=[r;k d(:,10)' z 1-min(t(:,4))];
    end
    g=bar(a,1:4,100*r(:,5:7),.82,'EdgeColor','none');
    g(1).FaceColor=K.gray;g(2).FaceColor=K.green;g(3).FaceColor=K.navy;
    set(a,'XTick',1:4,'XTickLabel',labels,'XLim',[.5 4.5],'YLim',[0 110*max(.01,max(r(:,7)))])
    if j==1
        assert(all(r(:,6)>0))
        for g0=1:4
            text(a,g0+.07,100*r(g0,6)+.49,sprintf('%.4f',100*r(g0,6)),...
                'HorizontalAlignment','right','Color',K.green,'FontSize',8.4);
        end
    end
    b.key(a,g,{'Three laws','All knees','Full family'});
    b.data(string(char('b'+j)),r,'contrast air cp free worst_standard common_knee unrestricted_upper unrestricted_lower')
end
cohorts=["R","R08","R09","pool","W"];subjects={'R07','R08','R09','R08+09','W'};
pt={'o','s','^'};tint={K.navy,K.purple,K.green};mark={'99%','95%','90%'};lim=[];ax=gobjects(1,2);
for j=1:2
    label="Worst loss in "+tags(j)+" (%)";
    a=b.ax(char('d'+j),j,3,'',label,[17 4 9 10]);ax(j)=a;
    z=[];
    for i=1:5
        s=b.read("results/holdout/"+cohorts(i)+"_"+tags(j)+"/summary.csv");
        w=s(5:7,:);assert(all(w(:,8)==[.99;.95;.90]))
        z=[z;repmat(i,3,1) w(:,[1 2 3 5 6 8 10 11])];
    end
    h=gobjects(3,1);
    for g=1:3
        y=z(g:3:end,:);x=y(:,1)+.216*(g-2);
        assert(all(y(:,3)==y(1,3)))
        for i=1:5
            plot(a,x(i)+[-.086 .086],100*(1-y(i,7))*[1 1],'-','Color',tint{g},'LineWidth',1.04);
        end
        h(g)=b.dot(a,x,100*(1-y(:,5)),tint{g},pt{g},4.83,'white');
        mark{g}=sprintf('%d%% (%d)',round(100*y(1,7)),y(1,3));
    end
    lim=[lim;100*(1-z(:,5))];
    set(a,'XTick',1:5,'XTickLabel',subjects,'XLim',[.5 5.5])
    b.key(a,h,mark);
    b.data(string(char('d'+j)),z,'cohort rule count annual_loss lower upper target met records')
end
set(ax,'YLim',[-.04 1.10]*max([10;lim]))
b.finish()
end
