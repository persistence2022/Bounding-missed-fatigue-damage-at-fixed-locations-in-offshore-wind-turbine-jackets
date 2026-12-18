function fj_figproof(c,id)
b=fj_plate(c,id,2,61);K=b.c;d="results/theory/";
phase()
b.finish()
    function phase()
        root=d+"order/";h=b.read(root+"histories.csv");l=b.read(root+"lags.csv");
        q=b.read(root+"direction.csv");v=b.read(root+"loss.csv");
        A=h(h(:,1)==1,:);B=h(h(:,1)==2,:);x=A(:,2);
        a=b.ax('a',1,1,'Sample index','Stress at 0°');
        plot(a,[0 16],[0 0],'-','LineWidth',.65,'Color',K.rule);
        h1=b.line(a,x,A(:,7),K.navy,'-','o',[],1.05);
        h2=b.line(a,x,B(:,7),K.green,'--','x',[],1.15);
        set(a,'XLim',[-.25 16.25],'YLim',[-3.55 3.55],'YTick',-3:1:3,'XTick',0:2:16)
        b.key(a,[h1 h2],{'History A','History B'});
        b.data("a",[x A(:,5:7) B(:,5:7)],'index axial_A bending_A stress_A axial_B bending_B stress_B')
        a=b.ax('b',2,1,'Lag in samples','Normalized lag product',[16.8 3]);
        assert(isequal(l(:,2:5),l(:,6:9)))
        Y=l(:,2:5)./[75 15 15 3];
        plot(a,[0 16],[0 0],'-','LineWidth',.65,'Color',K.rule);
        h1=b.line(a,x,Y(:,1),K.navy,'-','o',1:2:17,1.1);
        h2=b.line(a,x,Y(:,4),K.green,'--','s',2:2:16,1);
        h3=b.line(a,x,Y(:,3),K.purple,'-.','^',2:2:16,.95);
        set(a,'XLim',[-.25 16.25],'YLim',[-.76 1.1],'YTick',-.5:.5:1,'XTick',0:2:16)
        b.key(a,[h1 h2 h3],{'Axial','Bending','Cross'});
        b.data("b",[x Y l(:,2:end)],'lag norm11 norm21 norm12 norm22 A11 A21 A12 A22 B11 B21 B12 B22')
        a=b.ax('c',1,2,'Section angle (°)','Cubic range sum');
        U=q(q(:,1)==1,:);V=q(q(:,1)==2,:);
        h1=b.line(a,U(:,2),U(:,4),K.navy,'-','o',1:120:721);
        h2=b.line(a,V(:,2),V(:,4),K.green,'--','s',1:120:721);
        set(a,'XLim',[-3 183],'XTick',0:30:180,'YLim',[103 199],'YTick',110:20:190)
        b.key(a,[h1 h2],{'History A','History B'});
        b.data("c",[U(:,2) U(:,4) V(:,4)],'angle_deg cubic_A cubic_B')
        a=b.ax('d',2,2,'Knee range','Worst loss (%)');
        u=unique([(.6:.01:7)';sqrt(v(:,2))]);f0=@(r)r^3*min(u.^2,r^2);
        good=3*f0(3)+.5*f0(6);other=f0(3)+.5*f0(6)+2*f0(2)+2*f0(1);
        loss=100*(1-other./good);[in,idx]=ismember(sqrt(v(:,2)),u);
        assert(all(in) && max(abs(loss(idx)-v(:,5)*100))<1e-10)
        h1=b.line(a,u,loss,K.purple,'-','o',idx);
        h2=b.line(a,u,loss/2,K.green,'--','s',idx);
        set(a,'XLim',[.5 7.1],'YLim',[0 27],'XTick',1:7,'YTick',0:5:25)
        b.key(a,[h1 h2],{'Fixed choice','Random choice'});
        b.data("d",[u good other loss loss/2],'knee best other fixed_loss_pct randomized_loss_pct')
    end
end
