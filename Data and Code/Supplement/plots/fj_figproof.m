function fj_figproof(c,id)
b=fj_plate(c,id,2,61);K=b.c;d="results/theory/";
switch id
    case "S6",ring
    case "S7",mixture
end
b.finish()
    function ring()
        root=d+"ring/";R=b.read(root+"profiles.csv");Q=b.read(root+"direct.csv");
        Y=b.read(root+"models.csv");t=b.read(root+"knee_envelope.csv");
        P=b.read("inputs/ring_pulses.csv");B=P(:,1:3);n=P(:,4);
        E=acosd(.8);ang=R(:,1);m=R(:,2:5)./max(R(:,2:5),[],1);
        a=b.ax('a',1,1,'Section angle (°)','Fraction of maximum',[16.5 4.7]);
        y=[0 1.055];b.band(a,-E,E,y,K.panel);
        h1=b.line(a,ang,m(:,1),K.purple,'--','o',1:180:1441,1.1);
        h2=b.line(a,ang,m(:,2),K.navy,'-','s',91:180:1441,1.1);
        set(a,'XLim',[-183 183],'YLim',y,'YTick',0:.25:1,'XTick',-180:60:180)
        b.key(a,[h1 h2],{'Cubic law','Fifth power'});
        b.data("a",[ang m(:,1:2) R(:,6)],'angle_deg cubic fifth inner_sector')
        a=b.ax('b',2,1,'Section angle (°)','Fraction of maximum',[16.5 4.7]);
        y=[.41 1.045];b.band(a,-E,E,y,K.panel);
        h1=b.line(a,ang,m(:,3),K.navy,'--','o',1:180:1441);
        h2=b.line(a,ang,m(:,4),K.green,'-','s',91:180:1441);
        set(a,'XLim',[-183 183],'YLim',y,'YTick',.5:.1:1,'XTick',-180:60:180)
        b.key(a,[h1 h2],{'Sharp knee','Smooth transition'});
        b.data("b",[ang m(:,3:4) R(:,6)],'angle_deg sharp smooth inner_sector')
        a=b.ax('c',1,2,'Knee range','Governing angle (°)',[16 3]);
        st=@(p)mod((p-1)*360/64+180,360)-180;
        ax=sqrt(t(2:end,1));xlim0=[.047 3.25];set(a,'XScale','log');
        b.band(a,xlim0(1),xlim0(2),[-E E],K.panel);
        xp=reshape([xlim0(1);repelem(ax,2);xlim0(2)],2,[]);
        yp=repmat(st(t(:,3))',2,1);labels=st(Y(:,5));
        h1=plot(a,xp,yp,'LineWidth',2.25,'Color',K.navy);
        ix=find(Y(:,1)>.048 & Y(:,1)<=3.16);
        ix=ix(1:12:end);ix=sort([ix(abs(log(Y(ix,1)))>.21);find(Y(:,1)==1);find(Y(:,1)>.875&Y(:,1)<.905,1);find(Y(:,1)>1.06&Y(:,1)<1.125,1,'last')]);
        h2=b.dot(a,Y(ix,1),labels(ix),K.green,'o',3.6,'white');
        set(a,'XLim',xlim0,'XTick',[.05 .1 .2 .5 1 2 3],'XTickLabel',{'0.05','0.1','0.2','0.5','1','2','3'},...
            'YLim',[-156 156],'YTick',-120:60:120)
        b.key(a,[h1(1) h2],{'Sharp intervals','Smooth samples'});
        b.data("c_intervals",[xp' yp(1,:)'],'from_knee to_knee governing_deg');
        b.data("c_points",[Y(ix,1) labels(ix)],'knee governing_deg');
        a=b.ax('d',2,2,'Transition range','Peak loss (%)',[16 3]);
        x=unique([(.70:.0005:1.30)';1]);
        M=B*[ones(1,64);cosd(Q(:,2))';sind(Q(:,2))'];M=max(M,0);
        miss=zeros(length(x),2);ret=Q(:,12)>0;sel=Q(:,11)>0;
        for z=1:length(x)
            pay=n'*(M.^5./(1+M.^2/x(z)^2));
            miss(z,:)=100*(1-[max(pay(ret)) max(pay(sel))]/max(pay));
        end
        assert(max(miss(:,2))<1e-8 && abs(miss(x==1,1)-100*Y(Y(:,1)==1,7))<1e-9)
        h1=b.line(a,x,miss(:,1),K.navy,'-','o',find(x==1),1.3);
        h2=b.line(a,x,miss(:,2),K.green,'--','s',1:200:length(x));
        set(a,'XLim',[.692 1.31],'XTick',.7:.1:1.3,...
            'YLim',[-.6 ceil(max(miss(:,1)))+1]);
        b.key(a,[h1 h2],{'Sharp winners','Full family'});
        b.mark(a,1.065,7.18,sprintf('%.4f%%',miss(x==1,1)),K.navy,'left');
        b.data("d",[x miss],'transition sharp_loss_pct family_loss_pct');
    end
    function mixture()
        R=b.read(d+"integer.csv");Z=b.read(d+"knee.csv");U=b.read(d+"smooth.csv");Y=b.read(d+"power.csv");
        m=(R(:,6:9)-R(6,6:9))/7560;
        a=b.ax('a',1,1,'Knee range','Scaled score difference');
        offset=(-2:2)*.14;
        for u=1:5
            xx=(1:4)+offset(u);colours={K.navy,K.navy,K.navy,K.navy,K.green};
            t={'+','^','s','d','o'};
            hh(u)=b.dot(a,xx,m(u,:),colours{u},t{u},5,colours{u});
            for i0=1:4
                plot(a,[xx(i0) xx(i0)],[0 m(u,i0)],'Color',colours{u},'LineWidth',.8)
            end
        end
        set(a,'XLim',[.45 4.55],'XTick',1:4,'YLim',[-1.6 7.65],'YTick',[-1 0 2 4 6 7])
        b.key(a,hh,{'A','B','C','D','H'});
        b.data("a",[(1:4)' m(1:5,:)'],'knee A B C D H')
        a=b.ax('b',2,1,'Knee range','Peak loss of H (%)');
        ratio=100*(1-Z(:,6)./max(Z(:,2:5),[],2));
        h=b.line(a,Z(:,1),ratio,K.navy,'-','o',find(ismember(Z(:,1),1:4)));
        set(a,'XLim',[0 5.05],'YLim',[0 ceil(max(ratio))+3],'XTick',0:5)
        b.key(a,h,{'Single sharp knee'});
        b.data("b",[Z(:,1) ratio],'knee loss_pct')
        a=b.ax('c',1,2,'Power exponent','Peak loss of H (%)');
        Y=Y(Y(:,1)>=3&Y(:,1)<=5,:);ratio=100*(1-Y(:,6)./max(Y(:,2:5),[],2));
        h=b.line(a,Y(:,1),ratio,K.purple,'-','s',1:20:length(Y));
        set(a,'XLim',[2.96 5.04],'XTick',3:.5:5,'YLim',[0 ceil(max(ratio))+3])
        b.key(a,h,{'Power law'});
        b.data("c",[Y(:,1) ratio],'exponent loss_pct')
        a=b.ax('d',2,2,'Transition range','Relative advantage of H (%)');
        r=100*(1-max(U(:,7:10),[],2)./U(:,11));f0=U(:,2)>=1.8&U(:,2)<=5.1;xx=U(f0,2);
        yl=[floor(min(r(f0)))-.5 ceil(max(r))+.5];z=sqrt([20/3 (67+sqrt(13129))/10]);
        patch0=b.band(a,z(1),z(2),yl,K.panel);
        plot(a,[1.8 5.1],[0 0],'Color',K.axis,'LineWidth',.65)
        h=b.line(a,xx,r(f0),K.green,'-','o',find(abs(xx-3)<1e-10));
        set(a,'XLim',[1.8 5.1],'XTick',2:.5:5,'YLim',yl)
        b.key(a,[h patch0],{'Smooth transition','H governs'});
        b.data("d",[xx r(f0) double(xx>z(1)&xx<z(2))],'transition advantage_pct inside')
    end
end
