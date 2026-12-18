function fj_figspace(c,id)
if id=="S8",b=fj_plate(c,id,2,62);else,b=fj_plate(c,id,4,51);end
K=b.c;
switch id
    case "S8",costs
    case "S9",members
end
b.finish()
    function costs
        u="results/theory/transfer/";w="results/theory/pulses/";
        A=b.read(u+"tangent.csv");B=b.read(u+"factor.csv");
        S=b.read(w+"summary.csv");X=b.read(w+"waveforms.csv");
        m=jsondecode(fileread(b.path(u+"sharp.json")));a0=m.a;b0=m.b;
        A=A(A(:,1)>.895&A(:,1)<1.155,:);
        if ~any(A(:,1)==1),A=sortrows([A;1 1 m.slope-m.offset m.slope-m.offset],1);end
        a=b.ax('a',1,1,'Range divided by knee range','Cost above convex envelope (%)',[16.8 3.2]);
        i=100*(A(:,2)./A(:,3)-1);x=A(:,1);
        p=b.band(a,a0,b0,[-.24 5.55],K.panel);
        h=b.line(a,x,i,K.navy,'-','o',find(ismember(x,[a0 1 b0])),1.25);
        set(a,'XLim',[.9 1.15],'XTick',.9:.05:1.15,'YLim',[-.24 5.55],'YTick',0:5)
        [t,ix]=max(i);b.mark(a,x(ix)+.011,t+.04,sprintf('%.4f%%',t),K.navy,'left');
        b.key(a,[h p],{'Sharp knee','Tangent interval'});
        b.data("a",[A i],'range sharp envelope tangent excess_pct');
        a=b.ax('b',2,1,'Absolute coefficient sum','Damage ratio bound',[16 3.5]);
        use=B(:,1)>=.96-1e-12&B(:,1)<=1.02+1e-12;A=B(use,:);x=A(:,1);
        b.band(a,m.threshold,1,[.807 1.168],K.sand);
        plot(a,[.96 1.02],[1 1],'-','Color',K.axis,'LineWidth',.65)
        h=b.line(a,x,A(:,2),K.navy,'-','o',find(abs(x-m.threshold)<1e-11),1.35);
        t=b.line(a,x,A(:,4),K.purple,'--','o',1:19:numel(x),1.05);
        r=b.line(a,x,A(:,5),K.green,'-.','s',7:19:numel(x),1.05);
        plot(a,[m.threshold m.threshold],[.807 .989],':','LineWidth',.85,'Color',K.ink)
        set(a,'XLim',[.96 1.02],'YLim',[.807 1.168],'YTick',.85:.05:1.15,'XTick',.96:.01:1.02)
        b.mark(a,m.threshold+.002,.842,sprintf('%.4f',m.threshold),K.navy,'left');
        b.key(a,[h t r],{'Full family','Cubic','Fifth'});
        b.data("b",[A double(x>m.threshold&x<1)],'cost factor direct cubic fifth interval');
        a=b.ax('c',1,2,'First range divided by knee range','Second range ratio',[16.8 3.1]);
        R=X(X(:,1)==0&X(:,2)==59,:);xy=abs(R(:,4:5));
        sel=ceil(R(:,3)/64)~=59;
        z=R(:,6);z(~sel)=0;[~,q]=max(z);z=R(:,7);z(~sel)=0;[~,p]=max(z);
        v=3747;assert(q==895&&p==1252)
        x=(.83:.001:1.17)';y=(2-x.^3).^(1/3);
        d=2-min(x.^3,x.^5);f=max(d.^(1/5),d.^(1/3));
        h=b.line(a,x,y,K.purple,'--','none',[],1.05);
        t=b.line(a,x,f,K.navy,'-','none',[],1.25);
        ids=find(sel & all(xy>.842,2)&all(xy<1.158,2)&prod(R(:,4:5),2)>0);
        b.dot(a,xy(ids,1),xy(ids,2),K.gray,'o',2.6,'white');
        r=b.dot(a,xy(v,1),xy(v,2),K.green,'d',6.5);
        b.dot(a,xy(q,1),xy(q,2),K.purple,'s',5.4);
        set(a,'XLim',[.83 1.17],'YLim',[.83 1.17],'XTick',.85:.05:1.15,'YTick',.85:.05:1.15)
        b.key(a,[h t r],{'Cubic','Sharp knee','Target'});
        b.data("c_contours",[x y f],'first cubic sharp')
        b.data("c_samples",[R([ids;v],:) double([ids;v]==q) double([ids;v]==v)],...
            'wall target position x y cubic sharp fifth smooth50 cubic_winner target_sample')
        a=b.ax('d',2,2,'Reciprocal transition exponent','Lower bound on advantage (%)',[16.7 3.2]);
        s=S(S(:,1)==0&S(:,2)==59&(S(:,4)>=10|S(:,4)==0),:);
        j=1./s(:,4);j(isinf(j))=0;[x,z]=sort(j);s=s(z,:);
        L=100*s(:,12);t=1/(5.5+sqrt(30));
        h=b.band(a,t,.104,[-3.87 2.32],K.panel);
        plot(a,[-.004 .104],[0 0],'-','Color',K.axis,'LineWidth',.68);
        p=b.line(a,x,L,K.green,'-','o',2:numel(x),1.12);
        r=b.dot(a,0,L(1),K.navy,'d',5.5);
        b.mark(a,.007,L(1),sprintf('%.4f%%',L(1)),K.navy,'left');
        set(a,'XLim',[-.004 .104],'YLim',[-3.87 2.32],'XTick',0:.02:.10,'YTick',-3:2)
        b.key(a,[r p h],{'Sharp','Smooth','Convex'});
        b.data("d",[x s(:,[4 6 9 10]) L],'reciprocal exponent fixed outer_sampled outer_upper margin_pct');
    end
    function members
        root="results/space/prior/";T=b.read(root+"margin.csv");Q=b.read(root+"summary.csv");
        V=T(T(:,2)==2&T(:,3)==2,:);A=V(V(:,1)<5,:);p=A(:,5);x=A(:,4);y=5-A(:,1);
        a=b.ax('a',0,1,'Brace end index in the three-leg model','',[28 4 9 13]);
        set(a,'YGrid','off','XGrid','off')
        for j=0:2
            b.band(a,20*j+.5,20*j+10.5,[.5 4.5],K.panel);
        end
        h=b.dot(a,x(p==0),y(p==0),K.gray,'o',3.4,'white');
        i=b.dot(a,x(p==1),y(p==1),K.green,'s',4.8);
        q=b.dot(a,x(p==2),y(p==2),K.red,'d',5.3);
        set(a,'YLim',[.5 4.5],'XLim',[.5 60.5],'YTick',1:4,'XTick',[1 5:5:60],...
            'YTickLabel',{'Full','Factors','Thickness','Nominal'})
        b.key(a,[h i q],{'Excluded','One pulse','Two pulses'});
        b.data("a",[x y p A(:,6:7)],'end_index ordinate classification lower upper');
        for j=4:5
            t=V(V(:,1)==j,:);s=t(:,4);z=t(:,5)==1;bounds=t(:,7);bounds(z)=t(z,6);
            if j==4
                a=b.ax('b',0,2,'Brace end index in the three-leg model','Influence ratio',[28 4]);
                xr=[.5 60.5];yr=[.38 1.83];xt=[1 5:5:60];yt=.4:.3:1.9;
                tags=["16","46","47"];
            else
                a=b.ax('c',1,3,'End index on one face of the four-leg model','Influence ratio',[16.8 3.1]);
                xr=[.25 32.75];yr=[.52 1.24];xt=[1 4:4:32];yt=.6:.1:1.2;
                assert(all(reshape(z,32,4)==z(1:32),'all'))
                dispZ=reshape(bounds,32,4);
                assert(max(max(dispZ,[],2)-min(dispZ,[],2))<.005)
            end
            n=min(numel(s),floor(xr(2)));s=s(1:n);z=z(1:n);bounds=bounds(1:n);
            if j==5
                b.band(a,.5,8.5,yr,K.panel);b.band(a,16.5,24.5,yr,K.panel);
            end
            plot(a,xr,[1 1],'Color',K.rule,'LineWidth',.58)
            h=b.line(a,xr,repmat(5*(108/125)^2/(1+4*(108/125)^2.5),1,2),K.red,'--','none',[],.93);
            for ii=1:n
                plot(a,[s(ii) s(ii)],[1 bounds(ii)],'-','LineWidth',.78,'Color',K.rule);
            end
            l=b.dot(a,s(~z),bounds(~z),K.gray,'o',3.7,'white');
            r=b.dot(a,s(z),bounds(z),K.green,'s',3.95);
            if j==4
                b.dot(a,s(16),bounds(16),K.navy,'o',4.05);
                b.dot(a,s(46:47),bounds(46:47),K.navy,'s',4.05);
                b.mark(a,16,.75,tags(1),K.navy);
                b.mark(a,46,1.55,tags(2),K.navy);
                b.mark(a,47,1.375,tags(3),K.navy,'left');
            end
            set(a,'XLim',xr,'YLim',yr,'XTick',xt,'YTick',yt)
            b.key(a,[l r h],{'Upper','Lower','Cutoff'});
            b.data(string(char('b'+j-4)),[t(:,4:7) double(t(:,4)<=n)],'section decision lower upper drawn');
        end
        a=b.ax('d',2,3,'Rank among required ends','Loss if omitted (%)',[16.8 3.1]);
        u=sort(V(V(:,1)==4&V(:,5)==1,9))*100;v=sort(V(V(:,1)==5&V(:,5)==1,9))*100;
        l=b.line(a,1:numel(u),u,K.navy,'-','s',1:2:numel(u));
        h=b.line(a,1:numel(v),v,K.purple,'--','o',1:4:numel(v));
        set(a,'XLim',[0 49],'YLim',[-1 88],'XTick',[1 8:8:48],'YTick',0:20:80)
        b.key(a,[l h],{'Three legs','Four legs'});
        b.data("d",[3*ones(18,1) (1:18)' u;4*ones(48,1) (1:48)' v],'legs rank loss_pct');
        a=b.ax('e',1,4,'Sufficient coefficient radius (%)','',[24 3.9]);
        y=(5:-1:1)';u=100*Q(Q(:,2)==2&Q(:,3)==1,9);v=100*Q(Q(:,2)==2&Q(:,3)==2,9);
        for k=1:5,plot(a,[u(k) v(k)],[y(k) y(k)],'Color',K.rule,'LineWidth',1.85);end
        l=b.dot(a,u,y,K.purple,'o',5.65,'white');h=b.dot(a,v,y,K.green,'s',4.8);
        set(a,'XScale','log','XLim',[.117 2.13],'YLim',[.45 5.55],'XTick',[.15 .25 .5 1 2],...
            'XTickLabel',{'0.15','0.25','0.5','1','2'},'XMinorTick','off','XMinorGrid','off','YTick',1:5,'YTickLabel',...
            {'Four legs','Full','Factors','Thickness','Nominal'},'XGrid','on','YGrid','off')
        b.key(a,[l h],{'Convex laws','Full family'});
        b.data("e",[Q(Q(:,2)==2&Q(:,3)==1,1) y u v],'model ordinate convex_pct full_pct');
        a=b.ax('f',2,4,'Perturbation limit (%)','Certified ends (%)',[16.8 3.2]);
        colors={K.gray,K.navy,K.purple};styles={':','-','--'};pts={'^','s','o'};
        z=0;hh=gobjects(3,1);YY=[];
        for j=[1 4 5]
            z=z+1;u=100*V(V(:,1)==j,12);
            xx=unique([.125;u(u>.125&u<50);50]);F=100*sum(xx<u',2)/numel(u);
            v=1:max(3,round(numel(xx)/6)):numel(xx);
            hh(z)=stairs(a,xx,F,'LineWidth',1.15,'Color',colors{z},'LineStyle',styles{z});
            b.dot(a,xx(v),F(v),colors{z},pts{z},3.4,'white');
            YY=[YY;repmat(j,size(xx)) xx F];
        end
        set(a,'XScale','log','XLim',[.11 55],'XTick',[.125 .5 2 8 32],...
            'XTickLabel',{'0.125','0.5','2','8','32'},'XMinorTick','off','YLim',[-6 106],'YTick',0:25:100);
        b.key(a,hh,{'Nominal','Full','Four legs'});
        b.data("f",YY,'model perturbation_pct certified_pct')
    end
end
