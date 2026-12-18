function fj_figresolution(c,id)
b=fj_plate(c,id,3,56);K=b.c;root="results/resolution/";
paths=["D","I"];labels={'6 modes','3 elem.','Half step','30 modes','Both'};
tint={K.green,K.purple,K.red};pt={'o','s','^'};speeds={'10 m/s','12 m/s','24 m/s'};levels=[4 5 11];
for path=1:2
    D=b.read(root+paths(path)+"_global.csv");
    assert(isequal(size(D),[90 27])&&all(D(:,27)==(abs(D(:,13)-1)>.05|~D(:,20))))
    for panel=1:2
        mode=min(panel,2);X=D(D(:,8)==mode,:);col=13;
        if panel==1,yl=paths(path)+"   Record peak change (%)";elseif panel==2,yl=paths(path)+"   Annual peak change (%)";
        end
        y=100*(X(:,col)-(col==13));key=char('a'+2*(panel-1)+path-1);
        a=b.ax(key,path,panel,'',yl,[18 3.7 9 9.8]);
        plot(a,[.55 5.45],[0 0],':','Color',K.axis,'LineWidth',.9);
        if max(abs(y))>4
            for z=[-5 5],plot(a,[.55 5.45],[z z],':','Color',K.rule,'LineWidth',.76);end
        end
        h=gobjects(1,3);tab=[];
        for j=1:3
            XX=find(X(:,1)==levels(j));
            [q,ord]=sortrows(X(XX,:),[2 7]);w=reshape(y(XX(ord)),3,5);
            assert(isequal(q(:,7),repmat((1:3)',5,1)) && all(q(1:3:end,2)==(1:5)'))
            x=1:5;x=x+.234*(j-2);
            diff=reshape(~q(:,21),3,5);
            for k=1:5
                plot(a,[x(k) x(k)],[min(w(:,k)) max(w(:,k))],'-','Color',tint{j},'LineWidth',1.17)
            end
            h(j)=b.dot(a,x,w(1,:),tint{j},pt{j},4.75,'white');
            changed=diff(1,:);b.dot(a,x(changed),w(1,changed),tint{j},pt{j},4.65);
            tab=[tab;repelem(x(:),3) q(:,[1 2 7 8 9 10 11 12 13 17:21 25:27]) w(:)];
        end
        span=max([1e-4;max(y)-min(y);max(abs(y))]);bottom=min(0,min(y));top=max([0;y]);
        set(a,'XLim',[.5 5.5],'YLim',[bottom-.11*span top+.12*span],'XTick',1:5,'XTickLabel',labels,'XTickLabelRotation',0);
        b.key(a,h,speeds);b.data(string(key),tab,'x group contrast law scope ref alt peak new_peak ratio loss end_loss angle_loss same_end same_site runner_end end_gap flag plotted_pct');
    end
    key=char('e'+path-1);
    a=b.ax(key,path,3,'',paths(path)+"   End peak |change| (%)",[18 3.7 9 9.8]);
    S=b.read(root+paths(path)+"_sections.csv");S=S(S(:,8)==1,:);
    assert(isequal(size(S),[2700 17]))
    plot(a,[.55 5.45],[5 5],':','Color',K.axis,'LineWidth',.95)
    tab=[];
    for j=1:3
        x=(1:5)+.234*(j-2);med=zeros(1,5);
        for k=1:5
            u=S(S(:,1)==levels(j) & S(:,2)==k,:);assert(height(u)==180)
            z=sort(100*abs(u(:,14)-1));iq=[mean(z(45:46)) mean(z(135:136))];
            med(k)=mean(z(90:91));
            plot(a,[x(k) x(k)],z([1 end]),'-','Color',tint{j},'LineWidth',.83)
            plot(a,[x(k) x(k)],iq,'-','Color',tint{j},'LineWidth',2.58)
            tab=[tab;x(k) levels(j) k z(1) iq(1) med(k) iq(2) z(end)];
        end
        h(j)=b.dot(a,x,med,tint{j},pt{j},4.45,'white');
    end
    set(a,'XLim',[.5 5.5],'YLim',[-.045 1.095]*max(tab(:,end)),'XTick',1:5,'XTickLabel',labels,'XTickLabelRotation',0);
    b.key(a,h,speeds);b.data(string(key),tab,'x group contrast min_pct q1_pct median_pct q3_pct max_pct');
    b.data(string(key)+"_all",[S(:,[1 2 7 9 12:14]) abs(S(:,14)-1)*100],'group contrast law section ref alt ratio abs_change_pct')
end
b.finish()
end
