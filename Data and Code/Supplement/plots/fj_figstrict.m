function fj_figstrict(c,id)
b=fj_plate(c,id,3,59);K=b.c;
names=["T_D_from_T_I","T_I_from_T_D","R_D_from_R_I","R_I_from_R_D","W_D_from_W_I",...
    "W_I_from_W_D","W_D_from_R_D","R_D_from_W_D","W_I_from_R_I","R_I_from_W_I"];
labs={'TI/TD','TD/TI','RI/RD','RD/RI','WI/WD','WD/WI','RD/WD','WD/RD','RI/WI','WI/RI'};
A=[];Z=[];G=[];
for i=1:numel(names)
    root="results/pairs/"+names(i)+"/";p=b.read(root+"point.csv");
    f=b.read(root+"strict/fixed.csv");r=b.read(root+"strict/full.csv");
    u=f(f(:,1)==1,:);assert(isequal(u(:,2),p(:,1)) && height(r)==1)
    A=[A;repmat(i,3,1) u(:,2) p(:,10) u(:,[7 10 11 15]) repmat(r(5),3,1)];
    Z=[Z;i r];
    if i<=2
        v=f(f(:,1)==2,:);G=[G;repmat(i,3,1) v(:,2) p(:,10) v(:,7) u(:,7) v(:,[10 11])];
    end
end
assert(all(A(:,3)<=A(:,4)+1e-7) && all(A(:,4)<=A(:,8)+1e-7))
assert(all(Z(:,10)>0) && all(A(:,6)>0))
b.data('laws',A,'pair law nominal fixed strict strict_gap ties envelope')
b.data('limits',Z,'pair lower upper i j loss vertex_gap mix strict_loss strict_gap strict_best n_ref n_select ties')
b.data('groups',G,'pair law nominal group record strict_group gap')
tones={K.navy,K.purple,K.green};pt={'o','s','^'};legnames={'Air','CP','Free'};
for j=1:2
    if j==1,ix=1:6;else,ix=7:10;end
    a=b.ax(char('a'+j-1),j,1,'','Location loss (%)',[15.8 3 9 9]);kmax=0;
    h=gobjects(1,4);
    for i=ix
        u=A(A(:,1)==i,:);kmax=max(kmax,100*u(1,end));
        h(4)=plot(a,i+[-.39 .39],100*u(1,end)*[1 1],'-','Color',K.red,'LineWidth',1.25);
        for k=1:3
            x=i+.24*(k-2);
            plot(a,[x x],100*u(k,3:4),'-','Color',tones{k},'LineWidth',.93)
            b.dot(a,x,100*u(k,3),tones{k},pt{k},4.25,'white');
            h(k)=b.dot(a,x,100*u(k,4),tones{k},pt{k},4.1);
        end
    end
    set(a,'XTick',ix,'XTickLabel',labs(ix),'XLim',[min(ix)-.51 max(ix)+.51],'YLim',[-.06 1.095]*kmax)
    b.key(a,h,[legnames {'Full family'}]);
end
for j=1:2
    a=b.ax(char('c'+j-1),j,2,'',[labs{j} ' location loss (%)'],[15.9 4.5 9 9]);
    h=gobjects(1,3);q=100*G(G(:,1)==j,3:5);x=(1:3)';
    for g=1:3
        plot(a,g+[-.2 0 .2],q(g,:),'-','Color',K.rule,'LineWidth',1.2)
    end
    for k=1:3,h(k)=b.dot(a,x+.2*(k-2),q(:,k),tones{k},pt{k},5.05);end
    set(a,'XTick',x,'XTickLabel',legnames,'XLim',[.53 3.47],'YLim',[max(0,min(q(:))-6) min(102,max(q(:))+5)])
    b.key(a,h,{'Original','Group shift','Record shift'});
end
q=[Z(:,1) 100*Z(:,10) 100*(Z(:,6)-Z(:,9)) Z(:,14)];
assert(all(q(:,3)>=-1e-7))
b.data('ef',q,'pair margin_pct deficit_pct_points ties')
for j=1:2
    if j==1,unit='Strict selection margin (%)';else,unit='Loss shortfall (pp)';end
    a=b.ax(char('e'+j-1),j,3,'Pair index',unit,[20.9 3.5]);h=gobjects(1,2);
    bot=[6e-5 3e-3];
    for k=1:2
        ix=1:6;if k==2,ix=7:10;end
        for i=ix,plot(a,[i i],[bot(j) q(i,1+j)],'-','Color',K.rule,'LineWidth',1.05);end
        h(k)=b.dot(a,ix,q(ix,1+j),tones{k},pt{k},4.85);
    end
    ticks=[.0001 .0005 .002 .01 .05];if j==2,ticks=[.005 .01 .02 .05 .1];end
    assert(min(q(:,j+1))>bot(j))
    set(a,'XLim',[.44 10.56],'XTick',1:10,'YScale','log','YLim',[bot(j) max(q(:,1+j))*1.52],...
        'YTick',ticks,'YTickLabel',compose('%g',ticks),'YMinorTick','off','YMinorGrid','off')
    b.key(a,h,{'Load transfer','Wave heading'});
end
b.finish()
end
