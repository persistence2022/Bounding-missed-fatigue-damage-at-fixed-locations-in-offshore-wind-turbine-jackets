function results_quantities(root,out)
data=fullfile(root,"results");
getnum=@(p)readmatrix(p,'NumHeaderLines',1);
C=getnum(fullfile(out,"Figure_3","Data","c.csv"));
D=getnum(fullfile(out,"Figure_3","Data","d.csv"));
ends=C(ismember(C(:,1),[0 180]),2:3);
assert(isequal(size(ends),[2 2]))
assert(max(abs(ends(1,:)-fliplr(ends(2,:))))<1e-12)
assert(max(abs(max(C(:,2:3))-max(ends)))<1e-12)
fixed=100*(1-min(ends(1,:))/max(ends(1,:)));
random=100*(1-mean(ends(1,:))/max(ends(1,:)));
assert(max(abs(D(D(:,1)<=1,4:5)-[fixed random]),[],'all')<1e-10)
P=getnum(fullfile(root,"inputs","ring_pulses.csv"));
assert(all(P(:,1)+1e-14>=hypot(P(:,2),P(:,3))))
assert(all(P(:,4)>0 & P(:,4)==floor(P(:,4))))
r=P(:,1)+P(:,2);
s=r.^2;
averaged=arrayfun(@(c)integral(@(t)(1+t).^(-2),0,c,'AbsTol',1e-14,'RelTol',1e-12),s);
assert(max(abs(averaged-s./(1+s)))<1e-12)
reference=sum(P(:,4).*r.^3.*averaged);
assert(abs(reference-sum(P(:,4).*r.^5./(1+s)))<1e-10)
A=table(fixed,random,sum(P(:,4)),reference,'VariableNames',{'fixed_loss_pct','random_loss_pct','pulses','smooth_at_zero'});
writetable(A,fullfile(out,'Range_costs.csv'))
G=getnum(fullfile(out,'Figure_7','Data','g.csv'));
B=getnum(fullfile(data,'stability','T_I','selection.csv'));
loc=getnum(fullfile(data,'studies','T_D','locations.csv'));
target=unique(loc(loc(:,3)==6 & loc(:,4)==36,2));
assert(isscalar(target))
T=zeros(3,8);
for k=1:3
    row=G(G(:,1)==k & G(:,2)==64,:);
    assert(size(row,1)==1 && row(4)==27^11 && sum(row(5:7))==row(4))
    lo=row(5)/row(4);
    hi=1-row(6)/row(4);
    assert(max(abs([lo hi]-row(8:9)))<1e-14)
    n=sum(B(B(:,1)==k,3));
    m=B(B(:,1)==k & B(:,2)==target,3);
    assert(isscalar(m) && m>0 && m<n)
    q=m/n;
    T(k,:)=[k n m q 100*sqrt(q*(1-q)/n) lo hi 100*(lo-q)];
end
U=array2table(T,'VariableNames',{'law','draws','M36_draws','frequency','mc_se_pp','lower','upper','lower_minus_frequency_pp'});
writetable(U,fullfile(out,'Conditional_precision.csv'))
G=getnum(fullfile(data,'pairs','T_D_from_T_I','gain','calibration.csv'));
Y=getnum(fullfile(data,'studies','T_D','fixed.csv'));
assert(isequal(Y(:,1),loc(:,1)))
T=zeros(3,8);
for k=1:3
    row=G(G(:,1)==k,:);
    assert(size(row,1)==1)
    [pk,j]=max(Y(:,3+k));
    u=row(10);
    assert(row(2)==j && abs(pk-row(11))<1e-10)
    miss=1-Y(u,3+k)/pk;
    assert(abs(miss-row(13))<1e-12)
    T(k,:)=[k row(8) u loc(u,[3 4 6]) pk 100*miss];
end
U=array2table(T,'VariableNames',{'law','stress_multiplier','position','joint','member','angle_deg','matched_peak','dynamic_loss_pct'});
writetable(U,fullfile(out,'Peak_matching.csv'))
end
