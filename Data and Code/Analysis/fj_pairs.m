function fj_pairs(c,selector)
if nargin<2,selector="";end
if selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
    groups=["pilot_D","pilot_I"];
elseif selector=="R"
    groups=["R_D","R_I"];
elseif selector=="W"
    groups=["W_D","W_I"];
elseif selector=="heading"
    groups=["R_D","W_D";"R_I","W_I"];
elseif selector=="short"
    groups=["R_D","R_I";"W_D","W_I";"R_D","W_D";"R_I","W_I"];
elseif selector=="primary"
    groups=["T_D","T_I"];
else
    groups=["T_D","T_I";"R_D","R_I";"W_D","W_I";"R_D","W_D";"R_I","W_I"];
end
for j=1:size(groups,1)
    [A,QA,da,GA]=fj_restore(c,groups(j,1));[B,QB,db,GB]=fj_restore(c,groups(j,2));
    a=load(fullfile(da.dest,'families.mat'),'E');b=load(fullfile(db.dest,'families.mat'),'E');
    compare(A,B,QA,QB,da,db,GA,GB,a.E,b.E);
    compare(B,A,QB,QA,db,da,GB,GA,b.E,a.E);
    clear A QA B QB a b
end
    function compare(S,P,L,V,D,T,G,U,E,J)
        start=tic;tag=D.name+"_from_"+T.name;out=fullfile(c.out,'pairs',tag);
        if ~isfolder(out),mkdir(out);end
        fprintf('Reference %s. Selection %s.\n',D.name,T.name)
        f=fj_boot(c,D,T,L,V,out);
        [v,p]=fj_curve_bridge(E,J,S,D.w,P);
        fj_csv(out,'common_knee',v,'fraction knee selected_position')
        fj_csv(out,'common_intervals',p,'from_z to_z selected_position fraction worst_z candidates')
        H=fj_transfer(S,P,G.active,U.active);
        assert(H.L<=min(1-f.annual(:,10))+1e-7 && H.L<=v(1)+1e-7)
        fj_csv(out,'universal',H.pairs,'selected_position reference_position lower upper iterations active_rows weights violation knots processed')
        fj_csv(out,'universal_witness',H.p,'selected_position reference_position slot squared_knee p normalizer coefficient')
        fj_csv(out,'universal_dual',H.q,'selected_position reference_position alternative multiplier')
        all=fulltest(S,P,H);
        fj_csv(out,'verified_example',all,'position reference selection')
        fj_gain(S,P,L,V,G,U,J,D.w,fullfile(out,'gain'));
        meta=struct('reference',D.name,'selected',T.name,'repetitions',f.reps,'annual',f.annual,'scalar',v,...
            'lower',H.L,'upper',H.U,'position',H.proxy,'target',H.target,'proxy_excess',H.error,'pair_gap',H.maxGap,'seconds',toc(start));
        fj_json(fullfile(out,'comparison.json'),meta)
        fprintf('Paired losses %.8g %.8g %.8g. Universal fraction [%.10g,%.10g].\n',f.annual(:,10),H.L,H.U)
    end
end
function values=fulltest(A,B,H)
values=[];
if H.proxy==H.target
    assert(H.U>1-1e-8);return
end
p=H.p(H.p(:,1)==H.proxy&H.p(:,2)==H.target,:);assert(~isempty(p))
n=size(A,1);values=[(1:n)' zeros(n,2)];
for h=1:size(p,1)
    r=p(h,3);z=p(h,4);w=p(h,7);
    for j=1:n
        values(j,2:3)=values(j,2:3)+w*[fj_law(A{j,r},z),fj_law(B{j,r},z)];
    end
end
y=values(:,2);v=values(:,3);
assert(abs(y(H.target)-1)<1e-7 && max(v)<=v(H.proxy)*(1+1e-7))
assert(abs(y(H.proxy)/max(y)-H.U)<1e-7)
end
