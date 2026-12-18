function a=fj_gain(A,B,DA,DB,ga,gb,eproxy,weights,out)
w=weights(:);E=sum(DA.*reshape(w,1,1,[]),3);P=sum(DB.*reshape(w,1,1,[]),3);
target=ga.active(:);other=gb.active(:);sharp=eproxy.possible(:);
assert(all(ismember(sharp,other)))
k=10.^(16.13-[12.48 12.18]);z0=[k 0];info=zeros(3,24);byid=[];
ba=cell(numel(other),1);
for j=1:numel(other),ba{j}=fj_annual_bank(B(other(j),:),w);end
for e=1:3
    [ref,pos]=max(E(:,e+2));[baseline,id]=max(P(:,e+2));
    r=ref/baseline;c0=r^(1/3);c1=r^(1/5);knee=z0(e);
    if e==3
        c=c0;pay=c^3*P(other,5);equivalent=0;
    else
        low=min(c0,c1);high=max(c0,c1);
        for step=1:64
            c=(low+high)/2;
            y=c^5*fj_eval(eproxy,knee/c^2)/10^16.13;
            if y<ref,low=c;else,high=c;end
        end
        equivalent=knee/c^2;pay=zeros(size(other));
        for j=1:numel(other),pay(j)=c^5*fj_get(ba{j},equivalent)/10^16.13;end
    end
    [hat,match]=max(pay);err=abs(hat/ref-1);assert(err<1e-7)
    calibrated=other(match);ties=other(pay>=hat*(1-1e-10));
    u=E(:,e+2);v=P(:,e+2);
    [bestSharp,s]=max(u(sharp));[bestAny,h]=max(u(other));
    info(e,:)=[e pos id ref baseline baseline/ref 1-u(id)/ref c sqrt(equivalent) ...
        calibrated hat err 1-u(calibrated)/ref numel(ties) 1-max(u(ties))/ref 1-min(u(ties))/ref ...
        sharp(s) 1-bestSharp/ref other(h) 1-bestAny/ref ismember(pos,sharp) ismember(pos,other) u(id) v(pos)];
    byid=[byid;repmat(e,numel(other),1) other v(other) pay u(other) u(other)/ref ismember(other,sharp)];
    assert(info(e,20)<=info(e,18)+1e-9 && info(e,18)<=min(info(e,7),info(e,13))+1e-7)
end
fj_csv(out,'calibration',info,'law reference_position selected_position peak proxy_peak ratio loss multiplier effective_knee calibrated_position matched_peak relative_gap calibrated_loss n_tied loss_low loss_high best_sharp sharp_loss best_eligible eligible_loss within_sharp within_eligible reference_at_selected proxy_at_reference')
fj_csv(out,'calibrated_points',byid,'law position proxy calibrated reference retained reachable_sharp')
rows=[];membership=[];bounds=[];weights0=[];mix=[];
choices={sharp,other};
for j=1:2
    ids=choices{j};H=fj_retain(A,DA,target,ids);
    rows=[rows;j numel(ids) numel(setdiff(target,ids)) numel(setdiff(ga.strict,ids)) H.L H.U H.target];
    membership=[membership;repmat(j,numel(ids),1) ids];
    if isempty(H.all),continue,end
    bounds=[bounds;repmat(j,size(H.all,1),1) H.all];
    weights0=[weights0;repmat(j,size(H.weights,1),1) H.weights];
    mix=[mix;repmat(j,size(H.mix,1),1) H.mix];
end
assert(rows(1,2)<=rows(2,2)&&rows(2,5)>=rows(1,5)-1e-7)
fj_csv(out,'best_available',rows,'set_id size missing strict_missing lower upper target')
fj_csv(out,'candidates',membership,'set_id position')
fj_csv(out,'bounds',bounds,'set_id target lower upper programs knots')
fj_csv(out,'terms',weights0,'set_id target slot squared_knee p value coefficient')
fj_csv(out,'dual',mix,'set_id target opponent fraction')
a=struct('annual',info,'oracle',rows);
end
