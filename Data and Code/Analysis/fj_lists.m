function A=fj_lists(d,S,Q,Y,P,G,E,U)
out=fullfile(d.dest,'comparisons');if ~isfolder(out),mkdir(out);end
N=size(Q,1);g=d.g;ids=(1:N)';nr=d.nr;
mx=max(Y,[],1);hit=Y>=mx*(1-1e-10);
per=Q(:,1:5,:)>=max(Q(:,1:5,:),[],1)*(1-1e-10);
single=any(per,3);power=find(any(hit(:,1:2),2));exact=find(any(hit,2));
L=struct('axes',ids(1:g/4:end),'eight',ids(1:g/8:end),...
    'sixteen',ids(1:g/16:end),'endpoint',power,...
    'block_powers',find(any(single(:,1:2),2)),'block_laws',find(any(single,2)),...
    'fixed',exact,'slope_sample',U.powerSet,'all_sharp',E.possible,...
    'queried',ids(P.called),'eligible',G.active);
if g>=64,L.thirtytwo=ids(1:g/32:end);end
if d.phys
    key=ceil(ids/g);L.J6=ids(ismember(key,15:18));L.M26=ids(key==16);
end
names=string(fieldnames(L));n=length(names);summary=zeros(n,14);rows=zeros(n*5,10);
membership=cell(n,1);evidence=cell(n,1);coefs=cell(n,1);bounds=cell(n,1);
for k=1:n
    name=names(k);v=unique(L.(name));m=numel(v);idx=find(ismember(G.active,v));
    membership{k}=[repmat(k,m,1) v];
    if all(ismember(P.C,v))
        keep=intersect(v,union(P.sites,P.C));
    else,keep=v;end
    if isempty(setdiff(G.active,v))
        sub=E;cl=[1 NaN 0 0 1 1];lo=1;hi=1;target=0;
    else
        sub=fj_curve(S,Q,d.w,keep);cl=fj_curve_loss(E,sub);
        r=fj_retain(S,Q,G.active,keep);
        hi=r.U;lo=r.L;target=r.target;
        if ~isempty(r.weights),evidence{k}=[repmat(k,size(r.weights,1),1) r.weights];end
        if ~isempty(r.mix),coefs{k}=[repmat(k,size(r.mix,1),1) r.mix];end
        if ~isempty(r.all),bounds{k}=[repmat(k,size(r.all,1),1) r.all];end
    end
    [a,j]=max(Y(v,:),[],1);ratio=a./mx;allhit=sum(hit(v,:),1)==sum(hit,1);
    anyhit=any(hit(v,:),1);
    rows((k-1)*5+(1:5),:)=[repmat(k,5,1) (1:5)' repmat(m,5,1) reshape(v(j),[],1) ...
        a(:) mx(:) ratio(:) 1-ratio(:) allhit(:) anyhit(:)];
    assert(all(ratio>=lo-1e-7) && cl(1)>=lo-1e-7 && hi-lo<=1e-7)
    summary(k,:)=[k m length(idx) numel(setdiff(G.strict,v)) numel(setdiff(G.active,v)) ...
        min(ratio(3:5)) cl(1:4) lo hi target numel(keep)];
    if name=="eight" || name=="endpoint" || name=="block_laws"
        fj_csv(out,name+"_intervals",sub.pieces,'from_z to_z position')
    end
end
byrecord=zeros(5,6);
for e=1:5
    v=find(single(:,e));[a,j]=max(Y(v,e));
    byrecord(e,:)=[e numel(v) v(j) a/mx(e) all(ismember(find(hit(:,e)),v)) nr];
end
A=struct('names',names,'summary',summary,'rows',rows,'byrecord',byrecord);
fj_csv(out,'sets',table((1:n)',names,'VariableNames',{'set_id','name'}))
fj_csv(out,'members',vertcat(membership{:}),'set_id position')
fj_csv(out,'annual',rows,'set_id law size position retained maximum ratio loss all_winners any_winner')
fj_csv(out,'per_record',byrecord,'law members best_record_winner retained_fraction all_winners records')
fj_csv(out,'loss',summary,'set_id members eligible_present strict_missing eligible_missing least_fixed retained_common worst_knee reference_position retained_position guaranteed_floor attainable_ceiling target tested_members')
fj_csv(out,'adverse_weights',vertcat(evidence{:}),'set_id target slot squared_knee p target_value coefficient')
fj_csv(out,'common_mixtures',vertcat(coefs{:}),'set_id target opponent fraction')
fj_csv(out,'full_bounds',vertcat(bounds{:}),'set_id target lower upper linear_programs knot_checks')
end
