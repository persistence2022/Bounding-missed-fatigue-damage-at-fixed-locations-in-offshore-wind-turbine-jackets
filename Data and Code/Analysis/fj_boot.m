function F=fj_boot(c,da,db,QA,QB,out,reps)
assert(isequal(da.jobs.record,db.jobs.record) && isequal(da.w,db.w))
g=da.g;nr=da.nr;N=size(QA,1);assert(isequal(size(QA),size(QB)))
if nargin<7,reps=c.draws;end
if da.tag=="T",W=fj_draws(da,reps,c.bootstrap_seed);else,reps=0;W=[];end
Z=da.w;omit=zeros(nr,nr);method=zeros(nr,1);
for r=1:nr
    w=Z;ix=find(da.jobs.group==da.jobs.group(r));w(r)=0;
    if numel(ix)>1
        w(ix)=w(ix)*numel(ix)/(numel(ix)-1);
    else
        method(r)=1;w=w*(sum(Z)/sum(w));
    end
    omit(:,r)=w;
end
assert(max(abs(sum(omit,1)-sum(Z)))<1e-8)
weights=[Z omit W];n=size(weights,2);
R=zeros(n,18,3);point=zeros(3,19);freq=cell(3,1);intervals=zeros(3*18,6);draw=cell(3,1);sensitivity=cell(3,1);each=cell(3,1);
fields="reference_position selected_position reference selected selected_to_reference at_selected selected_at_reference best_on_selected_end loss end_loss angle_loss same_end same_position tie_covered runner gap runner_end end_gap";
for a=1:3
    L=reshape(QA(:,a+2,:),N,nr);P=reshape(QB(:,a+2,:),N,nr);
    for s=1:c.batch_size:n
        j=s:min(s+c.batch_size-1,n);
        [v,e]=fj_metrics(L*weights(:,j),P*weights(:,j),g);R(j,:,a)=[v e];
    end
    [v,e]=fj_metrics(L,P,g);each{a}=[(1:nr)' repmat(a,nr,1) v e];
    point(a,:)=[a R(1,:,a)];sensitivity{a}=[(1:nr)' repmat(a,nr,1) method R(2:1+nr,:,a)];
    if reps>0
        D=R(nr+2:end,:,a);draw{a}=[(1:reps)' repmat(a,reps,1) D];
        H=unique([D(:,1);D(:,2)]);v=accumarray(D(:,1),1,[N 1]);u=accumarray(D(:,2),1,[N 1]);
        freq{a}=[repmat(a,numel(H),1) H v(H)/reps u(H)/reps v(H) u(H)];
        for ix=1:18
            stat=nan(1,3);
            if ~ismember(ix,[1 2 15 17]),stat=prctile(D(:,ix),[2.5 50 97.5]);end
            intervals((a-1)*18+ix,:)=[a ix R(1,ix,a) stat];
        end
    end
end
fj_csv(out,'point',point,"law "+fields)
fj_csv(out,'individual',vertcat(each{:}),"slot law "+fields)
fj_csv(out,'deletion',vertcat(sensitivity{:}),"slot law whole_stratum "+fields)
if reps>0
    fj_csv(out,'bootstrap_weights',[(1:reps)' W'],"draw "+strjoin("slot"+string(1:nr)," "))
    fj_csv(out,'bootstrap',vertcat(draw{:}),"draw law "+fields)
    fj_csv(out,'selection_rates',vertcat(freq{:}),'law position frequency_reference frequency_selected n_reference n_selected')
    fj_csv(out,'percentiles',intervals,'law metric estimate q025 q50 q975')
    fj_csv(out,'metrics',table((1:18)',reshape(split(fields),[],1),'VariableNames',{'metric','variable'}))
end
F=struct('annual',point,'reps',reps,'seed',c.bootstrap_seed,'weights',Z,'deletion',vertcat(sensitivity{:}));
end
