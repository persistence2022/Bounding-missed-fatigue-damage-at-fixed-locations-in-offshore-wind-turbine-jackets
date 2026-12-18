function fj_spatial(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if isscalar(selector)&&selector=="",selector=["X","T","R","W"];end
if isscalar(selector)&&selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');selector="pilot";
end
for tag=selector
    begin=tic;labels=[tag+"_D",tag+"_I"];
    if tag=="X",labels="X";end
    k=numel(labels);d=cell(1,k);B=d;out=d;
    for p=1:k
        d{p}=fj_cases(c,labels(p));out{p}=fullfile(d{p}.dest,'spatial');
        B{p}=load(fullfile(d{p}.dest,'reference.mat'),'Q','G','Y','k');
    end
    g=d{1}.g;N=size(B{1}.Y,1);nr=d{1}.nr;ns=N/g;
    if k==1,X=fj_field(c,d{1});else,F=fj_section(c.data);end
    Z=zeros(N,6,nr,k);C=zeros(ns,15,nr,k);M=zeros(ns,25,nr);
    dev=zeros(nr,2,k);w=d{1}.w/sum(d{1}.w);V=cell(1,k);
    for r=1:nr
        if k==1,V{1}=X{r};
        else
            h=fj_binary(d{1}.files(r),F,d{1}.short);V{1}=h.X;V{2}=fj_project(h.I,F.He);
            M(:,:,r)=fj_ampl_pair(V{1},V{2},r);
        end
        for p=1:k
            [Z(:,:,r,p),~,C(:,:,r,p),err]=fj_components(V{p},g,r);
            dev(r,:,p)=[max(C(:,13,r,p)) err];
        end
    end
    if k==2
        fj_csv(out{1},'paired',reshape(permute(M,[1 3 2]),[],25),...
            'slot section rms_D rms_I cosine_similarity gain residual rms_A_D rms_C_D rms_S_D rms_A_I rms_C_I rms_S_I ratio_A ratio_C ratio_S correlation_A correlation_C correlation_S gain_A gain_C gain_S residual_A residual_C residual_S')
    end
    used=[];sets=cell(k,1);
    for p=1:k
        fj_csv(out{p},'covariance',reshape(permute(C(:,:,:,p),[1 3 2]),[],15),...
            'slot section samples mean_A mean_C mean_S var_A var_C var_S cov_AC cov_AS cov_CS variance_check max_test min_test')
        fj_csv(out{p},'checks',[(1:nr)' dev(:,:,p)],'slot variance reflection')
        meanZ=sum(Z(:,:,:,p).*reshape(w,1,1,[]),3);D=sum(meanZ(:,1:3),2);H=sum(meanZ,2);
        scores=[D H B{p}.Y];
        fj_csv(out{p},'variance',[(1:N)' meanZ D H (H-D)./max(realmin,H)],'position axial cos_sq sin_sq axial_cos axial_sin cos_sin diagonal full share_cross')
        [L,O]=fj_reflection([H B{p}.Y],g);
        rows=[];pool=scores;
        for law=1:size(L,3)
            v=L(:,:,law);y=sum(v,2);z=y(O(:,4));
            rows=[rows;repmat(law,N,1) (1:N)' y O(:,2:4) v z y-z];
        end
        fj_csv(out{p},'reflections',rows,'score position value flip_cos flip_sin antipode even axial_cos axial_sin cos_sin opposite difference')
        [~,allid]=max(scores,[],1);
        grid=(1:g/8:N)';[~,idx]=max(scores(grid,:),[],1);
        sets{p}=[allid(:);reshape(grid(idx),[],1)];
        if k==2
            arm=(15*g+1:16*g)';[~,idx]=max(scores(arm,:),[],1);
            sets{p}=[sets{p};reshape(arm(idx),[],1)];
        end
        for a=1:3
            v=L(:,:,3+a);
            pool=[pool v(:,1) v(:,1)+v(:,4)];
        end
        rtab=[];
        for j=1:size(pool,2)
            h0=pool(:,j);[best,loc]=max(h0);ties=find(h0>=best*(1-1e-10));
            for a=1:5
                y=B{p}.Y(:,a);[peak,pos]=max(y);
                rtab=[rtab;j a loc numel(ties) best pos peak y(loc) 1-y(loc)/peak 1-max(y(ties))/peak 1-min(y(ties))/peak];
            end
        end
        fj_csv(out{p},'rank',rtab,'selector law chosen n_ties selected_max target target_max at_chosen loss best_loss worst_loss')
        used=union(used,sets{p});
    end
    used=union(used,O(used,4));nj=numel(used);
    fprintf('Spatial %s, %d sections, %d contrasting points.\n',tag,ns,nj)
    edges=unique([0 2.^((-24:44)/4) 10.^((16.13-[12.48 12.18])/2) Inf]);
    for p=1:k
        fj_csv(out{p},'probes',[(1:nj)' used(:) O(used,4) ismember(used(:),sets{p})],'index position antipode self')
        fj_csv(out{p},'range_bins',[(1:length(edges)-1)' edges(1:end-1)' edges(2:end)'],'bin from_MPa to_MPa')
    end
    scores=cell(nr,k);tabs=cell(nr,k);extra=cell(nr,k);wave=cell(nr,k);
    for r=1:nr
        if k==1,V{1}=X{r};
        else,h=fj_binary(d{1}.files(r),F,d{1}.short);V{1}=h.X;V{2}=fj_project(h.I,F.He);end
        for p=1:k
            [scores{r,p},tabs{r,p},extra{r,p},wave{r,p}]=fj_probe(V{p},used,g,r,edges,d{p}.w(r),B{p}.Q(:,:,r));
        end
    end
    for p=1:k
        fj_csv(out{p},'components',vertcat(scores{:,p}),...
            'slot position law weight value axial bending interaction axial_fraction bending_fraction opposite contrast weighted_value weighted_interaction')
        fj_csv(out{p},'range_contributions',vertcat(tabs{:,p}),'slot position bin weight count M3 M5 air cp free')
        fj_csv(out{p},'scales',vertcat(extra{:,p}),'slot position rms_full rms_diagonal eq3 eq5 maximum_range count M3 M5 air cp free participation_air participation_cp participation_free')
        fj_csv(out{p},'shape_check',vertcat(wave{:,p}),'slot position direct_agreement antipode_agreement split_agreement')
    end
    fprintf('Finished spatial %s in %.2f s.\n',tag,toc(begin))
end
end
