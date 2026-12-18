function fj_holdout(c,selector)
if nargin<2,selector="";end
pilot=selector=="demo";targets=["R","T","W"];
if pilot,c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');targets="pilot";
elseif selector~="",targets=selector;end
for path=["D","I"]
    if pilot,src=fullfile(c.out,'studies',"pilot_"+path);else,src=fullfile(c.data,'frozen',"R_"+path);end
    info=readtable(fullfile(src,"comparisons","sets.csv"),'TextType','string');
    M=readmatrix(fullfile(src,"comparisons","members.csv"),'NumHeaderLines',1);
    A=readmatrix(fullfile(src,"budget","choices.csv"),'NumHeaderLines',1);
    F=readmatrix(fullfile(src,"budget","summary.csv"),'NumHeaderLines',1);
    assert(all(F(:,7)==1)&all(abs(F(:,2)-[.99;.95;.9])<1e-12))
    ids=["eight","fixed","block_laws","eligible"];groups=cell(7,1);
    for i=1:length(ids)
        k=info.set_id(info.name==ids(i));groups{i}=M(M(:,1)==k,2);
    end
    for i=1:3
        groups{i+4}=A(A(:,1)==i,2);assert(numel(groups{i+4})==F(i,4))
    end
    for tag=targets
        [S,Q,d,G]=fj_restore(c,tag+"_"+path);
        if tag=="T",part=["R08","R09","pool"];else,part=tag;end
        for item=part
            tic0=tic;
            if tag=="T"
                if item=="pool",use=d.jobs.realization>=8;elseif item=="R08",use=d.jobs.realization==8;else,use=d.jobs.realization==9;end
            else,use=true(d.nr,1);end
            slots=find(use);w=d.w(slots);w=w*sum(d.w)/sum(w);
            names=d.jobs(use,:);names.weight=w;
            if tag=="T",assert(all(names.realization~=7));end
            out=fullfile(c.out,'holdout',item+"_"+path);
            fj_csv(out,'records',names)
            sub=S(:,slots);q=Q(:,:,slots);Y=sum(q(:,1:5,:).*reshape(w,1,1,[]),3);
            n=size(Y,1);[mx,idx]=max(Y,[],1);assert(all(ismember(idx,G.active)))
            annual=[];detail=[];members=[];zones=[];opponents=[];terms=[];
            for b=1:7
                g=groups{b};assert(all(g>=1&g<=n) && length(unique(g))==length(g))
                [a,j]=max(Y(g,:),[],1);loss=1-a./mx;v=g(j);
                annual=[annual;repmat(b,5,1) (1:5)' idx(:) mx(:) v(:) a(:) loss(:)];
                members=[members;repmat(b,numel(g),1) g];
                r=fj_retain(sub,q,G.active,g,c.margin);
                assert(r.U-r.L<1e-7 && all(1-loss>=r.L-1e-7))
                if ~isempty(r.weights)
                    zones=[zones;repmat(b,size(r.all,1),1) r.all];
                    opponents=[opponents;repmat(b,size(r.mix,1),1) r.mix];
                    terms=[terms;repmat(b,size(r.weights,1),1) r.weights];
                end
                limit=NaN;known=NaN;flag=NaN;
                if b>4
                    if tag=="R",assert(abs(r.L-F(b-4,5))<1e-7 && abs(r.U-F(b-4,6))<1e-7);end
                    limit=F(b-4,2);known=F(b-4,5);
                    flag=double(r.L>=limit-1e-8)-double(r.U<limit-1e-8);
                end
                detail=[detail;b numel(g) max(loss(3:5)) max(loss) r.L r.U r.target limit known flag numel(slots)];
            end
            fj_csv(out,'members',members,'list position')
            fj_csv(out,'annual',annual,'list law target full chosen retained loss')
            fj_csv(out,'bounds',zones,'list target lower upper optimizations knots')
            fj_csv(out,'dual',opponents,'list target member q')
            fj_csv(out,'witness',terms,'list target local_slot squared_knee p value coefficient')
            fj_csv(out,'summary',detail,'list size largest_three largest_five guaranteed attainable target required original_lower met records')
            fj_csv(out,'eligible',G.active(:),'position')
            fj_json(fullfile(out,'scope.json'),struct('source',tag,'length',n,'path',path,'slots',slots,'lists',[ids "one" "five" "ten"],...
                'design',fj_hash(fullfile(src,"budget","choices.csv")),'other',fj_hash(fullfile(src,"comparisons","members.csv"))))
            fprintf('Transferred lists %s %s. Budget outcomes %d %d %d, %.2f s.\n',path,item,detail(5:7,10),toc(tic0))
        end
        clear S Q q sub
    end
end
end
