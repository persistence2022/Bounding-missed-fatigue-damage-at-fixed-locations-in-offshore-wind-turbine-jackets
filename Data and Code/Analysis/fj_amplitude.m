function fj_amplitude(c,selector)
if nargin<2,selector="";end
selector=string(selector);
if isscalar(selector)&&selector=="",selector=["X","T_D","T_I","R_D","R_I","W_D","W_I"];end
if isscalar(selector)&&selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');selector=["pilot_D","pilot_I"];
end
for name=selector
    [S,Q,d,G]=fj_restore(c,name);n=d.nr;w=d.w;out=fullfile(d.dest,'amplitude');
    if ~d.phys
        flags=true(n,1);codes=3;
    elseif d.short
        flags=[mod((1:n)',2)==0 mod((1:n)',3)==0 true(n,1)];codes=1:3;
    else
        h=readtable(fullfile(c.data,'operating','states.csv'),'TextType','string','VariableNamingRule','preserve');
        h=h(h.window=="retained",:);
        [ok,loc]=ismember(d.jobs.series+"_"+d.jobs.record,h.series+"_"+h.record);assert(all(ok))
        flags=[h.angle_samples(loc)>0 h.mach_samples(loc)>0 true(n,1)];codes=1:3;
    end
    hits=G.active(:);m=numel(codes);info=[];trials=[];details=[];test=0;
    fj_csv(out,'mutable',[(1:n)' flags],"slot "+strjoin("group"+codes," "))
    for e=1:3
        Y=reshape(Q(:,2+e,:),[],n)*w;[v,i]=max(Y);assert(ismember(i,hits))
        for loss=[0 .01 .05 .1]
            threshold=inf(m,1);key=zeros(m,1);who=key;open=key;
            for j=reshape(setdiff(hits,i),1,[])
                R=fj_gain_margin(S(i,:),S(j,:),w,e,loss,flags);
                for l=1:m
                    test=test+1;y=R.trials(l,:);b=R.gain(:,l);
                    trials=[trials;test e codes(l) loss i j y];
                    details=[details;repmat(test,n,1) (1:n)' w flags(:,l) b R.parts(:,:,l)];
                    if y(1)==0,open(l)=open(l)+1;end
                    if y(1)==1 && y(3)<threshold(l),threshold(l)=y(3);key(l)=test;who(l)=j;end
                end
            end
            for l=1:m
                state=2*double(isfinite(threshold(l)))-1;
                if open(l)>0,state=0;end
                info=[info;e codes(l) loss i v numel(hits)-1 nnz(flags(:,l)) state threshold(l) key(l) who(l) open(l)];
            end
        end
    end
    fj_csv(out,'limits',info,'law subset loss_threshold incumbent score rivals records status radius test_id witness open')
    fj_csv(out,'comparisons',trials,'test_id law subset loss_threshold incumbent rival status lower upper initial at_cap achieved replay pair_loss breaks interior')
    fj_csv(out,'gains',details,'test_id slot weight mutable gain nominal_reference nominal_rival reference alternative')
    fprintf('%s scale intervals, %d tests, %d open cases, %d switches within cap.\n',name,test,nnz(info(:,8)==0),nnz(info(:,8)==1))
end
end
