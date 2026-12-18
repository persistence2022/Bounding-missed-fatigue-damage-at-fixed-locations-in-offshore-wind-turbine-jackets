function fj_stability(c,selector)
if nargin<2,selector="";end
if selector=="test"
    S={ [6 1];[4 1];[2 1];[1 1];[.8 1];[3 1] };g=2;
    for e=1:3
        v=cellfun(@(v) v(1),S);t=[0 .05 .10];
        if e<3,y=v.^5/10^16.13;power=5;else,y=v.^3/10^12.03;power=3;end
        z=fj_set_margin(S,1,g,y,[1 2],e,t);
        b=tanh(log((6/3)^power./(1-t))/(2*power));
        assert(max(abs(z(:,8)-b'))<1e-10)
    end
    fprintf('End-set margins on the fixed power branches agree with the analytic radii.\n')
    return
end
if selector=="demo",c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');seq="pilot";
elseif selector=="",seq=["R","T","W"];else,seq=selector;end
for tag=seq
    for path=["D","I"]
        [S,Q,d]=fj_restore(c,tag+"_"+path);g=d.g;N=size(Q,1);
        out=fullfile(c.out,'stability',d.name);key=ceil((1:N)'/g);n=d.nr;
        Y=sum(Q(:,3:5,:).*reshape(d.w,1,1,n),3);
        scopes={46,47,[46 47]};if tag=="pilot",scopes={18,46,[18 46]};end
        if tag=="T"
            W=fj_draws(d,c.draws,c.bootstrap_seed);
        else,W=[];end
        summary=[];a0=[];L=[];U=[];box=[];loss=[0 .01 .05 .1];
        for e=1:3
            [~,chosen]=max(Y(:,e));pivot=key(chosen);scopes{4}=pivot;
            D=reshape(Q(:,2+e,:),N,n);
            if ~isempty(W)
                P=zeros(c.draws,7);p=zeros(c.draws,1);
                for j=1:c.batch_size:c.draws
                    q=j:min(j+c.batch_size-1,c.draws);arr=D*W(:,q);
                    [best,ix]=max(arr,[],1);P(q,1:3)=[best' ix' key(ix(:))];
                    for s=1:4
                        P(q,3+s)=1-(max(arr(ismember(key,scopes{s}),:),[],1)./best)';
                    end
                    p(q)=ismember(key(ix(:)),[46 47]);
                end
                box=[box;repmat(e,c.draws,1) (1:c.draws)' P];
            end
            for s=1:4
                bundle=scopes{s};v=Y(:,e);
                [z,curve]=fj_set_margin(S,d.w,g,v,bundle,e,loss);
                if s==4
                    x=readmatrix(fullfile(c.out,'mapping',tag,path,'end_margin.csv'),'NumHeaderLines',1);
                    assert(abs(z(1,8)-x(e,11))<1e-8)
                end
                ids=[bundle(1),bundle(end)];
                summary=[summary;repmat([e s ids],numel(loss),1) z];
                a0=[a0;repmat([e s],size(curve,1),1) curve];
                if ~isempty(W)
                    q=P(:,3+s);y=prctile(q,[2.5 50 97.5]);
                    freq=mean(ismember(P(:,3),bundle));h=mean(q<=1e-10);
                    L=[L;e s ids freq h mean(q>.01) mean(q>.05) mean(q>.10) y max(q)];
                end
            end
            if ~isempty(W)
                actual=accumarray(P(:,3),1,[60 1]);U=[U;repmat(e,60,1) (1:60)' actual actual/c.draws];
                assert(abs(sum(actual([46 47]))/c.draws-mean(p))<1e-10)
            end
        end
        fj_csv(out,'radius',summary,'law group first last target initial best other power_lower power_upper lower upper own_peak outside_peak own_position outside_position loss n_inside n_outside')
        fj_csv(out,'curve',a0,'law group epsilon own_peak outside_peak own_position outside_position loss')
        if ~isempty(W)
            fj_csv(out,'samples',box,'law draw peak position section loss46 loss47 loss_pair loss_nominal_end')
            fj_csv(out,'sampling',L,'law group first last top_frequency within_tie rate_over_1 rate_over_5 rate_over_10 q025 q50 q975 maximum')
            fj_csv(out,'selection',U,'law section count share')
        end
        fprintf('End-set sensitivity %s. %d boundaries.\n',d.name,size(summary,1));clear S Q
    end
end
end
