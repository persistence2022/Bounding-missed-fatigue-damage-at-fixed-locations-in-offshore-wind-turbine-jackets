function fj_minset_test(c)
out=fullfile(c.record,'analytic','budget');
for trial=1:3
    switch trial
        case 1
            A=[100 1;1 100;49 49];
            goals=[.99 .52 .49 .48];truth=[2 2 1 1];
        case 2
            A=[4 1;1 4;3 3;2 2];
            goals=[.99 .84 .83 .75];truth=[3 3 2 1];
        case 3
            A=[14,12,8;12,8,14;8,14,12;13,7,7;12,12,12;7,8,14];
            goals=[.99 .95 .85 .7];truth=[];
    end
    [n,m]=size(A);S=cell(n,m);Q=zeros(n,10,m);
    for j=1:n
        for r=1:m
            y=repmat([0 1],1,A(j,r));[Q(j,:,r),S{j,r}]=fj_range([y 0]');
        end
    end
    G=fj_support(S,(1:n)',Q);
    if trial==1,assert(~ismember(3,G.active)),end
    report=fj_minset(S,Q,G,goals,fullfile(out,string(trial)));
    if ~isempty(truth),assert(isequal(report(:,3)',truth)),end
    val=zeros(n,1);
    for k=1:n
        I=nchoosek(1:n,k);
        for i=1:size(I,1)
            test=I(i,:);b=1;
            for j=setdiff(1:n,test)
                [~,lo,~,hi]=fj_game((A(test,:)./A(j,:))');
                assert(hi-lo<1e-8);b=min(b,hi);
            end
            val(k)=max(val(k),b);
        end
    end
    for j=1:length(goals)
        assert(report(j,3)==find(val>=goals(j)-1e-9,1)&&report(j,7))
    end
end
end
