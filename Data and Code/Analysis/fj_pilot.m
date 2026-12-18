function summary=fj_pilot(dest)
if ~isfolder(dest),mkdir(dest);end
base=fileparts(mfilename('fullpath'));inp=fullfile(base,'inputs');f=fj_section(inp);
series=["aligned" "oblique" "modes06" "modes30" "mesh03" "timehalf"];
X=cell(2,numel(series));w=ones(numel(series),1)/numel(series);
for k=1:length(series)
    r=fj_binary(fullfile(inp,'preflight',series(k),'F04_R01','base.outb'),f,true);
    X{1,k}=r.X;
    X{2,k}=reshape(r.I*reshape(permute(f.He,[2 1 3]),6,[]),size(r.I,1),3,[]);
end
summary=zeros(6,13);nn=0;B=cell(2,1);G=B;g=32;
for a=1:2
    for rule=["single","mixed","shape"]
        nn=nn+1;
        P=fj_screen(X(a,:),w,g,rule);fprintf('Scan %d %s. Queried %d of %d. Eligible %d.\n',a,rule,P.queries,P.full,length(P.sites))
        if rule=="single",[Q,~,S]=fj_exhaust(X(a,:),g);B{a}=S;end
        t=fj_verify(P,X(a,:),Q,S);
        summary(nn,:)=[a nn P.queries P.full length(P.sites) sum(P.coarse) sum(P.shape) t.wrong ...
            max(t.annual_error) max(t.power) t.prefix t.shape P.time(end)];
    end
    G{a}=fj_support(P.S,P.sites,P.Q);d=fj_support_check(G{a},S,true);
    b=G{a};fprintf('Exact support, %d strict, %d near-ties.\n',numel(b.strict),numel(b.undecided))
    x=fj_retain(S,Q,b.active,1:g/8:size(Q,1));
    assert(x.U-x.L<1e-7)
    writematrix(d,fullfile(dest,"pilot_support_"+a+".csv"))
    save(fullfile(dest,"pilot_"+a+".mat"),"Q","P","t","b","S","x")
end
H=fj_transfer(B{1},B{2},G{1}.active,G{2}.active);assert(H.U-H.L<1e-7)
fprintf('Pilot transfer %.10g to %.10g\n',H.L,H.U)
save(fullfile(dest,'pilot_transfer.mat'),'H')
writematrix(H.pairs,fullfile(dest,'pilot_transfer.csv'))
writematrix(summary,fullfile(dest,'pilot_scan.csv'))
end
