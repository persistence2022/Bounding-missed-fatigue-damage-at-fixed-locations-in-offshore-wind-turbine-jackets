function fj_local(c,selector)
if nargin<2,selector="";end
demo=selector=="demo";partial=selector=="stage";
out=fullfile(c.out,'local');seq=["T_D","W_D","N_D"];
if demo,out=fullfile(c.record,'pilot','local');seq="pilot_D";end
M=fj_local_maps(c);J=M.J;N=height(J);
if ~partial
    fj_csv(out,'locations',J)
    fj_csv(out,'variants',M.variants)
    fj_csv(out,'projection',[(1:4)' M.projection],"level aggregate_relative maximum_row_relative")
    fj_json(fullfile(out,'maps.json'),struct('key',M.mapkey,'dependencies',M.dependencies,'equilibrium',M.equilibrium))
    for k=1:4
        fj_csv(out,"effective_"+k,[(1:N)' M.W(:,:,k)],"position "+strjoin("v"+(1:36)," "))
    end
    fj_csv(out,'equilibrium',[(1:36)' M.G],'index Fx Fy Fz Mx My Mz')
end
book=struct();
for name=seq
    d=fj_cases(c,name);path=fullfile(out,d.tag);variants=7:8;
    if d.tag=="T"||demo,variants=1:10;end
    n=d.nr;log=zeros(n,17);keys=strings(n,3);just=zeros(N,3,numel(variants),n);
    for r=1:n
        if partial && ~isfile(d.files(r)),continue,end
        [q,h,was]=fj_local_count(c,M,d.files(r),variants,d.short,d.jobs.record(r),d.jobs.series(r));
        assert(h.record==d.jobs.record(r)&&h.series==d.jobs.series(r))
        log(r,:)=[r h.grid numel(variants) h.seconds max(h.checks(:,3)) h.rms_residual h.peak_residual];
        keys(r,:)=[h.key h.source h.maps];just(:,:,:,r)=q;
        fprintf('Shell %s %02d/%d. %s %s. %d histories, %.2f s, reused %d.\n',name,r,n,h.series,h.record,h.grid*numel(variants),h.seconds,was)
        if ~partial
            rows=zeros(numel(variants)*N,5);
            for k=1:numel(variants)
                b=(1:N)+(k-1)*N;rows(b,:)=[(1:N)' repmat(variants(k),N,1) q(:,:,k)];
            end
            fj_csv(fullfile(path,'readouts'),d.jobs.series(r)+"_"+d.jobs.record(r),rows,'position variant air cp free')
        end
    end
    if partial,continue,end
    fj_csv(path,'records',d.jobs)
    fj_csv(path,'checks',[d.jobs(:,1:2),array2table(keys,'VariableNames',{'key','source','maps'})])
    fj_csv(path,'residual',log,'slot sites variants seconds error rmsFx rmsFy rmsFz rmsMx rmsMy rmsMz maxFx maxFy maxFz maxMx maxMy maxMz')
    block=struct('variant',variants,'w',d.w,'jobs',d.jobs,'D',just,'tag',d.tag);
    book.(d.tag)=block;
    save(fullfile(path,'counts.mat'),'block','-v7')
end
if partial,return,end
if ~demo
    r=fj_cases(c,'R_D');take=book.T.jobs.realization==7;
    assert(isequal(book.T.jobs.record(take),r.jobs.record)&&isequal(r.jobs.record,book.W.jobs.record))
    book.R=struct('variant',7:8,'w',r.w,'jobs',r.jobs,'D',book.T.D(:,:,7:8,take),'tag',"R");
    fj_csv(fullfile(out,'R'),'records',r.jobs)
end
fj_local_summary(c,book,J,out,demo)
end
