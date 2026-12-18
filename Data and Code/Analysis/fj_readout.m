function fj_readout(c,selector)
if nargin<2,selector="";end
if selector=="demo",c.out=fullfile(c.record,'pilot');seq="pilot";key="aligned_F04_R01";
else,seq=["T","W"];key="F05_R07";end
M=fj_local_maps(c);
root=fullfile(c.out,'local');out=fullfile(root,'examples');
for group=seq
    Y=readmatrix(fullfile(root,group,'maxima.csv'),'NumHeaderLines',1);
    arms=[7,8];if group=="W",arms=8;end
    target=Y(Y(:,3)==1&Y(:,4)==1&ismember(Y(:,5),arms),:);
    tab=[];dest=fullfile(out,group);
    for j=1:height(target)
        p=target(j,:);[q,cy]=read_J6_M26(group,key,p(5),p(7),M,c);
        assert(abs(q.annual(1)/p(8)-1)<1e-7)
        name="v"+p(5)+"_p"+p(7);
        fj_csv(dest,name,[q.t q.stress q.effective],'time_s structural_MPa effective_MPa')
        fj_csv(dest,name+"_cycles",cy,'count range_MPa mean_MPa start_s finish_s air cp free')
        fj_csv(dest,name+"_blocks",q.ledger)
        tab=[tab;p([1 2 5 7 9 10 11]) q.gain length(q.t) height(cy) q.weight q.rate q.weighted q.annual q.error];
    end
    fj_csv(dest,'index',tab,'sequence guard variant position angle_deg host parent gain samples cycles weight air cp free year_air year_cp year_free total_air total_cp total_free error')
    fj_json(fullfile(dest,'record.json'),struct('name',q.name,'source',q.source,'matrices',M.mapkey,'code',fj_codekey(c,["read_J6_M26.m","fj_readout.m","fj_time_windows.m"])))
    fprintf('Replayed %d condition-specific readouts of %s, max cycle discrepancy %.3g.\n',height(tab),q.name,max(tab(:,end)))
end
end
