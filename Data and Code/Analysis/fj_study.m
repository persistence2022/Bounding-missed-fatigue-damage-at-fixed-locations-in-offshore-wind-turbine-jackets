function j=fj_study(c,name,only)
if nargin<3,only=false;end
d=fj_cases(c,name);tic0=tic;
if ~isfolder(d.dest),mkdir(d.dest);end
t=fj_key(c,d);fj_json(fullfile(d.dest,'inputs.json'),t)
[X,L,F]=fj_field(c,d);fj_save_field(d,L,F);clear F
tprep=toc(tic0);fprintf('Study %s. Prepared %d records after %.2f s.\n',d.name,d.nr,tprep)
if d.tag=="N"
    [Q,S]=fj_reference(c,d,X,t);
    for a=1:d.nr
        f=fullfile(d.dest,d.jobs.series(a)+"_"+d.jobs.record(a));
        fj_csv(f,'direct',[(1:size(Q,1))',Q(:,:,a)],'position M3 M5 air cp free largest_range cycles total_variation above_air above_cp')
    end
    j=struct('cases',d.nr,'elapsed',toc(tic0));save(fullfile(d.dest,'diagnostics.mat'),'Q','t');return
end
method=["single","mixed","shape"];log=zeros(3,19);prefix=cell(2,1);
for a=1:3
    P=fj_screen(X,d.w,d.g,method(a),c.margin);
    b=fj_status(P);log(a,:)=[a b];
    fprintf('%s %s. Queried %d/%d, still eligible %d, %.3fs.\n',d.name,method(a),P.queries,P.full,numel(P.sites),P.time(end))
    if a<3,prefix{a}=rmfield(P,'S');end
end
vselect=toc(tic0);G=fj_support(P.S,P.sites,P.Q,c.margin);
fprintf('Strict winners %d, unresolved or tied %d, exact exclusions %d\n',length(G.strict),length(G.undecided),length(G.ids)-length(G.active))
assert(all(P.called(G.active)))
fj_csv(d.dest,'screen_cost',log,'method positions records anchors opponents single_excluded mixed_excluded rank_extra queried_sites possible queries full fraction LP_count anchor_s coarse_s rank_s extra_s total_s')
vexact=toc(tic0);[Q,S]=fj_reference(c,d,X,t);vref=toc(tic0);
for a=1:2
    W=prefix{a};W.S=P.S;
    assert(all(W.called | ~P.called))
    verify(a)=fj_verify(W,X,Q,S);
end
clear W prefix
T=fj_verify(P,X,Q,S);verify(3)=T;
vcheck=toc(tic0);V=fj_packed(G,S,true);vsup=toc(tic0);fj_report_screen(d.dest,P,G,T,V)
A=rmfield(P,{'S','knots'});clear P
[Y,k]=fj_values(d,Q);
fix=zeros(3,10);
for a=1:3
    v=verify(a);fix(a,:)=[a v.wrong max(v.annual_error) v.queried_error v.power v.prefix v.shape v.knots v.max_violation];
end
fj_csv(d.dest,'audit',fix,'method wrong annual_error queried_error third_ratio fifth_ratio prefix_ratio shape_ratio knots normalized_violation')
save(fullfile(d.dest,'reference.mat'),'Q','t','G','A','verify','Y','k','-v7')
j=struct('study',d.name,'preparation_s',tprep,'sites',size(Q,1),'ranking',k,'exact',G.time,...
    'strict',G.strict,'retained',G.active,'indeterminate',G.undecided,'checks',fix,'cost',log);
j.stages=struct('scan_s',vselect-tprep,'support_and_export_s',vexact-vselect,'oracle_s',vref-vexact,...
    'verify_s',vcheck-vref,'support_replay_s',vsup-vcheck);
fprintf('Audit and support replay took %.2f and %.2f s.\n',vcheck-vref,vsup-vcheck)
if only,return,end
E=fj_curve(S,Q,d.w,G.active);out=fullfile(d.dest,'families');
fj_csv(out,'all_knees',E.pieces,'from_z to_z position')
fj_csv(out,'contacts',E.touch,'position recovered_fraction squared_knee equalities')
U=fj_response(S,G,d.w,E,out);
A0=fj_lists(d,S,Q,Y,A,G,E,U);
save(fullfile(d.dest,'families.mat'),'E','U','A0','-v7')
j.missed=A0.summary;
if d.phys
    cap=c.max_grid;if d.short,cap=128;end
    R=fj_angular(X,d.w,S,Q,fullfile(d.dest,'continuous'),16,cap,c.continuous_tolerance);j.angular=R.full;
end
j.elapsed=toc(tic0);
fj_json(fullfile(d.dest,'study.json'),j)
fprintf('Completed %s in %.2f s.\n',d.name,j.elapsed)
end
