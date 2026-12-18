function fj_pack_test(c)
root=fullfile(c.cache,'validation');if ~isfolder(root),mkdir(root);end
testlog=[];base=c;
base.out=fullfile(c.record,'pilot');base.cache=fullfile(c.cache,'pilot');
for tag=["pilot_D","pilot_I"]
    [S,~,~,G]=fj_restore(base,tag);t=tic;old=fj_support_check(G,S,true);t1=toc(t);
    t=tic;new=fj_packed(G,S,true);t2=toc(t);
    rel=max(abs(old-new)./max(1,abs(old)),[],'all','omitnan');assert(rel<1e-8)
    testlog=[testlog;size(S) numel(G.ids) rel t1 t2];
end
d=fj_cases(c,'X');keys=fullfile(d.dest,'reference_keys.csv');
if isfile(keys)
    R=readtable(keys,'TextType','string');p=fullfile(c.cache,'oracles',R.key(1)+".mat");
    if isfile(p)
        x=load(p,'q','s');S=x.s(1:8:end);Q=x.q(1:8:end,:);ids=(1:112)';
        G=fj_support(S,ids,Q);
        t=tic;old=fj_support_check(G,S,false);t1=toc(t);
        t=tic;new=fj_packed(G,S,false);t2=toc(t);
        rel=max(abs(old-new)./max(1,abs(old)),[],'all','omitnan');assert(rel<1e-8)
        testlog=[testlog;numel(ids) 1 numel(G.ids) rel t1 t2];
    end
end
disp(testlog)
fj_csv(root,'packed_verification',testlog,'positions records targets discrepancy direct_s packed_s')
end
