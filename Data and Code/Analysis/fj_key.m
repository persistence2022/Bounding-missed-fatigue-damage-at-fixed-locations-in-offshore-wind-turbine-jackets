function t=fj_key(c,d)
base=["parameters.json","fj_config.m","fj_cases.m","fj_field.m","fj_project.m","fj_direct.m","fj_range.m","fj_reference.m","fj_key.m","fj_hash.m","fj_codekey.m"];
if d.phys
    sources=dir(fullfile(c.data,'structure','*.csv'));
    base=[base,"fj_binary.m","fj_section.m","j6_frame.m","j6_maps.m","inputs/table_A1.csv","inputs/structure/"+string({sources.name})];
else
    base=[base,"fj_xframe.m","fj_xload.m","inputs/innwind/leg.csv","inputs/innwind/brace.csv","inputs/innwind/options.json"];
end
[code,meta]=fj_codekey(c,base);response=strings(d.nr,1);ident=response;
for r=1:d.nr
    if d.phys,response(r)=fj_hash(d.files(r));
    else,response(r)=fj_hash(d.jobs.record(r)+code,"text");end
    ident(r)=fj_hash(strjoin([code,response(r),d.type,string(d.g)],"|"),"text");
end
t=struct('counts',ident,'code',code,'meta',meta,'responses',response,'grid',d.g,'path',d.type);
end
