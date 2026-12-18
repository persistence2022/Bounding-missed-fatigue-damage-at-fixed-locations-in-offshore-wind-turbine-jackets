function fj_csv(root,name,v,header)
if ~isfolder(root),mkdir(root);end
p=fullfile(root,string(name)+".csv");
if istable(v)
    for k=1:width(v)
        col=v.Properties.VariableNames{k};x=v.(col);
        if isfloat(x),v.(col)=compose('%.17g',x);end
    end
    writetable(v,p,'Encoding','UTF-8');return
end
names=split(string(strtrim(header)));k=numel(names);
assert(isempty(v)||size(v,2)==k,'Wrong number of fields in %s',p)
f=fopen(p,'wt','n','UTF-8');assert(f>0)
cl=onCleanup(@()fclose(f));fprintf(f,'%s\n',strjoin(names,','));
if ~isempty(v)
    fmt=[repmat('%.17g,',1,k-1),'%.17g\n'];fprintf(f,fmt,v');
end
end
