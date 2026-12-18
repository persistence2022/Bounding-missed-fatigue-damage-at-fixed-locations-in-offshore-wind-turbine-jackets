function [id,meta]=fj_codekey(c,names)
names=string(names(:));hashes=strings(size(names));
for k=1:numel(names),hashes(k)=fj_hash(fullfile(c.root,names(k)));end
meta=struct('release',version,'platform',computer,'signal',ver('signal'),'optimization',ver('optim'),...
    'matlabthreads',maxNumCompThreads,'paths',names,'sha256',hashes);
id=fj_hash(jsonencode(meta),"text");
end
