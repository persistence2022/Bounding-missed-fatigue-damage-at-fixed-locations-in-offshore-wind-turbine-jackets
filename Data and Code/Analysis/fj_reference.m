function [Q,S,L]=fj_reference(c,d,X,t,force)
if nargin<5,force=false;end
n=size(X{1},3)*d.g;Q=zeros(n,10,d.nr);S=cell(n,d.nr);
root=fullfile(c.cache,'oracles');if ~isfolder(root),mkdir(root);end
L=zeros(d.nr,5);hashes=strings(d.nr,1);
for r=1:d.nr
    key=t.counts(r);data=fullfile(root,key+".mat");info=fullfile(root,key+".json");
    cached=false;tic0=tic;
    if ~force && isfile(info) && isfile(data)
        f=jsondecode(fileread(info));
        if string(f.key)==key && string(f.sha256)==fj_hash(data)
            z=load(data,'q','s','tag');
            assert(z.tag==key && numel(z.s)==n && all(isfinite(z.q),'all'))
            cached=true;q=z.q;s=z.s;hashes(r)=string(f.sha256);clear z
        end
    end
    tc=toc(tic0);te=0;
    if ~cached
        start=tic;[q,s]=fj_direct(X{r},d.g);te=toc(start);
        tag=key;
        save(data,'q','s','tag','-v7')
        hashes(r)=fj_hash(data);fj_json(info,struct('key',key,'sha256',hashes(r),'wall',te,'record',d.jobs.record(r),'series',d.jobs.series(r)));
    end
    Q(:,:,r)=q;S(:,r)=s(:);L(r,:)=[r cached tc te toc(tic0)];
    clear q s
    fprintf('Grid %s %02d/%d from checked cache %d, %.2f s\n',d.name,r,d.nr,cached,L(r,5))
end
if ~isfolder(d.dest),mkdir(d.dest);end
jj=d.jobs(:,{'slot','series','record'});jj.input_hash=t.responses;jj.key=t.counts;jj.cache_hash=hashes;
fj_csv(d.dest,'reference_keys',jj);
fj_csv(d.dest,'reference_times',L,'slot reused check_s direct_s elapsed_s')
end
