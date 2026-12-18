function d=fj_cases(c,name)
name=string(name);s=split(name,"_");tag=s(1);g=c.grid;
if numel(s)>1,path=s(2);else,path="X";end
cases=readtable(fullfile(c.data,'jobs.csv'),'TextType','string','VariableNamingRule','preserve');
env=readmatrix(fullfile(c.data,'environment.csv'),'NumHeaderLines',1);
assert(height(cases)==56 && numel(unique(cases.wind_seed))==33 && abs(sum(env(:,5))-1)<1e-10)
phys=true;short=false;
switch tag
    case "T",z=cases(cases.series=="aligned",:);m=3;
    case "R",z=cases(cases.series=="aligned"&cases.realization==7,:);m=1;
    case "W",z=cases(cases.series=="oblique",:);m=1;
    case "N",z=cases(~ismember(cases.series,["aligned","oblique"]),:);m=0;
    case "X"
        z=table(repmat("frame",6,1),compose("X%02d",(1:6)'),(1:6)',ones(6,1),'VariableNames',{'series','record','group','realization'});
        phys=false;m=0;
    case "pilot"
        z=cases(cases.group==4&cases.realization==7,:);z.record(:)="F04_R01";z.realization(:)=1;
        m=0;short=true;g=32;
    otherwise,error('Unrecognized study')
end
z=sortrows(z,{'group','realization','series'});z=z(:,{'series','record','group','realization'});nr=height(z);
if m>0
    assert(nr==11*m);z.weight=c.year_blocks*env(z.group,5)/m;
    assert(abs(sum(z.weight)-c.year_blocks)<1e-8)
elseif tag=="N",z.weight=zeros(nr,1);
else,z.weight=ones(nr,1)/nr;end
z.slot=(1:nr)';files=strings(nr,1);
if phys
    assert(any(path==["D","I"]))
    sig="response";if short,sig="preflight";end
    files=fullfile(c.data,sig,z.series,z.record,"base.outb");
end
d=struct('name',name,'tag',tag,'type',path,'phys',phys,'short',short,'g',g,'jobs',z,'w',z.weight,...
    'nr',nr,'files',files,'dest',fullfile(c.out,'studies',name),'work',fullfile(c.cache,name));
end
