function report = recount_junction(scope,workers,output)
if nargin<1,scope="record";end
if nargin<2,workers=0;end
if nargin<3,output=string(tempname);end
scope=string(scope);output=string(output);
assert(isscalar(scope)&&ismember(scope,["record" "beam" "full"]))
assert(isscalar(workers)&&workers>=0&&fix(workers)==workers)
assert(isscalar(output)&&strlength(output)>0)
if ~isfolder(output)
    [ok,msg]=mkdir(output);assert(ok,'%s',msg)
else
    listing=dir(output);
    assert(isempty(listing(~ismember({listing.name},{'.','..'}))),'Select an empty directory.')
end
assert(exist('rainflow','file')>0,'Signal Processing Toolbox is required.')
root=string(fileparts(mfilename('fullpath')));
saved=path;restore=onCleanup(@()path(saved));
addpath(fullfile(root,"mechanics"))
params=jsondecode(fileread(fullfile(root,'parameters.json')));
params.data=fullfile(root,'inputs');
meta=readtable(fullfile(root,"inputs","actions","index.csv"),'TextType','string','VariableNamingRule','preserve');
check=readtable(fullfile(root,"results","synchronous","T","records.csv"),'TextType','string','VariableNamingRule','preserve');
env=readmatrix(fullfile(root,'inputs','environment.csv'),'NumHeaderLines',1);
assert(isequal(meta.record,check.record)&&isequal(meta.slot,(1:33)'))
assert(isequal(meta.group,repelem((1:11)',3))&&isequal(meta.realization,repmat((7:9)',11,1)))
w=env(meta.group,5)*params.year_blocks/3;
assert(max(abs(w-meta.annual_blocks))<1e-9 && max(abs(w-check.weight))<1e-9 && abs(sum(w)-52560)<1e-8)
w=check.weight;
M=fj_local_maps(params);
map=readmatrix(fullfile(root,'results','synchronous','section_matrix.csv'),'NumHeaderLines',1);
assert(max(abs(M.frame.eff(:,:,16)-map(:,2:7)),[],'all')<1e-14)
assert(isequal(M.frame.key(16,:),[6 26 2])&&height(M.J)==4207)
assert(isequal(M.variants.path',["I" "D" "I" "D" "I" "D" "I" "D" "U" "E"]))
record=scope=="record"; full=scope=="full";
h=1:33;loc=unique(round(linspace(1,height(M.J),17)))';
if record,h=1;end
if full,loc=(1:height(M.J))';end
if scope=="beam",loc=zeros(0,1);end
az=0:360/512:360-360/512;
if record,az=0:45:315;end
assert(workers~=1,'Use zero for serial execution or at least two workers.')
pool=[];
if workers>0
    assert(license('test','Distrib_Computing_Toolbox'))
    pool=gcp('nocreate');
    if isempty(pool)
        pool=parpool('Processes',workers);
        releasePool=onCleanup(@()delete(pool));
    end
    assert(pool.NumWorkers>=workers)
end
start=tic;pack=cell(numel(h),1);
parfor (k=1:numel(h),workers)
    ticRecord=tic;
    pack{k}=one_record(root,meta(k,:),M,loc,az,params);
    fprintf('Record %02d, %d section angles, %d paths, %.1f s\n',k,numel(az),numel(loc),toc(ticRecord))
end
beam=zeros(numel(az),3,2);shell=zeros(numel(loc),3,10);
checks=zeros(numel(h),7);
for k=h
    beam=beam+w(k)*pack{k}.beam;
    shell=shell+w(k)*pack{k}.shell;
    checks(k,:)=[k w(k) pack{k}.cycles pack{k}.ledger_error pack{k}.section_error pack{k}.shell_error pack{k}.stress_error];
end
report=struct('scope',scope,'records',numel(h),'samples',numel(h)*60001,'angular_points',numel(az),...
    'signed_histories',numel(az)*2*numel(h),'sampled_cycle_rows',sum(checks(:,3)),...
    'largest_cycle_absolute_by_scale',max(checks(:,4)),'max_reference_record_relative',max(checks(:,5)),...
    'shell_paths',numel(loc),'shell_histories',numel(loc)*10*numel(h),...
    'max_shell_record_relative',max(checks(:,6)),'max_projection_relative',max(checks(:,7)),...
    'max_shell_projection_relative',max(M.projection,[],'all'),'equilibrium_residual',M.equilibrium,'workers',workers);
writetable(array2table(checks,'VariableNames',{'slot','weight','cycle_rows','cycle_error','beam_error','shell_error','projection_error'}),fullfile(output,'record_checks.csv'))
if ~record
    annual=readmatrix(fullfile(root,'results','synchronous','T','annual.csv'),'NumHeaderLines',1);
    peaks=readmatrix(fullfile(root,'results','angles','T','M26.csv'),'NumHeaderLines',1);
    peak_results=zeros(6,6);largest=0;
    for p=1:2
        for law=1:3
            sub=annual(annual(:,1)==p & annual(:,2)==law,:);
            assert(isequal(sub(:,3),(1:8)'))
            cur=beam(:,law,p);
            largest=max(largest,relative(cur(1:64:end),sub(:,6)));
            r=peaks(peaks(:,1)==p & peaks(:,2)==law,:);
            [y,pos]=max(cur);
            assert(az(pos)==r(15)&&size(r,1)==1)
            assert(y<=r(14)*(1+1e-8)&&relative(y,r(13))<1e-7)
            peak_results(3*(p-1)+law,:)=[p law cur(193) az(pos) y 1-cur(193)/y];
        end
    end
    assert(largest<1e-7&&report.sampled_cycle_rows==736341)
    report.max_annual_eight_relative=largest;
    report.annual_P4=peak_results(:,3)';
    report.grid_locations=peak_results(:,4)';
    report.grid_maxima=peak_results(:,5)';
    writetable(array2table(peak_results,'VariableNames',{'path','law','P4','best_deg','grid_peak','P4_grid_loss'}),fullfile(output,'section_peaks.csv'))
    writetable(array2table([az' reshape(beam,numel(az),6)],'VariableNames',...
        {'angle_deg','I_air','I_cp','I_free','D_air','D_cp','D_free'}),fullfile(output,'section_annual.csv'))
    if full
        field=readmatrix(fullfile(root,'results','local','T','fixed.csv'),'NumHeaderLines',1);
        assert(isequal(field(:,1),loc))
        Y=reshape(shell,numel(loc),30);
        report.max_shell_annual_relative=relative(Y,field(:,2:end));
        assert(report.max_shell_annual_relative<1e-7)
        mx=readmatrix(fullfile(root,'results','local','T','maxima.csv'),'NumHeaderLines',1);
        assert(size(mx,1)==540)
        order=["A","B","C"];side=["both","brace","host"];sites=zeros(size(mx,1),4);
        for i=1:size(mx,1)
            q=mx(i,1:5);id=find(M.J.construction==order(q(1)) & (q(2)==1|M.J.wall==1) & (q(3)==1|M.J.face==side(q(3))));
            [v,ii]=max(shell(id,q(4),q(5)));
            assert(numel(id)==mx(i,6)&&id(ii)==mx(i,7)&&relative(v,mx(i,8))<1e-7&&M.J.theta_deg(id(ii))==mx(i,9))
            sites(i,:)=[numel(id) id(ii) v M.J.theta_deg(id(ii))];
        end
        report.shell_field_values=numel(Y);
        report.matched_shell_maxima=size(sites,1);
        writetable(array2table([mx(:,1:5) sites],'VariableNames',{'sequence','guard','side','law','variant','count','position','maximum','angle_deg'}),fullfile(output,'shell_peaks.csv'))
        writetable(array2table([loc Y],'VariableNames',["position" reshape(["air_v";"cp_v";"free_v"]+(1:10),1,[])]),fullfile(output,'shell_annual.csv'))
    end
end
report.seconds=toc(start);
handle=fopen(fullfile(output,'summary.json'),'w','n','UTF-8');assert(handle>=0)
finish=onCleanup(@()fclose(handle));
fprintf(handle,'%s\n',jsonencode(report,'PrettyPrint',true));
fprintf('Direct reconstruction passed. Output in %s\n',output)
end

function pack=one_record(root,row,M,loc,az,params)
recordName="aligned_"+row.record;
file=fullfile(root,'inputs','actions',row.record+".mat");
assert(fj_hash(file)==row.mat_sha256)
q=load(file);
assert(isequal(size(q.interface),[60001 6])&&isequal(size(q.cuts),[60001 6 6]))
assert(isequal(q.time_s,(10000:70000)'*params.sample_s))
A=struct('t',q.time_s,'I',q.interface,'J6',q.cuts);
traces=fullfile(root,'results','synchronous','T');
ledger=readmatrix(fullfile(traces,'cycles',recordName+".csv"),'NumHeaderLines',1);
book=readmatrix(fullfile(traces,'record_damage.csv'),'NumHeaderLines',1);
book=book(book(:,1)==row.slot,:);
f=M.frame;
K=f.eff(:,:,16);
pack.beam=zeros(numel(az),3,2);pack.ledger_error=0;pack.stress_error=0;pack.section_error=0;
pack.cycles=0;
for p=1:2
    if p==1
        x=q.interface*f.He(:,:,16)';
        cut=q.interface*f.H(:,:,1)';
    else
        x=q.cuts(:,3:5,1)*K(:,3:5)';
        cut=q.cuts(:,:,1);
    end
    err=norm(x-cut*K','fro')/norm(x,'fro');
    assert(err<1e-9)
    pack.stress_error=max(err,pack.stress_error);
    for j=1:numel(az)
        s=x*[1;cosd(az(j));sind(az(j))];
        if mod(az(j),45)==0
            pt=1+az(j)/45;
            [v,cycle]=damage(s,params,q.time_s);
            e=ledger(ledger(:,1)==p&ledger(:,2)==pt,3:10);
            assert(isequal(size(e),size(cycle))&&isequal(cycle(:,1),e(:,1)))
            assert(max(abs(cycle(:,4:5)-e(:,4:5)),[],'all')<1e-9)
            aerr=max(abs(e-cycle)./max(1e-30,max(abs(e),[],1)),[],'all');
            assert(aerr<1e-7)
            pack.ledger_error=max(aerr,pack.ledger_error);
            pack.cycles=pack.cycles+size(e,1);
            rec=book(book(:,2)==p&book(:,3)==pt,:);
            assert(size(rec,1)==1 && sum(cycle(:,1))==rec(6))
            pack.section_error=max(pack.section_error,relative(v,rec(7:9)));
        else
            v=damage(s,params);
        end
        pack.beam(j,:,p)=v;
    end
end
assert(pack.cycles==size(ledger,1)&&pack.section_error<1e-7)
pack.shell=zeros(numel(loc),3,10);pack.shell_error=0;
if isempty(loc),return,end
X=fj_local_loads(A,M);
data=readmatrix(fullfile(root,'results','local','T','readouts',recordName+".csv"),'NumHeaderLines',1);
for j=1:10
    type=M.variants.path(j);
    U=X.(type);col=7:36;
    if type=="I",col=1:6;end
    V=M.W(loc,col,M.level(j));
    for i=1:32:numel(loc)
        ix=i:min(numel(loc),i+31);Z=U*V(ix,:)';
        for l=1:numel(ix)
            pack.shell(ix(l),:,j)=damage(Z(:,l),params);
        end
    end
    e=data(data(:,2)==j,:);
    assert(isequal(e(loc,1),loc))
    pack.shell_error=max(pack.shell_error,relative(pack.shell(:,:,j),e(loc,3:5)));
end
assert(pack.shell_error<1e-7)
end

function [y,book]=damage(x,c,t)
a=rainflow(x);a=a(a(:,2)>0,:);
u=a(:,2);p=u.^3;q=u.^5/10^c.low_range_intercept;
k=10.^reshape(c.intercepts,1,3);
z=a(:,1).*[min(q,p/k(1)),min(q,p/k(2)),p/k(3)];
y=sum(z,1);
if nargout>1
    book=[a(:,1:3) t(a(:,4)) t(a(:,5)) z];
end
end

function e=relative(a,b)
assert(isequal(size(a),size(b))&&all(isfinite(a),'all')&&all(isfinite(b),'all'))
e=max(abs(a-b)./max(abs(b),1e-28),[],'all');
end
