function report=recount_tower(scope,output)
if nargin<1,scope="record";end
if nargin<2,output=string(tempname);end
scope=string(scope);output=string(output);
assert(isscalar(scope)&&ismember(scope,["record" "full"]))
assert(isscalar(output)&&strlength(output)>0&&exist('rainflow','file')>0)
if isfolder(output)
    files=dir(output);assert(~any(~ismember({files.name},{'.','..'})),'Choose an empty output directory.')
else
    [ok,msg]=mkdir(output);assert(ok,'%s',msg)
end
root=string(fileparts(mfilename('fullpath')));
saved=path;finish=onCleanup(@()path(saved));
addpath(fullfile(root,"mechanics"))
o=fullfile(root,'inputs','observation');
v=fullfile(root,'results','observation');
info=readtable(fullfile(o,'blocks.csv'),'TextType','string','VariableNamingRule','preserve');
assert(height(info)==475&&isequal(info.block,(1:475)')&&numel(unique(info.pair_hash))==475)
assert(all(info.length==120000)&&all(info.gap_to_prior_s(2:end)>=0))
index=readmatrix(fullfile(v,'influence','index.csv'),'NumHeaderLines',1);
[~,~,a]=unique(info.date,'stable');[~,~,b]=unique(info.source,'stable');[~,~,c]=unique(info.chunk,'stable');
unit=[info.block a b c];
assert(isequal(unit,index(:,1:4))&&isequal(max(unit),[475 14 10 68]))
clock=readmatrix(fullfile(v,'clock.csv'),'NumHeaderLines',1);
w=readmatrix(fullfile(v,'influence','windows.csv'),'NumHeaderLines',1);
raw=readmatrix(fullfile(v,'directions.csv'),'NumHeaderLines',1);
theta=(0:31)'*5.625;
assert(isequal(raw(:,1:3),[repelem(info.block,32) repmat([(1:32)' theta],475,1)]))
q=zeros(475,32,2);ds=zeros(475,3);windows_checked=0;
start=tic;which=1:475;
if scope=="record",which=324;end
for k=which
    file=fullfile(o,info.path(k));
    assert(fj_hash(file)==info.sha256(k))
    s=read_record(file);
    t=s(:,1);x=s(:,2:3);
    err=abs(t-t(1)-(0:119999)'/200);
    assert(all(diff(t)>0)&&all(err<=max(1e-4,2*double(eps(single(t))))))
    ds(k,1)=max(abs(clock(k,2:4)-[min(diff(t)) max(diff(t)) max(err)]));
    assert(ds(k,1)<1e-10&&all(std(x)>0))
    if any(k==w(:,1))
        z=reshape(x,200,600,2);
        rows=w(w(:,1)==k,2:end);
        y=[(0:599)' squeeze(mean(z,1)) squeeze(std(z,0,1)) squeeze(min(z,[],1)) squeeze(max(z,[],1))];
        ds(k,2)=max(abs(y-rows)./max(1,abs(rows)),[],'all');
        assert(ds(k,2)<1e-10)
        windows_checked=windows_checked+size(y,1);
    end
    for j=1:32
        direction=[cosd(theta(j));sind(theta(j))];
        cycles=rainflow(x*direction);
        assert(all(ismember(cycles(:,1),[0.5 1]))&&all(cycles(:,2)>=0))
        q(k,j,:)=cycles(:,1)'*(cycles(:,2).^[3 5]);
    end
    ref=raw(raw(:,1)==k,4:5);
    ds(k,3)=relative(squeeze(q(k,:,:)),ref);
    assert(ds(k,3)<1e-7)
    if mod(k,50)==0,fprintf('Records %d\n',k);end
end
report=struct('scope',scope,'records',numel(which),'samples',numel(which)*120000,'directions',32,...
    'windows',windows_checked,'error',max(ds,[],1));
writetable(array2table([which' ds(which,:)],'VariableNames',{'block','clock_absolute','window_scaled','direction_relative'}),fullfile(output,'record_checks.csv'))
if scope=="full"
    assert(windows_checked==4200&&all(q>0,'all'))
    base=fullfile(v,'influence');
    profiles=readmatrix(fullfile(base,'profile.csv'),'NumHeaderLines',1);
    impact=readmatrix(fullfile(base,'delete_unit.csv'),'NumHeaderLines',1);
    rules=readmatrix(fullfile(base,'summary.csv'),'NumHeaderLines',1);
    assert(size(impact,1)==1134&&size(profiles,1)==192&&size(rules,1)==6)
    q0=accumarray(b,1);tested=0;peakerr=0;score=zeros(6,5);
    for m=1:2
        p=1+2*m;A=q(:,:,m);
        perfile=zeros(10,32);
        for k=1:10
            perfile(k,:)=mean(A(b==k,:),1);
        end
        summaries=[mean(A,1);mean(A./max(A,[],2),1);mean(perfile,1)];
        assert(relative(summaries(3,:),((1./q0(b))'*A)/10)<1e-10)
        for h=1:3
            y=summaries(h,:);
            [f,pos]=max(y);
            sub=rules(rules(:,1)==p&rules(:,2)==h,:);
            cellset=profiles(profiles(:,1)==p&profiles(:,2)==h,:);
            assert(size(sub,1)==1&&pos==sub(3)&&theta(pos)==sub(4)&&isequal(theta,cellset(:,3)))
            aerr=relative(f,sub(5));berr=relative(y'/f,cellset(:,4));
            assert(aerr<1e-7&&berr<1e-7,'Power %d rule %d. Errors %g %g',p,h,aerr,berr)
            peakerr=max([peakerr aerr berr]);
            score((m-1)*3+h,:)=[p h pos theta(pos) f];
        end
        for h=1:4
            for key=1:max(unit(:,h))
                sel=unit(:,h)==key;
                y=mean(A(~sel,:),1);[f,pos]=max(y);
                z=impact(impact(:,1)==p&impact(:,2)==h&impact(:,3)==key,:);
                assert(size(z,1)==1&&z(4)==sum(sel)&&pos==z(7)&&theta(pos)==z(8)&&theta(pos)==90)
                peakerr=max(peakerr,relative(f,z(9)));
                tested=tested+1;
            end
        end
    end
    assert(tested==1134&&peakerr<1e-7)
    report.omissions=tested;report.winning_angles=score(:,4)';
    report.max_profile_and_peak_relative=peakerr;
    report.fifth_share=sum(q(324:326,17,2))/sum(q(:,17,2));
    assert(abs(report.fifth_share-0.805686)<5e-7)
    writetable(array2table(score,'VariableNames',{'power','rule','position','angle_deg','peak'}),fullfile(output,'directions.csv'))
end
report.seconds=toc(start);
file=fopen(fullfile(output,'summary.json'),'w','n','UTF-8');assert(file>=0)
release=onCleanup(@()fclose(file));
fprintf(file,'%s\n',jsonencode(report,'PrettyPrint',true));
fprintf('Paired tower records passed. Output in %s\n',output)
end

function z=read_record(f)
file=fopen(f,'rb','ieee-le');assert(file>=0);release=onCleanup(@()fclose(file));
z=fread(file,[3 Inf],'single')';assert(isequal(size(z),[120000 3])&&all(isfinite(z),'all'))
end

function e=relative(a,b)
assert(isequal(size(a),size(b))&&all(isfinite(a),'all')&&all(isfinite(b),'all'))
e=max(abs(a-b)./max(abs(b),1e-28),[],'all');
end
