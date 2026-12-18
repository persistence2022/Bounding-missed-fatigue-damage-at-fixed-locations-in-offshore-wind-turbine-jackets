function fj_influence(c,selector)
if nargin<2,selector="";end
if selector=="test"
    Y=[100 2 3 1;1 10 8 3;2 12 2 5;3 6 7 2];x=peak(mean(Y,1),[1 3]);
    assert(x(1)==1&&x(4)==0);x=peak(mean(Y(2:4,:),1),[1 3]);assert(x(1)==2&&abs(x(4)-11/28)<1e-12)
    disp('Influence test passed.');return
end
base=fullfile(c.out,'observation');src=fullfile(fileparts(c.root),'Supplement','inputs','observation');dest=fullfile(base,'influence');
opts=detectImportOptions(fullfile(src,'blocks.csv'),'VariableNamingRule','preserve');
opts=setvartype(opts,{'source','date','chunk','path','first'},'string');
T=readtable(fullfile(src,'blocks.csv'),opts);
clip=selector=="clip";if clip,dest=fullfile(c.record,'sensor_clip');end
coh=unique(T.chunk,'stable');
if clip,coh=coh(1:3);T=T(ismember(T.chunk,coh),:);end
[~,~,day]=unique(T.date,'stable');[~,~,doc]=unique(T.source,'stable');[~,~,group]=unique(T.chunk,'stable');
unit=[T.block day doc group];n=height(T);val=zeros(n,32,2);
for k=1:numel(coh)
    a=readmatrix(fullfile(base,'groups',coh(k),'full.csv'),'NumHeaderLines',1);
    x=a(a(:,2)<=32,:);ii=find(group==k);assert(height(x)==numel(ii)*32)
    for j=1:2,val(ii,:,j)=reshape(x(:,j+4),32,[])';end
end
assert(all(val>0,'all'))
fj_csv(dest,'index',[array2table(unit,'VariableNames',{'block','day','file','chunk'}) T(:,{'date','first','source'})])
stats=zeros(n,16);win=[];at=[324 325 326 428];at=at(at<=n);
inspect=clip*ones(n,1)>0;
for k=at,inspect=inspect|(abs(T.block-k)<=1 & doc==doc(k));end
for k=1:n
    x=read0(fullfile(src,T.path(k)));stats(k,:)=[mean(x) std(x) min(x) max(x) mean(x(end-1999:end,:))-mean(x(1:2000,:)) ...
        sqrt(mean(diff(x).^2)) max(abs(diff(x))) median(abs(diff(x)))];
    if inspect(k)
        z=reshape(x,200,600,2);
        win=[win;repmat(k,600,1) (0:599)' squeeze(mean(z)) squeeze(std(z)) squeeze(min(z)) squeeze(max(z))];
    end
end
fj_csv(dest,'samples',[unit stats],'block day file chunk mean1 mean2 sd1 sd2 min1 min2 max1 max2 drift1 drift2 increment1 increment2 jump1 jump2 med1 med2')
fj_csv(dest,'windows',win,'block start_s mean1 mean2 sd1 sd2 min1 min2 max1 max2')
rules=[];profile=[];impact=[];importance=[];coarse=1:8:32;theta=(0:31)'*5.625;
for j=1:2
    exponent=1+2*j;y=val(:,:,j);p=max(y,[],2);z=peak(mean(y,1),coarse);cur=y(:,z(1));a=cur/sum(cur);b=p/sum(p);
    importance=[importance;repmat(exponent,n,1) unit cur p a b];
    q0=accumarray(doc,1);weights=[ones(n,1) 1./p 1./q0(doc)];mat=[mean(y,1);mean(y./p,1);(weights(:,3)'*y)/sum(weights(:,3))];
    for u=1:3
        x=peak(mat(u,:),coarse);r=weights(:,u).*y(:,x(1));r=r/sum(r);v=sort(r,'descend');
        rules=[rules;exponent u x v(1) sum(v(1:min(3,n))) sum(v(1:min(10,n))) 1/sum(v.^2)];
        profile=[profile;repmat([exponent u],32,1) theta mat(u,:)'/x(3)];
    end
    for dim=1:4
        for i=1:max(unit(:,dim))
            h=unit(:,dim)==i;if all(h),continue,end
            q=mean(y(~h,:),1);u=peak(q,coarse);
            impact=[impact;exponent dim i sum(h) sum(a(h)) sum(b(h)) u 1-q(z(1))/u(3)];
        end
    end
end
fj_csv(dest,'weight',importance,'order block day file chunk fixed moving fixed_share moving_share')
fj_csv(dest,'summary',rules,'order rule winner angle peak loss8 margin top1 top3 top10 effective_count')
fj_csv(dest,'profile',profile,'order rule angle relative')
fj_csv(dest,'delete_unit',impact,'order unit id removed fixed_share moving_share winner angle peak loss8 margin old_loss')
fprintf('Preserved %d records. Checked %d omissions and %d time windows.\n',n,height(impact),height(win))
end
function x=read0(p)
f=fopen(p,'rb','ieee-le');assert(f>=0);cl=onCleanup(@()fclose(f));
x=fread(f,[3 Inf],'single')';assert(height(x)==120000);x=x(:,2:3);
end
function y=peak(z,grid)
[u,idx]=max(z);s=sort(z,'descend');y=[idx (idx-1)*5.625 u 1-max(z(grid))/u 1-s(2)/u];
end
