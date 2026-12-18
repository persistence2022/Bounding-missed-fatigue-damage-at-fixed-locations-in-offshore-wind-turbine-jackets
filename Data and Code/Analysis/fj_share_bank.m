function b=fj_share_bank(c,n)
assert(ismember(n,[64 128 256 512 1024]))
input=fullfile(c.out,'readings','profiles');
profile=fullfile(c.out,'mapping','azimuth','256');
d=fj_cases(c,'T_D');u=fj_cases(c,'T_I');assert(isequal(d.jobs,u.jobs))
assert(d.nr==33&&isequal(d.jobs.group,repelem((1:11)',3))&&isequal(d.jobs.realization,repmat((7:9)',11,1)))
p=reshape(d.w,3,[]);assert(all(p==p(1,:),'all'))
w=d.w'*3;assert(all(w>0)&&abs(sum(w)/3-c.year_blocks)<1e-8)
src=["I18" "I52" "D46" "D52"];arc=readmatrix(fullfile(profile,'arcs.csv'),'NumHeaderLines',1);
for k=1:3
    assert(isequal(unique(arc(arc(:,1)==1&arc(:,2)==k&arc(:,8)==1,4)),[18;52]))
    assert(isequal(unique(arc(arc(:,1)==2&arc(:,2)==k&arc(:,8)==1,4)),46))
end
desc=[1 18;1 52;2 46;2 52];f=cell(4,1);audit=zeros(12,9);base=d.jobs;
for j=1:4
    folder=fullfile(input,src(j));a=readmatrix(fullfile(folder,"grid_"+string(n)+".csv"),'NumHeaderLines',1);
    records=readtable(fullfile(folder,'records.csv'),'TextType','string');
    assert(isequal(records(:,base.Properties.VariableNames),base))
    assert(isequal(a(:,1),repelem((1:33)',n))&&isequal(a(:,2),repmat((0:n-1)'*360/n,33,1)))
    y=reshape(a(:,3:end),n,33,3,11).*w;
    h=struct('name',src(j),'path',desc(j,1),'sec',desc(j,2),'v',y(:,:,:,1),'l',y(:,:,:,2),'u',y(:,:,:,3),...
        'L',y(:,:,:,4:7),'U',y(:,:,:,8:11),'theta',(0:n-1)'*360/n);
    for k=1:3
        V=h.v(:,:,k);score=sum(V,2)/3;[peak,i]=max(score);assert(peak>0)
        H=h.u(:,:,k);z=permute(h.U(:,:,k,:),[1 4 2 3]);Z=reshape(z,4*n,33);
        assert(all(Z>0,'all'))
        opp=unique([i;round(linspace(1,n,min(n,64)))';mod(i-1+(-4:4)',n)+1]);
        a0=support(Z-V(i,:));e0=support(H-V(i,:));
        for t=reshape(opp,1,[])
            near=find(a0>=-1e-8*peak);a0(near)=min(a0(near),support(Z(near,:)-V(t,:)));
            near=find(e0>=-1e-8*peak);e0(near)=min(e0(near),support(H(near,:)-V(t,:)));
        end
        up=min(max(reshape(a0,n,4),[],2),e0);keep=find(up>=-1e-8*peak);
        assert(~isempty(keep)&&ismember(i,keep))
        points=unique([keep;mod(keep,n)+1]);
        h.ix{k}=keep;h.ids{k}=points;h.node{k}=V(points,:);
        h.hi{k}=reshape(z(keep,:,:),[],33);
        h.arc{k}=repmat(keep,4,1);h.col{k}=repelem((1:4)',numel(keep));
        h.mid(k)=i;
        J=mean(h.hi{k},2)*11;u0=max(J);u1=max(mean(H(keep,:),2))*11;
        assert(min(u0,u1)>=peak*(1-1e-9))
        audit((j-1)*3+k,:)=[j k n nnz(e0>=-1e-8*peak) numel(keep) h.theta(i) peak u1 u0];
    end
    f{j}=h;
end
b=struct('f',{f},'w',w,'n',n,'audit',audit,'jobs',base);
end
function u=support(v)
u=sum(max(reshape(v,size(v,1),3,11),[],2),3);
end
