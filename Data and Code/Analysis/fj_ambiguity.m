function fj_ambiguity(c,selector)
if nargin<2,selector="";end
if selector=="test",fj_ambiguity_test();return,end
pilot=selector=="demo";root=fullfile(c.out,'local');
if pilot,root=fullfile(c.record,'pilot','local');end
src=fullfile(root,'exchange');dest=fullfile(src,'radius');
J=readtable(fullfile(root,'locations.csv'),'TextType','string','VariableNamingRule','preserve');
if pilot,labels="pilot";else,labels=["T","R","W"];end
levels=[.99 .95 .90];assign=repmat(1:5,11,1);pairs=nchoosek(1:5,2);
for j=1:10,assign(j+1,pairs(j,:))=fliplr(pairs(j,:));end
bits=fliplr(dec2bin(1:2047,11)-'0');card=sum(bits,2);pattern=zeros(2047,5);
for z=1:5
    pattern(:,z)=(bits*(double(assign(:,z)==(1:5)))>0)*(2.^(0:4))';
end
masks=logical(fliplr(dec2bin(0:31,5)-'0'));
fj_csv(dest,'states',[(0:10)' assign],'state cut1 cut2 cut3 cut4 cut5')
nj=0;values=[];critical=[];counts=[];trace=[];err=0;closest=Inf;
for coh=1:numel(labels)
    name=labels(coh);path=fullfile(src,name);p=read(path,'profiles');g=read(path,'guarantee');
    if name=="R"
        L=read(fullfile(src,'T'),'loads');
        t=readtable(fullfile(src,'T','register.csv'),'TextType','string','VariableNamingRule','preserve');
        ix=find(t.realization==7);
        L=L(ismember(L(:,1),ix),:);assert(height(L)==110)
    else,L=read(path,'loads');end
    slots=unique(L(:,1));ball=[];
    for n=1:numel(slots)
        u=L(L(:,1)==slots(n),:);assert(isequal(u(:,2),(1:10)'))
        for k=1:2
            dist=zeros(5);dist(sub2ind([5 5],pairs(:,1),pairs(:,2)))=u(:,7+2*k).^2/2;
            [r,w,e]=fj_error_ball(dist+dist');err=max(err,e);
            ball=[ball;repmat([slots(n) k],31,1) (1:31)' r w];
        end
    end
    fj_csv(dest,"balls_"+name,ball,'source_slot block subset lower upper w1 w2 w3 w4 w5')
    assert(all(ball(1:31,3)==(1:31)'))
    [mxl,ilat]=max(reshape(ball(:,4),31,[]),[],2);mxu=max(reshape(ball(:,5),31,[]),[],2);
    U=mxl(pattern);V=mxu(pattern);rho=zeros(2047,32);ups=rho;key=rho;
    for idx=2:32
        q=find(masks(idx,:));[rho(:,idx),az]=max(U(:,q),[],2);
        ups(:,idx)=max(V(:,q),[],2);key(:,idx)=q(az);
    end
    for arm=unique(p(:,1))'
        y=p(p(:,1)==arm,:);assert(isequal(reshape(y(:,2),height(J),11),repmat(0:10,height(J),1)))
        for joint=1:3
            a=["A","B","C"];
            for wall=0:1
                ids=J.construction==a(joint) & J.wall>=wall;
                for law=1:3
                    Y=reshape(y(:,3+law),height(J),11);Y=Y(ids,:);
                    b=g(g(:,1)==arm&g(:,2)==joint&g(:,3)==wall&g(:,4)==law,:);
                    assert(isequal(b(:,5),(0:31)'))
                    nj=nj+1;head=[nj coh arm joint wall law];
                    for li=1:3
                        target=levels(li);[bad,ok,near]=fj_conflicts(Y,target);closest=min(closest,near);
                        h=[head li target];two=bad(card(bad)==2);
                        counts=[counts;h nnz(~ok) length(bad) numel(two) near];
                        critical=[critical;repmat([nj li],numel(bad),1) bad card(bad)];
                        val=Inf(32,1);ub=val;pair=val;cause=zeros(32,1);cut=cause;slot=cause;typ=cause;
                        if ~isempty(bad)
                            [v,aa]=min(rho(bad,:),[],1);
                            val=v';ub=min(ups(bad,:),[],1)';cause=reshape(bad(aa),[],1);
                            if ~isempty(two),pair=min(rho(two,:),[],1)';end
                            for i=2:32
                                cut(i)=key(cause(i),i);code=pattern(cause(i),cut(i));row=code+31*(ilat(code)-1);
                                slot(i)=ball(row,1);typ(i)=ball(row,2);
                            end
                        end
                        assert(all((b(:,9)>=target)==(val>0)) && all(val<=pair+1e-10))
                        for i=0:31,assert(all(val(bitand(0:31,i)==i)>=val(i+1)-1e-10)),end
                        values=[values;repmat(h,32,1) (0:31)' sum(masks,2) b(:,9) val ub pair cause cut slot typ];
                    end
                end
            end
        end
    end
    trace=[trace;coh height(L) height(ball) nj];
    fprintf('Ambiguity %s. %d distances. %d decisions so far.\n',name,2*height(L),nj)
end
fj_csv(dest,'distances',trace,'cohort pairs balls cumulative')
fj_csv(dest,'minimal',critical,'condition level subset states')
fj_csv(dest,'conflicts',counts,'condition cohort variant sequence wall law level target inconsistent minimal pairwise nearest')
fj_csv(dest,'thresholds',values,'condition cohort variant sequence wall law level target mask count exact lower upper pairs conflict cut source_slot block')
groups=[1 8;1 9;1 10;1 0];if ~pilot,groups=[groups;2 8;3 8];end
groups=[groups;0 0];summary=[];front=[];
for j=1:size(groups,1)
    h=groups(j,:);sel=(values(:,2)==h(1)|h(1)==0)&(values(:,3)==h(2)|h(2)==0);
    for q=1:3
        v=values(sel&values(:,7)==q,:);w=reshape(v(:,12),32,[]);[low,which]=min(w,[],2);
        upper=min(reshape(v(:,13),32,[]),[],2);pair=min(reshape(v(:,14),32,[]),[],2);
        cause=v((1:32)'+(which-1)*32,[1 15:18]);u=[repmat([h q levels(q)],32,1) (0:31)' sum(masks,2) low upper pair cause];
        front=[front;u];
        for k=0:5
            ix=find(u(:,6)==k);[v0,best]=max(low(ix));id=ix(best);
            summary=[summary;h q levels(q) k id-1 v0 max(upper(ix)) max(pair(ix)) cause(id,:)];
        end
    end
end
fj_csv(dest,'frontier',front,'cohort variant level target mask count lower upper pair_bound condition conflict cut source_slot block')
fj_csv(dest,'best',summary,'cohort variant level target count mask lower upper pair_bound condition conflict cut source_slot block')
fj_json(fullfile(dest,'quality.json'),struct('pilot',pilot,'error',err,'nearest',closest,'cases',nj,...
    'states',11,'subsets',2047,'masks',32,'digits',17))
fprintf('Closed balls. Maximum radial gap %.4g. Nearest normalized damage margin %.5g.\n',err,closest)
end
function z=read(p,k)
z=readmatrix(fullfile(p,string(k)+".csv"),'NumHeaderLines',1);
end
