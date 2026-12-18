function fj_thickness(c,selector)
if nargin<2,selector="";end
if selector=="test",example(c);return,end
assert(isscalar(selector)&&any(selector==["","demo"]))
pilot=selector=="demo";
if pilot
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');
    names="pilot";n=128;
else
    names=["T","R","W"];n=2048;
end
out=fullfile(c.out,'mapping','thickness');maps=["I","D"];top=[];full=[];
for q=1:numel(names)
    for m=1:2
        d=fj_cases(c,names(q)+"_"+maps(m));
        tab=read0(fullfile(c.out,'mapping',names(q),maps(m)),'annual');
        loc=read0(d.dest,'locations');a=min(loc(:,9));h=read0(fullfile(d.dest,'families'),'all_knees');
        V=read0(fullfile(d.dest,'families'),'contacts');
        assert(isequal(sort(unique(h(:,3))),sort(V(V(:,2)>1-1e-9,1))))
        assert(all(loc(h(:,3),9)==a) && a>1 && h(1,1)==0 && isinf(h(end,2)))
        assert(all(h(2:end,1)==h(1:end-1,2)) && size(h,1)<=2)
        for law=1:3
            knees=[10.^((c.low_range_intercept-reshape(c.intercepts(1:2),[],1))/2);0];
            K=knees(law);crit=sqrt(h(1,2));v=-1;
            if K<crit && K*a>crit,v=1-log(crit/K)/log(a);end
            [x,i]=max(tab(:,7+law));[y,j]=max(tab(:,10+law));
            assert(i==select(h,(K*a)^2) && j==select(h,K^2))
            assert((v>=0)==(i~=j))
            top=[top;q m law a h(1,3) h(end,3) crit K*a K v i j x y];
        end
        for u=0:1
            t=tab(:,(8:10)+3*u);
            full=[full;[repmat([q m u],size(h,1),1) h(:,3) t(h(:,3),:)]];
        end
    end
end
fj_csv(out,'path',top,'cohort path law min_gain near_zero near_infinity switch_MPa initial_MPa final_MPa exponent_cross initial_id final_id initial_peak final_peak')
fj_csv(out,'ends',full,'cohort path exponent position air cp free')
name=names(end)+"_I";[S,~,d]=fj_restore(c,name);r0=read0(d.dest,'locations');
b=read0(fullfile(c.out,'mapping',names(end),'I'),'annual');
U=read0(fullfile(d.dest,'continuous'),'sections');U=U(U(:,2)==1,:);
X=fj_field(c,d);nr=d.nr;g=d.g;sec=[18 52];a=min(r0(:,9));gain=r0(1:g:end,9);
if ~pilot
    ids=[1152 3321];assert(isequal(ceil(ids/g),sec))
    [M,O]=fj_kneeshare(S,ids,d.w,a,knees(1),10^c.intercepts(1),10^c.low_range_intercept);
    assert(max(abs(O([1 end],3:4)-b(ids,[8 11])'),[],'all')<1e-10)
    fj_csv(out,'slopes',M,'start stop u0 u1 cubic1 fifth1 cubic2 fifth2 initial_ratio final_ratio share1 share2 elasticity determinant')
    fj_csv(out,'knots',O,'exponent squared_scale M36 M31')
end
assert(all(gain(sec)==a) && mod(n,g)==0 && all(U(:,1)==(1:60)'))
weights=(0:8)'/8;summary=nan(numel(weights),12);summary(:,1:2)=[weights a.^(weights-1)];
points=cell(2,numel(weights));grids=[];other=~ismember(U(:,1),sec);
[rest,o]=max(U(:,4).*other);t0=tic;
for k=1:2
    j=sec(k);idx=(j-1)*g+(1:g);coarse=1:n/g:n;
    extra=setdiff(1:n,coarse);Z=cell(n,nr);Z(coarse,:)=S(idx,:);
    for r=1:nr
        [~,tmp]=fj_direct(X{r},n,(j-1)*n+extra);Z(extra,r)=tmp;
    end
    for l=1:numel(weights)
        s=summary(l,2);Y=Z;
        for p=1:numel(Y)
            if ~isempty(Y{p}),Y{p}(:,1)=s*Y{p}(:,1);end
        end
        [z,t]=fj_sector(Y,d.w);z=z(:,1);t=t(:,1);samp=t(coarse);
        [lo,f]=max(t);hi=max(z);
        [low,co]=max(samp);summary(l,(3:6)+4*(k-1))=[low lo hi (f-1)*360/n];
        if l==1 || l==numel(weights)
            col=8+3*(l>1);
            assert(max(abs(samp./b(idx,col)-1))<1e-8)
        end
        points{k,l}=[repmat([j weights(l)],n,1) (0:n-1)'*360/n t z];
        grids=[grids;j weights(l) low (co-1)*360/g lo hi (f-1)*360/n sum(z>=lo)];
        fprintf('%s end %d exponent %.3f, %.8g to %.8g, elapsed %.1f s\n',name,j,weights(l),lo,hi,toc(t0))
    end
end
summary(:,11:12)=[summary(:,8)-summary(:,5) summary(:,9)-summary(:,4)];
test=max(summary(1,[4 8]))/summary(1,2)^3;
fj_csv(out,'residual',[o rest test rest/test rest<test],'section full_upper scaled_lower ratio excluded')
fj_csv(out,'profiles',summary,'exponent scale M36_base M36_low M36_high M36_deg M31_base M31_low M31_high M31_deg diff_low diff_high')
fj_csv(out,'stations',grids,'section exponent base base_angle lower upper angle arcs')
fj_csv(out,'arcs',vertcat(points{:}),'section exponent left_deg lower upper')
end
function p=select(h,z)
p=h(find(h(:,1)<=z,1,'last'),3);
end
function x=read0(p,k)
x=readmatrix(fullfile(p,string(k)+".csv"),'NumHeaderLines',1);
end
function example(c)
a=1.2;K=1.05;z=10/8;lambda=1-log(sqrt(z)/K)/log(a);points=[0 lambda 1];q=[];
for x=points
    s=a^(x-1);p=10*min(s^5,K^2*s^3);y=min((2*s)^5,K^2*(2*s)^3);
    assert(abs(p-s^5*fj_kernel([1 10],(K/s)^2))<1e-12)
    assert(abs(y-s^5*fj_kernel([2 1],(K/s)^2))<1e-12)
    q=[q;x s p y];
end
assert(q(1,3)<q(1,4) && abs(q(2,3)-q(2,4))<1e-12 && q(3,3)>q(3,4))
fj_csv(fullfile(c.record,'analytic','thickness'),'example',q,'exponent scale ten_short one_long')
[M,O]=fj_kneeshare({[2 1];[1 10]},[1;2],1,a,K,1/K^2,1);
assert(size(M,1)==1 && M(1,14)>0 && M(9)<1 && M(10)>1 && abs(M(13)-2)<1e-10)
assert(all(abs(O([1 end],3:4)-q([1 end],[4 3]))<1e-12,'all'))
fprintf('Analytic thickness crossover %.9f verified.\n',lambda)
end
