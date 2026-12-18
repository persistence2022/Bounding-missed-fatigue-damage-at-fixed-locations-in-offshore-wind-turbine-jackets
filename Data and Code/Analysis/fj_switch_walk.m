function fj_switch_walk(c,selector)
if nargin<2, selector="";end
if selector=="test"
    z=fj_upper_lines([3 1;1 3;2 2;3 1;2 0;3 0;1 0;0 3]);
    assert(isequal(z,[0 .5 1;.5 1 2]))
    z=fj_upper_lines([2 2;1 1;1 2;2 2;2 1;1.1 1.4]);
    assert(isequal(z,[0 1 1]))
    z=fj_upper_lines([0 4;4 0;3 3]);assert(isequal(z,[0 .25 2;.25 .75 3;.75 1 1]))
    disp('Line envelope checks passed.');return
end
assert(selector==""||selector=="demo")
if selector=="demo"
    laws=1;grids=8;dest=fullfile(c.record,'walk','reduced');
else
    laws=1:3;grids=[8 16 32 64];dest=fullfile(c.out,'mapping','walk');
end
paths=["parameters.json" "inputs/environment.csv" "results/mapping/azimuth/256/weights.csv" ...
    "results/mapping/azimuth/256/segment/switch.csv" "results/studies/T_I/record_values.csv" ...
    "results/studies/T_D/record_values.csv" "results/studies/T_I/records.csv" ...
    "results/studies/T_D/records.csv" "fj_switch_walk.m" "fj_upper_lines.m" "fj_csv.m" "fj_codekey.m" "fj_exposure_inputs.m"];
[hash,context]=fj_codekey(c,paths);
get=@(k)readmatrix(fullfile(c.root,paths(k)),'NumHeaderLines',1);
env=get(2);W=get(3);R=get(4);assert(isequal(size(W),[198 6])&&all(R(:,1)==(1:3)'))
A=zeros(33,2);
for law=1:3
    for j=1:2
        x=W(W(:,1)==law&W(:,2)==18+34*(j-1),:);
        assert(isequal(x(:,3),(1:33)')&&isequal(x(:,4),ceil(x(:,3)/3)))
        assert(all(x(:,5)==0|x(:,5)==1)&&all(sum(reshape(x(:,5),3,11),1)==1))
        assert(max(abs(x(:,6)-c.year_blocks*env(x(:,4),5).*x(:,5)))<1e-9)
        if law==1,A(:,j)=x(:,6);else,assert(isequal(A(:,j),x(:,6)));end
    end
end
N=3840;L=zeros(N,2,2,3);
for m=1:2
    q=readtable(fullfile(c.root,paths(6+m)),'TextType','string');
    assert(isequal(q.slot,(1:33)')&&all(q.group==ceil(q.slot/3))&&all(q.realization==7+mod(q.slot-1,3)))
    assert(all(q.series=="aligned")&&max(abs(q.weight-env(q.group,5)*c.year_blocks/3))<1e-9)
    V=get(4+m);idx=sub2ind([N,33],V(:,1),V(:,2));assert(isequal(sort(idx),(1:N*33)'))
    for law=laws
        d=zeros(N,33);d(idx)=V(:,law+4);assert(all(isfinite(d)&d>=0,'all'))
        L(:,:,m,law)=d*A;
    end
end
F=[];E=[];S=[];T=[];ties=[];largest=0;
for law=laws
    for g=grids
        grid=(1:64/g:N)';P=L(grid,:,:,law);
        for m=1:2
            Y=P(:,:,m);J=fj_upper_lines(Y);
            for k=1:size(J,1)
                t=J(k,1:2);a=J(k,3);W1=[1-t;t];y=Y*W1;
                gap=(max(y)-y(a,:))./max(y);
                largest=max([largest gap]);
                S=[S;law g m k t grid(a) Y(a,:)];
                if k==size(J,1),continue,end
                b=J(k+1,3);q=[1-t(2);t(2)];D=P(:,:,2)*q;
                assert(all(D>0)&&abs(y(a,2)-y(b,2))<1e-10*y(a,2))
                v=find(abs(y(:,2)-y(a,2))<1e-11*y(a,2));
                [vmax,id]=max(D);
                ties=[ties;repmat([law g m k t(2)],numel(v),1) grid(v) 1-D(v)/vmax];
                E=[E;law g m k t(2) grid([a b])' ceil(grid([a b])'/64) ...
                    grid(id) y(a,2) vmax 1-D(a)/vmax 1-D(b)/vmax numel(v)];
            end
        end
        row=E(E(:,1)==law&E(:,2)==g&E(:,3)==1&E(:,8)~=E(:,9),:);
        cnt=size(row,1);
        dx=NaN;change=NaN;side=0;win=NaN;
        if cnt==1 && row(1,8)==18 && row(1,9)==52
            win=row(5);change=row(13)-row(14);
            dx=max([R(law,2)-win,win-R(law,3),0]);side=sign(win-R(law,3))*(dx>1e-8);
            dx=max(dx-1e-8,0);
        end
        F=[F;law g cnt win R(law,2:3) side dx change];
    end
    for m=1:2,T=[T;repmat([law m],N,1) (1:N)' L(:,:,m,law)];end
end
assert(largest<1e-10)
fj_csv(dest,'lines',T,'law map position at_0 at_1')
fj_csv(dest,'pieces',S,'law grid map piece left right position at_0 at_1')
fj_csv(dest,'events',E,'law grid map piece fraction before after from_section to_section D_position tie_value D_max loss_before loss_after n_close')
fj_csv(dest,'ties',ties,'law grid map piece fraction position loss')
fj_csv(dest,'separation',F,'law grid changes grid_switch arc_lower arc_upper side gap_lower loss_drop')
fj_json(fullfile(dest,'record.json'),struct('source',hash,'inputs',context,'max_undershoot',largest,'rows',size(S,1),'events',size(E,1)))
disp(F)
end
