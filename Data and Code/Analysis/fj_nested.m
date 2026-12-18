function fj_nested(c,selector)
if nargin<2,selector="";end
if selector=="test"
    D.v=[4 4];D.u=[4 4];
    [k,z]=compare([.51 .9],[3 3],[2 4],[4 4],[1 2],D,2e-9,4);
    assert(k==1&&z(1)>0&&z(3)>.5)
    [k,z]=compare([.51 .9],[3 3],[2 4],[1 2],[4 4],D,2e-9,4);
    assert(k==-1&&z(4)<-.5)
    s=overlap([0 .2 1],[0 .7 1]);assert(isequal(s,[0 .2;.2 .7;.7 1]))
    disp('Pitch, interval overlay and signed loss tests passed.');return
end
demo=selector=="demo";assert(demo||selector=="")
if demo
    laws=1;grids=32;dest=fullfile(c.record,'nested','reduced');splits=4;
else
    laws=1:3;grids=[8 16 32];dest=fullfile(c.out,'mapping','nested');splits=16;
end
a="results/mapping/";q="results/readings/profiles/D46/";
files=[a+"transfer/pieces.csv" a+"transfer/origins.csv" a+"azimuth/256/weights.csv" ...
    a+"azimuth/256/arcs.csv" q+"grid_1024.csv" q+"records.csv" a+"transfer/record.json" ...
    "fj_nested.m" "fj_csv.m" "fj_codekey.m" "fj_json.m" "fj_commonarc.m"];
[key,context]=fj_codekey(c,files);get=@(j)readmatrix(fullfile(c.root,files(j)),'NumHeaderLines',1);
P=get(1);O=get(2);W=get(3);K=get(4);X=get(5);n=1024;
prior=jsondecode(fileread(fullfile(c.root,files(7))));
assert(prior.origins==180&&prior.controls<1e-8&&height(O)==prior.origins)
assert(prior.outputs.pieces==context.sha256(1)&&prior.outputs.origins==context.sha256(2))
for j=3:6
    u=find(string(prior.inputs.paths)==files(j));assert(isscalar(u))
    assert(string(prior.inputs.sha256(u))==context.sha256(j))
end
assert(all(O(:,11)>1e-8)&&isequal(X(:,1),repelem((1:33)',n))&&isequal(X(:,2),repmat((0:n-1)'*360/n,33,1)))
V=reshape(X(:,3:end),n,33,3,11);pad=2e-9;F=[];S=[];T=[];G=[];E=[];
for law=laws
    u=K(K(:,1)==2&K(:,2)==law&K(:,8)==1,4);assert(isequal(unique(u),46))
    w=reshape(W(W(:,1)==law,6),33,2);
    D.v=V(:,:,law,1)*w;D.u=reshape(permute(V(:,:,law,8:11),[1 4 2 3]),4*n,33)*w;
    for g=grids
        row0=size(S,1)+1;
        for ph=0:256/g-1
            ph2=mod(ph,128/g);a=take(P,law,g,ph);b=take(P,law,2*g,ph2);
            assert(all(ismember(ph:256/g:255,ph2:128/g:255)))
            J=overlap([a(:,6);1],[b(:,6);1]);
            begin=size(F,1)+1;tag=[law g ph ph2];
            for j=1:size(J,1)
                t=J(j,:);mid=mean(t);u=a(a(:,6)<mid&a(:,7)>mid,:);v=b(b(:,6)<mid&b(:,7)>mid,:);
                assert(size(u,1)==1&&size(v,1)==1)
                if u(8)==v(8)
                    assert(isequal(u(11:14),v(11:14)));k=0;z=zeros(1,6);
                else
                    [k,z]=compare(t,u(11:12),v(11:12),u(13:14),v(13:14),D,pad,splits);
                end
                F=[F;tag j t u(8) v(8) u(9) v(9) u(10) v(10) k z];
            end
            f=F(begin:end,:);len=f(:,7)-f(:,6);assert(abs(sum(len)-1)<1e-12)
            change=f(:,10)~=f(:,11);
            S=[S;tag size(f,1) nnz(change) sum(len(f(:,14)==1)) sum(len(f(:,14)==-1)) ...
                sum(len(f(:,14)==0)) sum(len(change)) min(f(:,17)) max(f(:,18))];
            for t=reshape([J(:,1);1],1,[])
                A=a(a(:,6)<=t & a(:,7)>=t,:);B=b(b(:,6)<=t & b(:,7)>=t,:);
                w0=[1-t;t];d0=max(D.v*w0);d1=max(D.u*w0);
                assert(d0>0&&d1>=d0)
                assert(range(A(:,11:12)*w0)<1e-10&&range(B(:,11:12)*w0)<1e-10)
                for ia=1:height(A)
                    for ib=1:height(B)
                        vi=A(ia,11:12)*w0;vj=B(ib,11:12)*w0;assert(vi/vj<1+1e-10)
                        z=(A(ia,13:14)-B(ib,13:14))*w0;
                        p=z./[d0 d1];lo=min(p)-pad;hi=max(p)+pad;
                        if A(ia,8)==B(ib,8),lo=0;hi=0;end
                        T=[T;tag t height(A) height(B) A(ia,8) B(ib,8) max(0,1-vi/vj) lo hi];
                    end
                end
            end
        end
        s=S(row0:end,:);z=s(:,7)>0;y=s(:,8)>0;N=size(s,1);assert(N==256/g)
        G=[G;law g N sum(s(:,5)) nnz(z) nnz(y) nnz(z&y) nnz(~z&~y) nnz(s(:,10)>0) ...
            mean(s(:,7:10),1) min(s(:,11)) max(s(:,12))];
        f=F(F(:,1)==law&F(:,2)==g,:);groups=unique(f(:,[10 11 14]),'rows');
        for j=1:size(groups,1)
            h=f(all(f(:,[10 11 14])==groups(j,:),2),:);
            E=[E;law g groups(j,:) size(h,1) numel(unique(h(:,3))) sum(h(:,7)-h(:,6))/N ...
                min(h(:,15)) max(h(:,16)) min(h(:,17)) max(h(:,18))];
        end
    end
end
fj_csv(dest,'pieces',F,['law grid offset fine_offset part left right coarse_id fine_id end_before end_after ' ...
    'theta_before theta_after sign static_lo static_hi change_lo change_hi static_mid proof_margin'])
fj_csv(dest,'pairs',S,['law grid offset fine_offset parts end_changes length_worse length_better ' ...
    'length_same length_changed_end change_lo change_hi'])
fj_csv(dest,'knots',T,'law grid offset fine_offset fraction count_before count_after coarse_id fine_id static_gain change_lo change_hi')
fj_csv(dest,'summary',G,['law grid pairs parts any_worse any_better both neither changed_end mean_worse ' ...
    'mean_better mean_same mean_changed_end change_lo change_hi'])
fj_csv(dest,'transitions',E,['law grid end_before end_after sign parts pairs mean_length static_lo static_hi change_lo change_hi'])
fj_json(fullfile(dest,'record.json'),struct('key',key,'inputs',context,'padding',pad,'splits',splits,...
    'pairs',size(S,1),'pieces',size(F,1),'knot_pairs',size(T,1)))
disp(G(:,1:9))
end

function a=take(p,k,n,r)
a=p(p(:,1)==k&p(:,2)==n&p(:,3)==r,:);
assert(a(1,6)==0&&a(end,7)==1&&isequal(a(2:end,6),a(1:end-1,7)))
assert(all(mod(a(:,8)-1,256/n)==r)&&all(ceil(a(:,8)/256)==a(:,9)))
end

function j=overlap(a,b)
s=unique([a(:);b(:)]);j=[s(1:end-1) s(2:end)];
assert(all(j(:,2)-j(:,1)>1e-10)&&s(1)==0&&s(end)==1)
end

function [k,z]=compare(t,a,b,F,G,D,pad,n)
X=[1-t;t];r=1-(a*X)./(b*X);m=mean(X,2);g=1-(a*m)/(b*m);
assert(g>pad&&min(r)>=-pad)
s=linspace(t(1),t(2),n+1);X=[1-s;s];
u=max(D.u*X,[],1);w=D.v*X;
hi=max(u(1:n),u(2:end));lo=max(min(w(:,1:n),w(:,2:end)),[],1);
assert(all(hi>=lo & lo>0))
v=(F-G)*X;
bounds=[v(1:n)./lo;v(2:end)./lo;v(1:n)./hi;v(2:end)./hi];
lb=min(bounds,[],'all')-pad;ub=max(bounds,[],'all')+pad;
k=double(lb>0)-double(ub<0);assert(k~=0)
z=[max(0,min(r)-pad) max(r)+pad lb ub g max(lb,-ub)];
end
