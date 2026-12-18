function fj_local_summary(c,book,J,out,demo)
ord=["A","B","C"];face=["both","brace","host"];n=height(J);
idx=cell(3,2,3);
for b=1:3
    for z=1:2
        for s=1:3
            idx{b,z,s}=find(J.construction==ord(b)&(z==1|J.wall==1)&(s==1|J.face==face(s)));
            assert(~isempty(idx{b,z,s}))
        end
    end
end
prof="sequence guard side law ";
dep="count position maximum angle_deg host parent mid_mm wall_mm runner relative_gap nearest_closed_deg";
pair="count selected position selected_peak peak peak_ratio at_selected selected_at_reference loss change";
allstats=struct();
for tag=string(fieldnames(book))'
    d=book.(tag);if tag=="N",continue,end
    v=d.variant;K=length(v);dest=fullfile(out,tag);
    Y=reshape(reshape(d.D,[],length(d.w))*d.w,n,3,K);
    allstats.(tag)=Y;
    assert(all(isfinite(Y)&Y>0,'all'))
    fj_csv(dest,'fixed',[(1:n)' reshape(Y,n,[])],"position "+strjoin(reshape(["air_v";"cp_v";"free_v"]+v,1,[])," "))
    mx=[];grid=[];compare=[];mesh=[];shape=[];
    for b=1:3
        for z=1:2
            for s=1:3
                id=idx{b,z,s};
                for e=1:3
                    key=[b z s e];
                    for j=1:K
                        u=Y(:,e,j);[p,i]=max(u(id));i=id(i);
                        [u2,k]=max(u(setdiff(id,i)));q=setdiff(id,i);k=q(k);
                        other=id(J.face(id)==J.face(i)&J.parent(id)==J.parent(i));
                        bad=setdiff((1:1024)',J.point(other));dist=abs(bad-J.point(i));gap=NaN;
                        if ~isempty(bad),gap=min(min(dist,1024-dist))*360/1024;end
                        mx=[mx;key v(j) numel(id) i p J.theta_deg(i) J.face(i)=="host" J.parent(i) ...
                            1000*J.mid_lo(i) 1000*J.wall_lo(i) k 1-u2/p gap];
                        if ~ismember(v(j),[7 8]),continue,end
                        for g=2.^(3:10)
                            hs=id(mod(J.point(id)-1,1024/g)==0);a1=NaN;val=NaN;
                            if ~isempty(hs),[val,it]=max(u(hs));a1=hs(it);end
                            grid=[grid;key v(j) g length(hs) a1 val i p 1-val/p];
                        end
                    end
                    js=[find(v==7) find(v==8)];
                    tests=[js;fliplr(js)];
                    if K==10,tests=[tests;9 8;10 8;2 8;4 8;6 8;1 7;3 7;5 7];end
                    for j=1:size(tests,1)
                        a=tests(j,1);k=tests(j,2);
                        compare=[compare;key v(a) v(k) delta(Y(:,e,a),Y(:,e,k),id)];
                    end
                    if K==10
                        for u=1:2
                            y=reshape(Y(:,e,u:2:8),n,4);
                            [val,at]=max(y(id,:),[],1);loc=id(at);
                            fix=y(loc(end),:);d1=diff(fix);
                            mesh=[mesh;key u length(id) loc(:)' val fix val(1:3)./val(2:4)-1 ...
                                fix(1:3)./fix(2:4)-1 all(d1<=0)||all(d1>=0) abs(d1(3))<=abs(d1(2))];
                            for m=1:3
                                a=y(id,m);y1=y(id,m+1);
                                shape=[shape;key u m norm(a-y1)/norm(y1) max(abs(a-y1))/max(y1) ...
                                    max(abs(a./y1-1)) median(abs(a./y1-1))];
                            end
                        end
                    end
                end
            end
        end
    end
    fj_csv(dest,'maxima',mx,prof+"variant "+dep)
    fj_csv(dest,'coverage',grid,prof+"variant grid count retained_position retained position peak loss")
    fj_csv(dest,'selection',compare,prof+"select_variant reference_variant "+pair)
    if K==10
        fj_csv(dest,'mesh',mesh,prof+"path count point1 point2 point3 point4 peak1 peak2 peak3 peak4 fixed1 fixed2 fixed3 fixed4 change1 change2 change3 fixed_change1 fixed_change2 fixed_change3 monotone smaller_final_step")
        fj_csv(dest,'field',shape,prof+"path step relative_L2 relative_Linf max_pointwise median_pointwise")
    end
end
if demo,return,end
r=allstats.R;w=allstats.W;heading=[];reassign=[];
for b=1:3
    for z=1:2
        for s=1:3
            id=idx{b,z,s};
            for e=1:3
                for k=1:2
                    key=[b z s e k];u=r(:,e,k);v=w(:,e,k);
                    heading=[heading;key 1 delta(u,v,id);key 2 delta(v,u,id)];
                    y=allstats.T(:,e,k+6);
                    tx=idx{b,1,s};wx=idx{b,2,s};
                    if z==1
                        [p,i]=max(y(tx));i=tx(i);[q,j]=max(y(wx));j=wx(j);
                        reassign=[reassign;key([1 3 4 5]) i j p q 1-q/p J.wall(i)];
                    end
                end
            end
        end
    end
end
fj_csv(out,'heading',heading,prof+"path direction "+pair)
fj_csv(out,'guard',reassign,'sequence side law path full_position wall_position full_peak wall_peak loss admissible')
[P,V]=fj_replacements(book.T.jobs,book.N.jobs);
fj_csv(out,'contrasts',V)
stats=[];
for j=1:size(P,1)
    i=P(j,3);base=P(j,4);alt=P(j,5);wt=P(j,6);
    for k=1:2
        for e=1:3
            old=book.T.D(:,e,k+6,i);a=old;
            if base>0,a=book.N.D(:,e,k,base);end
            y=book.N.D(:,e,k,alt);
            rem=allstats.T(:,e,k+6)-wt*old;
            for b=1:3
                for z=1:2
                    id=idx{b,z,1};key=[b z e k P(j,:)];
                    stats=[stats;key 1 delta(y,a,id);key 2 delta(rem+wt*y,rem+wt*a,id)];
                end
            end
        end
    end
end
fj_csv(out,'resolution',stats,"sequence guard law path group contrast primary_slot base_N alternative_N weight scope "+pair)
t=book.T;d=fj_cases(c,'T_D');assert(isequal(t.jobs,d.jobs))
B=c.draws;W=fj_draws(d,B,c.bootstrap_seed);stat=[];rates=[];trim=[];
for b=1:3
    for z=1:2
        id=idx{b,z,1};
        for e=1:3
            A=reshape(t.D(id,e,8,:),length(id),[]);C=reshape(t.D(id,e,7,:),length(id),[]);
            [~,i]=max(A*d.w);[~,j]=max(C*d.w);
            keep=any(A>=A(i,:),2)|any(C>=C(j,:),2);
            trim=[trim;b z e length(id) nnz(keep)];
            [h,~]=split0(A(keep,:),C(keep,:),[d.w W],id(keep),c.batch_size);
            x=h(2:end,:);noms=h(1,:);
            for f=3:9
                stat=[stat;b z e f noms(f) prctile(x(:,f),[2.5 50 97.5]) B];
            end
            for l=unique([x(:,1);x(:,2)])'
                rates=[rates;b z e l sum(x(:,1)==l) sum(x(:,2)==l) mean(x(:,1)==l) mean(x(:,2)==l)];
            end
        end
    end
end
fj_csv(out,'bootstrap',stat,'sequence guard law metric estimate q025 q50 q975 draws')
fj_csv(out,'counts_draws',trim,'sequence guard law count retained_union')
fj_csv(out,'selection_rates',rates,'sequence guard law position count_D count_I rate_D rate_I')
fj_csv(out,'bootstrap_variables',table((1:9)',split("position_D position_I peak_D peak_I D_to_I D_at_I I_at_D loss_D loss_I"),'VariableNames',{'metric','name'}))
end
function y=delta(a,b,ix)
[u,i]=max(a(ix));[v,j]=max(b(ix));i=ix(i);j=ix(j);
y=[numel(ix) i j u v u/v b(i) a(j) 1-b(i)/v double(i~=j||abs(u/v-1)>.05)];
end
function [h,w]=split0(A,C,W,id,batch)
n=size(W,2);w=length(id);h=zeros(n,9);
for r=1:batch:n
    ix=r:min(r+batch-1,n);Y=A*W(:,ix);Z=C*W(:,ix);
    [u,i]=max(Y,[],1);[v,j]=max(Z,[],1);
    off=(0:numel(ix)-1)*w;u1=Y(j+off);v1=Z(i+off);
    h(ix,:)=[reshape(id(i),[],1) reshape(id(j),[],1) [u;v;u./v;u1;v1;1-u1./u;1-v1./v]'];
end
end
