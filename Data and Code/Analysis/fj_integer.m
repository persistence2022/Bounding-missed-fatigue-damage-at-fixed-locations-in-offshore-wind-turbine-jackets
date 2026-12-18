function fj_integer(c,mode)
if nargin<2,mode="";end
if mode=="test",fj_window_tests(c);return,end
demo=mode=="demo";assert(demo||mode=="")
[X,b,m,y,L,base]=fj_setting_inputs(c);f=b.f;
plans=[1 .5 357 0;2 1 356 357;3 1 356.6 0;4 .61 357 0;5 1.025 356.585 0;6 .44 356 0];
seq=[2 1 3];out=fullfile(base,'integer');
if demo,seq=2;plans=plans(2,:);out=fullfile(c.record,'reduced','integer');end
R0=fj_required_angles(c,b,X,m,out);
sites=[];E=[];T=[];C=[];S=[];guard=2e-9;
for j=1:size(plans,1)
    a=nonzeros(plans(j,3:4))';s=numel(a);ang=[a 309 318 327 183];
    sites=[sites;repmat(plans(j,1:2),s+4,1) (1:s+4)' [repmat(18,1,s) 52 52 52 46]' ang'];
end
fj_csv(out,'sites',sites,'plan radius_deg point section centre_deg')
for l=seq
    ix=reshape(8*(f{1}.ix{l}-1)+(1:8),[],1);
    H36=reshape(m(:,:,l,8:11),8192,33,4);
    L36=reshape(m(:,:,l,4:7),8192,33,4);
    A=reshape(permute(H36(ix,:,:),[1 3 2]),[],33);
    Y=peak(A,X);Z=peak(f{3}.hi{l},X);
    L58=reshape(f{3}.L(:,:,l,:),1024,33,4);H58=reshape(f{3}.U(:,:,l,:),1024,33,4);
    J=L(L(:,2)==l,:);
    for j=1:size(plans,1)
        clock0=tic;
        id=plans(j,1);w=plans(j,2);a=nonzeros(plans(j,3:4))';s=numel(a);
        G=zeros(s,size(X,2));
        for k=1:s,G(k,:)=lower_bound(L36,H36,X,a(k),w);end
        [u0,lambda,warm0,it,h]=fj_row_game(G,Y,ones(1,s)/s,.999020);
        u=u0;
        if s==2
            O=zeros(size(A,1),9);
            for r=1:size(A,1)
                [v0,q,v1,count,at]=fj_row_game(G,A(r,:)*X,lambda,.999020);
                O(r,:)=[id l ix(mod(r-1,numel(ix))+1) ceil(r/numel(ix)) v1 v0 count at-1 q(1)];
            end
            u=min(O(:,6));E=[E;O];
        end
        [d,iv]=min(lower_bound(L58,H58,X,183,w)./Z);
        [B,R]=fj_sector_game(X,f,y,l,J(:,8:11),J,G,[309 318 327],w,demo);
        v=min(B(:,10));low=min([u v d])-guard;
        g=R(R(:,3)==1024,:);nt=sum(g(:,9)<.999+guard);nr=sum(g(:,10)<.999+guard);
        nbox=sum(B(:,6)>0);
        S=[S;id l w 4+s u v d low lambda zeros(1,2-s) warm0 it h-1 iv-1 ...
            size(g,1) min(g(:,9)) min(g(:,10)) nt nr size(B,1) nbox u0 numel(unique(g(g(:,10)<.999003,1)))];
        C=[C;repmat([id l],size(B,1),1) B];
        T=[T;repmat([id l],size(R,1),1) R];
        fprintf('Plan %d law %d lower %.10f M36 %.10f M31 %.10f M58 %.10f initial / revised shortfall %d / %d half boxes %d in %.2f s.\n',...
            id,l,low,u,v,d,nt,nr,nbox,toc(clock0))
    end
end
names='plan law parent seed_corner grid arc corner half_1 half_2 half_3 initial attained solves vertex q1 q2 q3 q4 q5 unused';
fj_csv(out,'M36',E,'plan law arc corner initial attained solves vertex weight_356')
fj_csv(out,'proof',C,names)
fj_csv(out,'trace',T,names)
fj_csv(out,'summary',S,['plan law radius_deg points M36 M31 M58 floor mix_36a mix_36b initial_36 solves_36 vertex_36 vertex_58 '...
    'coarse_rows initial_31 coarse_31 initial_fails revised_fails rows split_rows single_mix_36 refined_parents'])
if ~demo
    score=zeros(size(plans,1),7);
    for j=1:size(plans,1)
        rows=S(S(:,1)==j,:);[~,o]=sort(rows(:,2));z=rows(o,8);
        score(j,:)=[j plans(j,2) rows(1,4) z' min(z)];
    end
    fj_csv(out,'retained',score,'plan radius_deg points air cp free lower')
    assert(all(score(:,end)>=.999))
    lo=R0(6,6);hi=R0(7,7);mid=(lo+hi)/2;
    integer=[floor(mid) ceil(mid)];
    cap=[356-lo;max(min(integer-lo,hi-integer));(hi-lo)/2];
    use=[6;4;5];floor0=score(use,2);
    assert(all(floor0<cap)&&all(score(use,3)==5))
    fj_csv(out,'critical',[(1:3)' use plans(use,3) floor0 cap cap-floor0 score(use,7)],...
        'policy plan M36_deg achieved_radius_deg excluded_from_deg bracket_width_deg retained')
end
end

function Q=peak(A,X)
Q=zeros(1,size(X,2));
for i=1:8192:numel(Q)
    j=i:min(i+8191,numel(Q));Q(j)=max(A*X(:,j),[],1);
end
end

function v=lower_bound(A,H,X,cen,w)
L=fj_interval(A,H,cen,w+1e-10);v=zeros(1,size(X,2));
for i=1:16384:numel(v)
    j=i:min(i+16383,numel(v));v(j)=min(L*X(:,j),[],1);
end
end
