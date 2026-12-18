function fj_reference_tests(c,selector)
if nargin<2,selector="";end
if selector=="test"
    r=errors([3;2;1;1],[6;2;1;1]);assert(r(3)==1 && abs(r(12)-1/3)<1e-12)
    r=errors([3;-2;1;1],[2;-3;1;1]);assert(r(3)==0 && r(4)==1 && abs(r(5)-1/3)<1e-12)
    r=errors([1;-2;3;-4],[2;-4;6;-8]);assert(r(3)==1 && r(4)==1 && r(7)==1 && r(12)==0)
    fprintf('Static sign, scale and changed-choice tests passed.\n');return
end
root=fullfile(c.data,'reference_tests');out=fullfile(c.out,'reference_tests');
T=readtable(fullfile(root,'benchmark','directional.csv'),'TextType','string','VariableNamingRule','preserve');
U=readtable(fullfile(root,'ipb','readings.csv'),'TextType','string','VariableNamingRule','preserve');
G=readtable(fullfile(root,'ipb','gauge_reference.csv'),'TextType','string','VariableNamingRule','preserve');
types=["chord_end","chord_centre","branch_end","branch_centre"];
r=zeros(3,4);assert(height(G)==24 && height(T)==76 && height(U)==200)
assert(all(abs(G.plus_MPa-G.minus_MPa-2*G.antisym_MPa)<1e-12))
for j=1:3
    for k=1:4
        z=G.antisym_MPa(G.specimen==j & G.side==types(k));assert(numel(z)==2);
        r(j,k)=mean(z);
    end
end
W=[r;mean(r,1);(sum(r,1)-r)/2];[v,i]=max(abs(W),[],2);
s=sort(abs(W),2,'descend');gap=(v-s(:,2))./(v+s(:,2));
fj_csv(out,'replicates',[(1:7)' W i v gap],'condition CE CC BE BC position peak margin')
A=[];B=[];C=[];meta=strings(0,1);id=0;
for group=1:3
    if group==1,tags=unique(T.tag,'stable');else,tags=unique(U.tag,'stable');end
    assert(numel(tags)==19+6*(group>1))
    for h=reshape(tags,1,[])
        id=id+1;meta(id,1)=h;
        if group==1
            u=sortrows(T(T.tag==h,:),'angle_deg');assert(isequal(u.angle_deg,[0;22.5;45;90]))
            y=u.SNCF_mean;w=u.SNCF_sd;x=u.calculated_SNCF;n=u.specimens;ng=u.locations;
        else
            u=U(U.tag==h & U.order==group-1,:);
            [ok,ix]=ismember(types,u.side);assert(all(ok));u=u(ix,:);
            y=mean(r,1)';w=std(r,0,1)';n=3*ones(4,1);ng=2*n;
            assert(norm(y-u.antisym_mean)<1e-10 && norm(w-u.antisym_sd_specimens)<1e-10)
            assert(max(abs(u.plus_MPa+u.minus_MPa))<1e-10)
            x=u.plus_MPa;
        end
        b=errors(y,x);A=[A;id group b];
        B=[B;repmat([id group],4,1) (1:4)' n ng y w x x./y x*b(9) x*b(11)];
        if group>1
            for j=1:7,C=[C;id group j errors(W(j,:)',x)];end
        end
    end
end
fields="position selected same all_signs loss max_raw peak_bias mean_raw peak_scale max_aligned best_scale min_max margin_ref margin_prediction";
fj_csv(out,'models',table((1:id)',A(:,2),meta,'VariableNames',{'model','group','tag'}))
fj_csv(out,'estimates',A,"model group "+fields)
fj_csv(out,'profiles',B,'model group site specimens readings measured sd prediction ratio aligned matched')
fj_csv(out,'cases',C,"model group condition "+fields)
fprintf('Static conditions %d. Location matched %d, all signs matched %d. Best and worst residuals %.5g %.5g.\n',id,sum(A(:,5)),sum(A(:,6)),min(A(:,14)),max(A(:,14)))
end
function b=errors(y,x)
assert(length(y)==4 && all(x~=0 & y~=0))
u=abs(x);v=abs(y);[p,i]=max(v);[q,j]=max(u);r=u./v;
s=p/q;h=2/(max(r)+min(r));w=(max(r)-min(r))/(max(r)+min(r));
ax=sort(u,'descend');ay=sort(v,'descend');
a=(p-ay(2))/(p+ay(2));d=(q-ax(2))/(q+ax(2));
assert(abs(max(abs(r*h-1))-w)<1e-12)
b=[i j v(j)==p all(sign(x)==sign(y)) 1-v(j)/p max(abs(r-1)) q/p-1 mean(abs(r-1)) s max(abs(r*s-1)) h w a d];
end
