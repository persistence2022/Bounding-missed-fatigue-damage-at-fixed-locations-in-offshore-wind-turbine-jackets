function fj_projection(c,selector)
if nargin<2,selector="";end
if selector=="test",unit(c);return,end
seq=["R","W","T"];
if selector=="demo",c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');seq="pilot";
elseif selector~="",seq=selector;end
M=fj_section(c.data);src=["fj_projection.m","fj_projection_one.m","fj_mapcount.m"];code=fj_codekey(c,src);
root=fullfile(c.cache,'projection');if ~isfolder(root),mkdir(root);end
for tag=seq
    start=tic;d=fj_cases(c,tag+"_D");g=d.g;N=g*60;out=fullfile(c.out,'projection',tag);m=d.nr;
    key0=fj_key(c,d);w=d.w;
    p0=fullfile(c.out,'mapping',tag);f=readmatrix(fullfile(p0,'D','record_values.csv'),'NumHeaderLines',1);
    assert(size(f,1)==m*N && size(f,2)==14)
    A=reshape(f(:,[3:5,12:14]),N,m,3,2);A=permute(A,[1 3 4 2]);clear f
    T=readmatrix(fullfile(p0,'I','annual.csv'),'NumHeaderLines',1);I=reshape(T(:,[2:4 11:13]),N,3,2);
    e=cell(m,1);z=e;k=e;v=e;tim=zeros(m,3);metrics=zeros(N,3,2,m);
    for r=1:m
        clock0=tic;key=fj_hash(code+"|"+key0.counts(r),"text");p=fullfile(root,key);ok=false;
        if isfile(p+".json") && isfile(p+".mat")
            u=jsondecode(fileread(p+".json"));
            if string(u.sha)==fj_hash(p+".mat")
                x=load(p+".mat");assert(x.id==key);Y=x.Y;E=x.E;Z=x.Z;K=x.K;ok=true;
            end
        end
        if ~ok
            wave=fj_binary(d.files(r),M,d.short);
            [Y,E,Z,K]=fj_projection_one(wave.X,wave.I,M,g,A(:,:,:,r));clear wave
            id=key;save(p+".mat",'Y','E','Z','K','id','-v7')
            fj_json(p+".json",struct('code',code,'input',key0.counts(r),'sha',fj_hash(p+".mat"),'time',toc(clock0)))
        end
        metrics(:,:,:,r)=Y;
        e{r}=[repmat([r w(r)],2,1),E];
        z{r}=[repmat([r w(r)],120,1),Z];
        k{r}=[repmat(r,2,1) K];
        v{r}=[repmat(r,N,1) (1:N)' reshape(Y,N,6)];
        tim(r,:)=[r ok toc(clock0)];
        fprintf('Static space %s %02d/%d. Reused %d, %.2f s.\n',tag,r,m,ok,tim(r,3))
    end
    E=vertcat(e{:});Z=vertcat(z{:});
    fj_csv(out,'records',d.jobs)
    fj_csv(out,'energy',E,'slot weight mode D I fit initial outside inside irreducible_share relative_initial relative_minimum closure orthogonal reconstruction rank condition')
    fj_csv(out,'parts',Z,'slot weight mode section D I fit initial outside inside product relative_initial relative_fit outside_share')
    fj_csv(out,'resultants',vertcat(k{:}),'slot mode mean_check sd_Fx sd_Fy sd_Fz sd_Mx sd_My sd_Mz given_Fx given_Fy given_Fz given_Mx given_My given_Mz diff_Fx diff_Fy diff_Fz diff_Mx diff_My diff_Mz')
    fj_csv(out,'record_values',vertcat(v{:}),'slot position bare_air bare_cp bare_free full_air full_cp full_free')
    fj_csv(out,'runtime',tim,'slot reused elapsed_s')
    aw=reshape(w,1,1,1,[]);D=sum(A.*aw,4);P=sum(metrics.*aw,4);
    fj_csv(out,'annual',[(1:N)' reshape(P,N,6)],'position bare_air bare_cp bare_free full_air full_cp full_free')
    mix=[];parts=[];checks=[];den=sum(w);
    for mode=1:2
        h=E(E(:,3)==mode,:);tot=(w'/den)*h(:,4:9);
        mix=[mix;mode tot tot(5)/tot(4) sqrt(tot(4)/tot(1)) sqrt(tot(5)/tot(1))];
        for j=1:60
            u=Z(Z(:,3)==mode&Z(:,4)==j,:);sum0=(w'/den)*u(:,5:11);
            parts=[parts;mode j sum0 sqrt(sum0(4)/sum0(1)) sqrt(sum0(5)/sum0(1)) sum0(5)/(60*tot(5))];
        end
        [s1,g1]=fj_metrics(D(:,:,mode),I(:,:,mode),g);[s2,g2]=fj_metrics(D(:,:,mode),P(:,:,mode),g);
        checks=[checks;repmat(mode,3,1) (1:3)' s1 g1 s2 g2];
        assert(abs(sum(parts(parts(:,1)==mode,12))-1)<1e-10);
    end
    fj_csv(out,'global',mix,'mode D I fit initial outside inside irreducible_share relative_initial relative_minimum')
    fj_csv(out,'sections',parts,'mode section D I fit initial outside inside product relative_initial relative_fit outside_share')
    h=["reference_position","selected_position","reference","selected","ratio","at_selected","selected_at_reference","best_on_selected_end","loss","end_loss","angle_loss","same_end","same_position","tie_covered","runner","gap","runner_end","end_gap"];
    fj_csv(out,'comparison',checks,"mode law "+strjoin(["given_"+h "fit_"+h]," "))
    fj_json(fullfile(out,'metadata.json'),struct('code',code,'grid',g,'records',m,'input',key0.counts,'elapsed',toc(start)))
end
end
function unit(c)
M=fj_section(c.data);h=reshape(permute(M.He,[1 3 2]),[],6);
w=repmat([1 sqrt(.5) sqrt(.5)],1,60);H=h.*w';
N=diag([1e6 1e6 1e6 1e8 1e8 1e8]);
[Q,~]=qr(H*N,0);v=sin(1:180);v=v-(v*Q)*Q';
J=reshape(cos((1:120)*.33),20,6)*N;
P=reshape(sin((1:120)*1.7),20,6)*N;
e=cos((1:20)'*.7)*v./w;
Y=P*h'+e;
X=reshape(Y,20,3,60);
a=reshape((M.tab(:,8:10).*M.dim(:,5))',1,[]);
D=fj_direct(X,8);s=fj_direct(reshape(Y./a,20,3,60),8);
[V,E]=fj_projection_one(X,J,M,8,cat(3,s(:,3:5),D(:,3:5)));
p=fj_direct(reshape(P*h',20,3,60),8);
assert(max(abs(V(:,:,2)./p(:,3:5)-1),[],'all')<1e-8)
actual=mean(((e-mean(e)).*w).^2,'all')*3;
assert(abs(actual/E(2,6)-1)<1e-8)
fprintf('Orthogonal load fixture. Explicit out-of-space energy %.9g.\n',actual)
end
