function stats=fj_games_test(dest)
if ~isfolder(dest),mkdir(dest);end
rng0=rng;guard=onCleanup(@()rng(rng0));rng(8305,'twister')
v=[4 1;1 4;3 3;2.4 2.4];S=cell(size(v));
v=v*10;for j=1:numel(v),S{j}=[1 v(j)];end
Q=values(S);G=fj_support(S,1:4,Q);
assert(isequal(G.active,[1;2;3]) && isequal(G.strict,[1;2;3]))
a=fj_retain(S,Q,G.active,1:2);assert(abs(a.L-5/6)<1e-9 && abs(a.U-a.L)<1e-9)
b=fj_retain(S,Q,4,1:2);assert(abs(b.all(1,2)-25/24)<1e-9)
T=S(1:2,:);P={[1 3],[1 2];[1 1],[1 3]};
t=fj_transfer(T,P,[1 2],[1 2]);
assert(abs(t.L-2/3)<1e-9 && abs(t.U-2/3)<1e-9)
report=struct('retained',a,'dominated',b,'transfer',t);
fid=fopen(fullfile(dest,'hand.json'),'wt','n','UTF-8');fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));fclose(fid);
fprintf('Hand solutions%.12g %.12g %.12g\n',a.U,b.all(1,3),t.U)
T={[2,1];[1,12];[.5,192]};T=reshape(T,3,1);
G=fj_support(T,1:3,values(T));assert(isequal(G.strict,[1;2;3]))
a=fj_retain(T,values(T),G.active,[1 3]);assert(abs(a.L-2/3)<1e-9)
T=[T;T(1)];G=fj_support(T,1:4,values(T));assert(all(ismember([1 4],G.undecided)))
stats=zeros(8,10);
for trial=1:size(stats,1)
    n=5;r=3;
    if mod(trial,2)==0,n=7;end
    S=cell(n,r);P=S;
    for j=1:numel(S)
        f=9+randi(5);
        S{j}=[exp(.5*randn(f,1)),.5*randi(2,f,1)];
        P{j}=[exp(.5*randn(f,1)),.5*randi(2,f,1)];
    end
    [Y,YY]=exhaust(S,P);
    g=fj_support(S,1:n,values(S));h=fj_support(P,1:n,values(P));
    target=zeros(n,1);
    for j=1:n
        [~,l,~,u]=fj_game(Y(:,setdiff(1:n,j))./Y(:,j));
        assert(abs(l-u)<1e-7*max(u,1))
        d=g.decision{j};assert(d.L<=u+1e-7 && d.U>=l-1e-7)
        target(j)=u;
    end
    assert(all(ismember(find(target<=1+1e-10),g.active)) && all(target(g.strict)<1))
    a=fj_retain(S,values(S),g.active,1:2);b=1;
    for j=3:n,[~,l]=fj_game(Y(:,1:2)./Y(:,j));b=min(b,l);end
    assert(abs(a.L-b)<1e-7 && abs(a.U-b)<1e-7)
    t=fj_transfer(S,P,g.active,h.active);
    truth=inf;
    opt=optimoptions('linprog','Display','off','ConstraintTolerance',1e-9,'OptimalityTolerance',1e-9);
    for i=1:n
        for j=1:n
            y=Y(:,j);H=(YY-YY(:,i))./y;
            [~,c,flag]=linprog(Y(:,i)./y,H',zeros(n,1),ones(1,size(Y,1)),1,zeros(size(y)),[],opt);
            if flag==1,truth=min(truth,c);else,assert(flag==-2),end
        end
    end
    assert(abs(t.L-truth)<1e-7 && abs(t.U-truth)<1e-7)
    stats(trial,:)=[trial,n,r,numel(g.active),numel(h.active),a.L,b,t.L,t.U,truth];
    fprintf('Trial %d, support %d/%d, %.8g vs %.8g\n',trial,numel(g.active),n,t.L,truth)
end
writematrix(stats,fullfile(dest,'lp_checks.csv'))
end
function Q=values(S)
[n,r]=size(S);Q=zeros(n,10,r);[Y,~,~]=fj_seedrows(S);
for i=1:4
    u=Y((i-1)*r+(1:r),:)';
    if i>2,u=u/10^16.13;end
    Q(:,i,:)=u;
end
end
function [A,B]=exhaust(S,P)
[n,nr]=size(S);a=cell(nr,1);
for r=1:nr
    x=vertcat(S{:,r},P{:,r});z=unique(x(:,1).^2);
    W=zeros(numel(z),2*n);
    for j=1:n
        W(:,j)=fj_kernel(S{j,r},z);
        W(:,n+j)=fj_kernel(P{j,r},z);
    end
    a{r}=W;
end
U=vertcat(a{:});A=U(:,1:n);B=U(:,n+1:end);
end
