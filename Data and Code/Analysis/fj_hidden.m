function r=fj_hidden(out)
if ~isfolder(out),mkdir(out);end
v=(1:4)';x=v.^2;A=(v.^3).*min(x,x');scale=7560;
Y=[8*eye(4)-1;2*ones(1,4);zeros(1,4)];
N=round((scale*Y)/A);N=N-min(N,[],1)+1;
assert(all(N>0,'all') && isequal(N*A-N(6,:)*A,scale*Y))
n=max(sum(N,2));Q=zeros(6,10);book=cell(6,1);err=zeros(6,4);
for j=1:6
    series=zeros(2*n+1,1);p=repelem(v,N(j,:)');
    series(2:2:2*length(p))=p;
    [Q(j,:),u]=fj_range(series);book{j}=u;
    err(j,:)=accumarray(u(:,1),u(:,2),[4,1])'-N(j,:);
end
assert(all(err==0,'all') && isequal(N*A(:,1),Q(:,1)) && isequal(N*A(:,4),Q(:,2)))
Yt=zeros(6,4);for j=1:6,Yt(j,:)=fj_kernel(book{j},x);end
assert(isequal(Yt,N*A))
p=(1:5)';G=fj_support(book,p,reshape(Q,6,10,1));assert(isequal(G.strict,p))
R=fj_retain(book,reshape(Q,6,10,1),5,1:4);
R0=fj_retain(book,reshape(Q,6,10,1),6,1:4);
assert(R.U<1 && R.U-R.L<1e-8 && R0.all(1,2)>1 && size(R0.mix,1)==4)
t=(1:.025:30)';t=unique([t;20/3;(67+sqrt(13129))/10]);
weights=[4./(t+4),8*t./((t+4).*(t+9)),12*t.*(t+1)./((t+4).*(t+9).*(t+16)),t.*(t+1)./((t+9).*(t+16))];
H=(Yt*weights')';ref=((t+1).*x'./(t+x')).*(v'.^3)*N';
assert(max(abs(ref./H-1),[],'all')<1e-12 && max(abs(sum(weights,2)-1))<1e-12)
pitch=[20/3 (67+sqrt(13129))/10];h=t>pitch(1)+1e-9 & t<pitch(2)-1e-9;
gap=(H(:,5)-max(H(:,1:4),[],2))/scale;
assert(all(gap(h)>0) && all(gap(~h)<1e-10))
k=find(t==9,1);assert(gap(k)>0)
L1=(4-4^.75)/3;L4=(16^.75-9^.75)/7;assert(min(L1,L4)>3/8)
m=(-1:.01:9)';power=(N*exp(log(v(:))*reshape(m,1,[])))';pd=(max(power(:,1:4),[],2)-power(:,5))/scale;
assert(min(pd)>0)
z=unique([(.02:.01:5)'.^2;x]);knee=(N*((v.^3).*min(x,z')))';dk=(max(knee(:,1:4),[],2)-knee(:,5))./(scale*min(1,z));
assert(all(dk>0))
r=struct('scale',scale,'samples',2*n+1,'testCounts',N,'rangeMismatch',max(abs(err),[],'all'),...
  'w9',weights(k,:),'y9',H(k,:),'loss9',1-max(H(k,1:4))/H(k,5),...
  'lossEqual',1-max(mean(Yt(1:4,:),2))/mean(Yt(5,:)),'powerLower',8*min(L1,L4)-3,...
  'interval_t',pitch,'interval_k',sqrt(pitch),'retainedFraction',[R.L R.U],...
  'targetFloor',R0.all(1,2),'q0',R0.mix,'maxError',max(abs(ref./H-1),[],'all'));
tab([t sqrt(t) weights H gap],'smooth','t transition w1 w2 w3 w4 A B C D latent base normalizedGap')
tab([m power pd],'power','exponent A B C D latent base normalizedGap')
tab([sqrt(z) knee dk],'knee','knee A B C D latent base normalizedGap')
tab([(1:6)' N Yt Q(:,1:2)],'integer','id n1 n2 n3 n4 k1 k2 k3 k4 M3 M5')
tab(R.weights,'weights','target record z p targetOrdinate coefficient')
tab(R.mix,'mixture','target competitor q')
fid=fopen(fullfile(out,'proof.json'),'wt','n','UTF-8');fprintf(fid,'%s',jsonencode(r,'PrettyPrint',true));fclose(fid);
fprintf('Integer cycles verified. Smooth loss %.9g. All-law loss %.9g.\n',r.loss9,1-R.L)
    function tab(V,name,header)
        fj_csv(out,name,V,header)
    end
end
