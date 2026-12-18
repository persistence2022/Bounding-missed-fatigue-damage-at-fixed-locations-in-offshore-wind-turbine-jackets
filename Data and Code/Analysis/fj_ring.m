function fj_ring(c)
out=fullfile(c.out,'theory','ring');A=readmatrix(fullfile(c.data,'ring_pulses.csv'),'NumHeaderLines',1);
B=A(:,1:3);n=A(:,4);assert(all(B(:,1)+1e-13>=hypot(B(:,2),B(:,3))) && all(n==fix(n)))
m=2*sum(n)+1;X=zeros(m,3);X(2:2:end,:)=repelem(B,n,1);
assert(m==68975)
angles=(-720:720)'/4;R=B*[ones(1,length(angles));cosd(angles)';sind(angles)'];
assert(min(R,[],'all')>=-1e-12);R=max(R,0);
v3=(n'*R.^3)';v5=(n'*R.^5)';bil=(n'*(R.^3.*min(1,R.^2)))';u=(n'*(R.^5./(1+R.^2)))';
in=cosd(angles)>=.8;
assert(max(u(~in))<.9305*u(angles==0))
fj_csv(out,'profiles',[angles v3 v5 bil u double(in)],'angle_deg M3 M5 sharp smooth inner')
fj_csv(out,'histories',[(0:m-1)' X],'step axial cosine sine')
angles2=(0:63)'*360/64;V=[ones(1,64);cosd(angles2)';sind(angles2)'];
[Q,S]=fj_direct(X,64);Y=fj_curve(S,Q,1);
P=fj_screen({X},1,64,"shape",c.margin);t=fj_verify(P,{X},Q,S);
G=fj_support(P.S,P.sites,P.Q,c.margin);T=fj_packed(G,S,true);
assert(ismember(1,G.strict)&&t.wrong==0 && all(cosd(angles2(Y.possible))<.8))
fj_csv(out,'possible',T,'position status lower upper checked_lower checked_upper max_other_score winner knots')
fj_csv(out,'knee_envelope',Y.pieces,'lower_z upper_z position')
fj_csv(out,'witness',G.witness,'position slot squared_knee p value coefficient')
H=max(B*V,0);smooth=(n'*(H.^5./(1+H.^2)))';[peak,j]=max(smooth);
assert(j==1 && abs(peak/(3378909529/26658125)-1)<1e-12)
data=zeros(64,12);worst=0;
for j=1:64
    z=S{j};s=z(:,1);w=z(:,2);lab=H(:,j);
    x=[Q(j,1:2),sum(w.*s.^3.*min(1,s.^2)),sum(w.*s.^5./(1+s.^2))];
    y=[sum(n.*lab.^3) sum(n.*lab.^5) sum(n.*lab.^3.*min(1,lab.^2)) smooth(j)];
    e=max(abs(x./y-1));assert(e<1e-8);worst=max(worst,e);
    data(j,:)=[j angles2(j) x e P.called(j) ismember(j,P.sites) ismember(j,G.strict) ismember(j,G.active) ismember(j,Y.possible)];
end
fj_csv(out,'direct',data,'position angle_deg M3 M5 sharp smooth error queried initial strict eligible sharp_contact')
K=unique([.01*2.^((0:500)'/50);1;2;4]);K=K(K<=8);
Z=zeros(length(K),7);
for j=1:length(K)
    k=K(j);z=k^2;
    a=n'*(H.^3.*min(z,H.^2));b=n'*(z*H.^5./(z+H.^2));
    [p,i]=max(a);[q,h]=max(b);
    assert(ismember(i,Y.possible) && ismember(h,G.active))
    Z(j,:)=[k p i q h max(b(Y.possible)) 1-max(b(Y.possible))/q];
end
fj_csv(out,'models',Z,'knee sharp sharp_at smooth smooth_at best_sharp_contact_smooth loss')
E=3:.005:5;U=zeros(length(E),4);
for j=1:numel(E)
    h=(n'*H.^E(j))';[y,i]=max(h);U(j,:)=[E(j) i y max(h(cosd(angles2)>=.8))/y];
end
assert(max(U(:,4))<.96&&all(ismember(U(:,2),G.active)))
fj_csv(out,'powers',U,'power position peak inner_ratio')
v=cosd(angles2)<.8;
meta=struct('samples',m,'pulses',sum(n),'grid_peak',peak,'sharp_survivors',Y.possible,...
    'positive_survivors',G.strict,'maximum_error',worst,'queries',P.queries,...
    'sharp_only_loss',1-max(smooth(Y.possible))/peak,'all_outside_loss',1-max(smooth(v))/peak,...
    'maximum_power_sample',max(U(:,4)),'direct_angular_samples',64,'code',fj_hash(fullfile(c.root,'fj_ring.m')));
fj_json(fullfile(out,'summary.json'),meta)
fprintf('Single section, %d samples. Direct agreement %.3g. Smooth grid loss %.8g from all sharp winners.\n',m,worst,meta.sharp_only_loss)
end
