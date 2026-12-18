function M=fj_local_maps(c)
base=fullfile(c.data,'shell');
Z=cell(1,2);H=Z;sets=["clearance","refinement"];
for k=1:2
    top=fullfile(base,sets(k));
    Z{k}=readtable(fullfile(top,'points.csv'),'TextType','string','VariableNamingRule','preserve');
    v=readmatrix(fullfile(top,'coefficients.csv'),'NumHeaderLines',1);
    assert(size(v,2)==37 && isequal(Z{k}.index,v(:,1)))
    H{k}=v(:,2:end);
end
P=readtable(fullfile(base,'refinement','paired.csv'),'TextType','string','VariableNamingRule','preserve');
assert(height(P)==4367)
r=[P.coarse P.nominal P.h1 P.h2];T=Z{2}(r(:,4),:);
sel=T.state=="open";assert(sum(sel)==4207)
g=T.wall_lo>=0;
assert(isequal(sel,T.mid_lo>=.02)&&isequal(g,T.wall_hi>=0))
tt=T(sel,:);W=zeros(height(tt),36,4);src=strings(4,1);
for i=1:4
    j=ceil(i/2);u=Z{j}(r(:,i),:);
    assert(isequal(u.theta_deg,P.deg) && isequal(u.point,P.point) && isequal(u.face,P.face))
    assert(isequal(u.parent,P.parent)&&isequal(u.arm,P.arm)&&isequal(u.t_mm,T.t_mm))
    assert(all(u.state==T.state)&&isequal(u.wall_lo>=0,g)&&max(abs(u.mid_lo-T.mid_lo))<1e-10)
    assert(all(upper(extractBefore(u.tag,2))==P.order))
    W(:,:,i)=H{j}(r(sel,i),:).*max(1,tt.t_mm/c.thickness_mm).^c.exponent;
end
f=fj_section(c.data);B=zeros(6,6,6);G=zeros(36,6);
assert(isequal(f.slots(1:6,2)',[26,23,33,36,3,6]) && all(f.slots(1:6,4)==6))
for i=1:6
    B(:,:,i)=(3-2*f.slots(i,3))*kron(eye(2),f.ABC(:,:,f.slots(i,2)));
    G((i-1)*6+(1:6),:)=B(:,:,i)'*f.H(:,:,i);
end
eq=norm(reshape(sum(reshape(G,6,6,6),2),6,6),'fro');
assert(eq<1e-8)
e=zeros(4,2);
for i=1:4
    I=W(:,1:6,i);D=W(:,7:36,i);
    e(i,:)=[norm(D*G(1:30,:)-I,'fro')/norm(I,'fro'),max(vecnorm(D*G(1:30,:)-I,2,2)./vecnorm(I,2,2))];
end
assert(max(e,[],'all')<1e-8)
J=tt(:,{'point','theta_deg','face','arm','parent','t_mm','mid_lo','outer_lo','wall_lo','x','y','z','first_m','second_m'});
J=addvars(J,(1:height(tt))',P.order(sel),'Before',1,'NewVariableNames',{'position','construction'});
J.wall=double(g(sel));J.gain=max(1,tt.t_mm/c.thickness_mm).^c.exponent;
assert(sum(J.wall)==3942)
J.coarse=r(sel,1);J.nominal=r(sel,2);J.h1=r(sel,3);J.h2=r(sel,4);
mesh=[12,9,6.75,5.0625];path=repmat(["I","D"],1,4);path=[path,"U","E"];
level=[repelem(1:4,2) 4 4];
variants=table((1:10)',path',level',mesh(level)','VariableNames',{'variant','path','level','edge_mm'});
dirs=dir(fullfile(c.data,'structure','*.csv'));
dep=["parameters.json","fj_config.m","fj_binary.m","fj_section.m","j6_frame.m","j6_maps.m", ...
    "fj_range.m","fj_local_count.m","fj_local_maps.m","fj_local_loads.m","fj_codekey.m","fj_hash.m", ...
    "inputs/table_A1.csv","inputs/structure/"+string({dirs.name}),"inputs/shell/refinement/paired.csv",...
    "inputs/shell/"+sets+"/coefficients.csv","inputs/shell/"+sets+"/points.csv"];
[id,meta]=fj_codekey(c,dep);
M=struct('J',J,'W',W,'G',G,'B',B,'frame',f,'projection',e,'equilibrium',eq,...
    'variants',variants,'level',level,'mapkey',id,'dependencies',meta);
end
