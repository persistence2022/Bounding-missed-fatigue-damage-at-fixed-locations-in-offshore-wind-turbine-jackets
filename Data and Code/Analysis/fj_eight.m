function fj_eight(out)
t=(0:45:315)';g=@(v)[ones(numel(v),1),cosd(v(:)),sind(v(:))];
A=g(t);y=g(22.5);d=.05;U=y-(A*y').*A/2;U=-d*U./(U*y');
B=dec2bin(0:255,8)-'0';Z=B*U+[1+d/2,0,0];even=mod(sum(B,2),2)==0;
assert(all(Z(:,1)>hypot(Z(:,2),Z(:,3))))
assert(max(abs(sum(U.*A,2)))<1e-12 && max(abs(U*y'+d))<1e-12)
rows=[];spectra=[];
for k=1:2
    choose=even;if k==2,choose=~choose;end
    X=zeros(257,3);X(2:2:end,:)=Z(choose,:);
    data=zeros(721,4);
    for j=0:720
        s=X*g(j/2)';[q,u]=fj_range(s);f=fj_kernel(u,1);
        data(j+1,:)=[j/2 q(1:2) f];
        if mod(j,90)==0 && j<720
            r=sort(repelem(u(:,1),2*u(:,2)));
            if k==1,R(:,1+j/90)=r;else,L(:,1+j/90)=r;end
        end
    end
    if k==1,C=data;else,E=data;end
    rows=[rows;repmat(k,height(data),1) data];
    spectra=[spectra;repmat(k,height(X),1) (0:256)' X];
end
s=max(abs(C(:,2:3)./E(:,2:3)-1),[],'all');
v=max(abs(L-R),[],'all');h=C(46,4)-E(46,4);truth=(1+d/2)^3-(1+d/2)^5;
assert(s<1e-10&&v<1e-10&&abs(h-truth)<1e-10)
assert(max(abs(C(1:90:end,4)-E(1:90:end,4)))<1e-10)
point=mean([C(46,4) E(46,4)]);
[q,w]=fj_range([0;point^(1/3);0]);value=fj_kernel(w,1);
assert(value>1&&C(46,4)<value&&value<E(46,4))
fj_csv(out,'circle',rows,'case_id angle_deg M3 M5 bilinear')
fj_csv(out,'records',spectra,'case_id step axial first second')
fj_csv(out,'duplicates',[(1:size(L,1))' R L],"half_cycle "+strjoin(["a"+(1:8),"b"+(1:8)]," "))
fj_json(fullfile(out,'summary.json'),struct('power_gap',s,'spectrum_gap',v,'mid_difference',h,...
    'exact_difference',truth,'mid',[C(46,4),E(46,4)],'comparator',value,'range',q(6)))
end
