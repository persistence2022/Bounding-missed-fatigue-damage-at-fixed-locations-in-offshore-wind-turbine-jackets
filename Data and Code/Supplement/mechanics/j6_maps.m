function s = j6_maps(f,slot,theta)
if nargin<3, theta=(0:45:315)'; end
theta=theta(:);
member=f.slots(slot,2); assert(f.slots(slot,3)==2 && f.slots(slot,4)==6)
if ismember(member,[23 26])
    leg=3; scf=[3 3.548 4.585]; chordSlot=5;
elseif ismember(member,[33 36])
    leg=9; scf=[3 7.151 3]; chordSlot=6;
else
    error('Undefined J6 mapping')
end
Z=f.ABC(:,:,member); p=f.P(f.M(member,4),:);
D=p(5); t=p(6); d=D-2*t; A=pi*(D^2-d^2)/4; W=pi*(D^4-d^4)/(32*D);
q=f.P(f.M(f.slots(chordSlot,2),4),:); CD=q(5); ct=q(6);
chord=f.X(leg,:)-f.X(6,:); chord=chord/norm(chord);
ez=Z(3,:); c=chord-(chord*ez')*ez; c=c/norm(c); v=cross(ez,c);
R=[cross(c,ez);c]*Z(1:2,:)';
assert(norm(R*R'-eye(2),'fro')<1e-12)
Q=zeros(3,6); Q(1,3)=1e-6/A; Q(2:3,4:5)=R*(1e-6/W);
U=[ones(size(theta)),cosd(theta),sind(theta)];
hot=(U.*scf)*Q; nominal=U*Q;
full=scf*Q;
outside=cosd(theta).*c+sind(theta).*v;
radial=outside*Z(1:2,:)';
assert(max(abs(radial(:,2)*1e-6/W-nominal(:,4)))<1e-13)
assert(max(abs(radial(:,1)*1e-6/W+nominal(:,5)))<1e-13)
s=struct('Q',Q,'R',R,'nominal',nominal,'hot',hot,'full',full,'scf',scf,...
    'theta',theta,'member',member,'D',D,'t',t,'CD',CD,'ct',ct,'A',A,'W',W,...
    'chord',chord,'crown',c,'quadrature',v,'z',ez,'radial',outside,...
    'angle',acosd(abs(ez*chord')),'slot',slot,'chordSlot',chordSlot);
end
