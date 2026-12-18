function d=fj_binary(file,s,short)
if nargin<3,short=false;end
fid=fopen(file,'rb','ieee-le');
assert(fid>0,'Cannot open %s',file);finish=onCleanup(@()fclose(fid));
fmt=fread(fid,1,'int16');n=fread(fid,1,'int32');m=fread(fid,1,'int32');
t0=fread(fid,1,'double');dt=fread(fid,1,'double');l=fread(fid,1,'int32');
assert(fmt==3 && n==484 && m==70001-69500*short && t0==0 && abs(dt-.01)<1e-14 && l>0 && l<4096)
fread(fid,l,'uint8');
decode=@(b) strip(string(char(b')));
name=decode(fread(fid,[10,n+1],'uint8'));
unit=replace(erase(decode(fread(fid,[10,n+1],'uint8')),["(",")"]),"*","-");
assert(name(1)=="Time" && unit(1)=="s" && length(unique(name))==n+1)
name=name(2:end);unit=unit(2:end);
offset=10000*(~short);t=t0+dt*(offset:m-1)';
assert(fseek(fid,offset*n*8,'cof')==0)
Y=fread(fid,[n,m-offset],'double')';
assert(isempty(fread(fid,1,'uint8')) && all(isfinite(Y),'all') && size(Y,1)==numel(t))
force=["N","N","N","N-m","N-m","N-m"];
i=idx("Intf"+["FX","FY","FZ","MX","MY","MZ"]+"ss",force);
I=Y(:,i);J=zeros(62,6);
for j=1:62
    J(j,:)=idx("M"+j+"N1"+["FKx","FKy","FKz","MKx","MKy","MKz"]+"e",force);
end
X=zeros(numel(t),3,60);
for j=1:60
    X(:,:,j)=Y(:,J(j,[3,4,5]))*s.eff(:,3:5,j)';
end
aux=idx(["Wind1VelX","Wave1Elev","RotSpeed","BldPitch1","GenPwr"],["m/s","m","rpm","deg","kW"]);
mach=find(~cellfun('isempty',regexp(cellstr(name),'^B[123]N[1-9]M$','once')));
assert(numel(mach)==27 && all(unit(mach)=="-"))
kk=J([s.hj 61 62],:);
gen=contains(name,"Q_B");assert(sum(gen)==9)
d=struct('t',t,'I',I,'X',X,'J6',reshape(Y(:,kk'),numel(t),6,6),...
    'env',Y(:,aux),'mach',max(Y(:,mach),[],2),'blade',Y(:,gen));
    function pos=idx(ch,u)
        [found,pos]=ismember(ch,name);
        assert(all(found) && isequal(reshape(unit(pos),size(u)),u),'Channel or unit mismatch')
    end
end
