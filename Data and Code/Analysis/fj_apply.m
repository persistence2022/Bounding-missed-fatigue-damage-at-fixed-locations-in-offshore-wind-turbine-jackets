function fj_apply(c,selector)
if nargin<2,selector="";end
if selector=="demo",n=128;groups="R";src=fullfile(c.record,'reduced','readings');
else,n=1024;groups=["T","R","W"];src=fullfile(c.out,'readings','design_1024');end
S=readmatrix(fullfile(src,'sets.csv'),'NumHeaderLines',1);
s=S(S(:,2)==6&ismember(S(:,1),[8 64 n]),:);k=height(s);assert(k==9)
assert(all(s(:,7)==(s(:,4)-1)*n+s(:,5)))
grids=unique(s(:,1));F=fj_section(c.data);YY=[];ZZ=[];by=[];data=[];
for a=1:numel(groups)
    tag=groups(a);label=find(["T" "R" "W"]==tag);
    for path=1:2
        paths=["I" "D"];d=fj_cases(c,tag+"_"+paths(path));h=fj_key(c,d);
        z=load(fullfile(d.dest,'reference.mat'),'Q','t');assert(isequal(z.t.counts,h.counts))
        A=readmatrix(fullfile(d.dest,'continuous','ring.csv'),'NumHeaderLines',1);
        Y=zeros(k,3,d.nr);p=mod(s(:,5)-1,n/64)==0;ids=(s(p,4)-1)*64+1+(s(p,5)-1)*64/n;
        for j=1:d.nr
            raw=fj_binary(d.files(j),F,d.short);
            if path==1,X=fj_project(raw.I,F.He);else,X=raw.X;end
            q=fj_direct(X,n,s(:,7));Y(:,:,j)=q(:,3:5);
            ref=z.Q(ids,3:5,j);assert(max(abs(q(p,3:5)./ref-1),[],'all')<1e-8)
            data=[data;repmat([label path j],k,1) s(:,[1 4 6]) q(:,3:5)];
        end
        for b=1:3
            r=find(s(:,1)==grids(b));L=Y(r,:,:);val=sum(L.*reshape(d.w,1,1,[]),3);
            for l=1:3
                [f,j]=max(val(:,l));
                assert(f<=A(l,4)*(1+1e-8))
                YY=[YY;label path grids(b) l s(r(j),4) s(r(j),6) f A(l,3:4) f/A(l,4) min(1,f/A(l,3))];
                for g=1:11
                    u=find(d.jobs.group==g);p0=reshape(d.w(u),1,1,[]);
                    [mx,i]=max(sum(z.Q(:,2+l,u).*p0,3));[act,t]=max(sum(L(:,l,u).*p0,3));
                    by=[by;label path grids(b) l g i s(r(t),4) mx act min(1,act/mx)];
                end
                for j=1:d.nr
                    [mx,i]=max(z.Q(:,l+2,j));[act,t]=max(L(:,l,j));
                    ZZ=[ZZ;label path grids(b) l j d.jobs.group(j) i s(r(t),4) mx act min(1,act/mx)];
                end
            end
        end
    end
end
out=fullfile(src,'challenge');
fj_csv(out,'realizations',data,'series map slot grid section angle_deg air cp free')
fj_csv(out,'year',YY,'series map grid law section angle_deg selected lower_peak upper_peak lower_retention upper_retention')
fj_csv(out,'states',by,'series map grid law group target_64 section peak_64 selected upper_retention')
fj_csv(out,'individual',ZZ,'series map grid law slot group target_64 section peak_64 selected upper_retention')
end
