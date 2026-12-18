function fj_speed(c,mode)
if nargin<2,mode="test";end
out=fullfile(c.out,'mechanism','cost');
if mode=="test"
    kk=0;rr=0;err=0;
    [~,t0]=fj_range(fj_turns([4;-3]));assert(isequal(t0,[7 .5]))
    for len=3:8
        raw=dec2base(0:3^len-1,3,len)'-'1';
        for j=1:size(raw,2)
            x=raw(:,j);b=fj_turns(x);
            [p,s]=fj_range(x);[q,t]=fj_range(b);
            err=max(err,max(abs(p-q)));
            assert(isequal(p,q)&&isequal(s,t));kk=kk+1;
            rr=rr+(numel(x)>numel(b));
        end
    end
    X=reshape(sin((1:2700)/113),[300,3,3]);X(27:29,:,:)=0;
    X(90:136,:,:)=repmat(X(89,:,:),47,1,1);
    X(270:end,:,:)=X(270:end,:,:)+11;
    X(:,:,3)=0;z=fj_direct(X,64);
    for method=[1 2],assert(isequal(z,fj_shortcount(X,64,method))),end
    fj_csv(out,'identities',[kk rr err size(z,1)],'ternary_records shortened max_error projected')
    return
end
assert(any(mode==["pilot","formal"]))
small=mode=="pilot";
if small,name="pilot_D";else,name="T_D";end
d=fj_cases(c,name);M=fj_section(c.data);
if small,set=1;else,set=[1 17 33];end
perm=perms(0:2);g=d.g;sec=[1 16 18 29 41 46 52 60];ids=reshape((sec-1)*g+(1:g)',1,[]);
bm=zeros(numel(set)*18,10);k=0;
for slot=set
    z=fj_binary(d.files(slot),M,small);X=z.X;
    h=fj_hash(d.files(slot));fprintf('Timing %s %d %s\n',mode,slot,h)
    base=fj_direct(X,g,ids);
    for m=[1 2],assert(isequal(fj_shortcount(X,g,m,ids),base)),end
    for rep=1:size(perm,1)
        for ix=1:3
            m=perm(rep,ix);clk=tic;
            [q,n]=fj_shortcount(X,g,m,ids);dt=toc(clk);
            assert(isequal(q,base))
            k=k+1;bm(k,:)=[slot rep ix m numel(ids) size(X,1) n max(abs(q-base),[],'all') sum(q(:,3)) dt];
        end
    end
    fprintf('Slot %d complete.\n',slot)
end
fj_csv(out,mode,bm,'slot block order method positions samples kept total_max_error sum_air seconds')
for m=0:2,a=bm(bm(:,4)==m,:);disp([m median(a(:,10)) median(a(:,7)./(a(:,5).*a(:,6)))]),end
end
