function fj_phase(c,selector)
if nargin<2,selector="";end
if selector=="test"
    ncase=0;
    for n=1:9
        for state=0:(2^n-1)
            z=logical(bitget(state,1:n))';P=match(z);
            for k=0:n-1
                b=circshift(z,-k);s=false(n,1);
                for j=0:k,s=s|circshift(z,-j);end
                assert(max(abs(mean([z|b z&b s],1)-P(k+1,:)))<1e-12)
                ncase=ncase+1;
            end
        end
    end
    fprintf('Verified all %d short masks and separations.\n',ncase);return
end
demo=selector=="demo";tags=["T","W","R"];
if demo,c.out=fullfile(c.record,'pilot');tags="pilot";end
root=fullfile(c.out,'synchronous');F=fj_section(c.data);
for tag=tags
    key=tag;if tag=="R",key="T";end
    out=fullfile(root,tag);where=fullfile(root,key,'histories');
    d=fj_cases(c,tag+"_D");g=d.g;
    H=readmatrix(fullfile(out,'overlap.csv'),'NumHeaderLines',1);
    G=readmatrix(fullfile(out,'time_association.csv'),'NumHeaderLines',1);
    B=readmatrix(fullfile(out,'critical.csv'),'NumHeaderLines',1);
    assert(height(B)==18 && height(G)==72 && height(H)==d.nr*72)
    data=zeros(height(H),16);lag_checks=[];max_gap=0;
    for r=1:d.nr
        name=d.jobs.series(r)+"_"+d.jobs.record(r);
        y=load(fullfile(where,name+".mat"),'record');
        tm=y.record.t;mask=logical(y.record.mask);n=numel(tm);
        assert(isequal(size(mask),[n 4]) && y.record.record==d.jobs.record(r))
        P=zeros(n,3,4);
        for i=1:4
            P(:,:,i)=match(mask(:,i));
            lag_checks=[lag_checks;r i mean(mask(:,i)) P(1,:,i) P(end,:,i)];
        end
        load0=fj_binary(d.files(r),F,demo);assert(isequal(tm,load0.t));
        X={fj_project(load0.I,F.He),load0.X};
        for path=1:2
            for pos=reshape(unique(B(B(:,1)==path,4)),1,[])
                s=ceil(pos/g);ang=mod(pos-1,g)*360/g;
                x=X{path}(:,:,s)*[1;cosd(ang);sind(ang)];
                [cyc,D,hits]=fj_time_windows(x,tm,mask);
                lag=round(diff(cyc(:,4:5),1,2)*100);
                assert(all(lag>=1 & lag<n))
                for row=reshape(find(H(:,1)==r & H(:,2)==path & H(:,5)==pos),1,[])
                    b=H(row,:);w=D(:,b(3));m=b(6);
                    v=w'*hits(:,:,m);mean0=w'*P(1+lag,:,m);
                    err=max(abs([sum(w) v]-b(9:12)))/sum(w);max_gap=max(max_gap,err);
                    assert(err<1e-8 && abs(mean(mask(:,m))-b(8))<1e-12)
                    data(row,:)=[b(1:6) b(13) v/sum(w) mean0/sum(w) (v-mean0)/sum(w)];
                end
            end
        end
        clear X y load0
    end
    assert(all(data(:,7)>0));A=zeros(height(G),20);
    for i=1:height(G)
        row=G(i,:);ix=all(data(:,2:6)==row(1:5),2);u=data(ix,:);
        assert(height(u)==d.nr)
        q=u(:,7)/sum(u(:,7));avg=q'*u(:,8:16);time=q'*H(ix,8);
        assert(all(abs(avg(1:3)-row(8:10))<1e-8))
        assert(abs(sum(avg(4:5))-2*time)<1e-8)
        A(i,:)=[row(1:7) time avg sum(u(:,14:16)>1e-12,1)];
    end
    fj_csv(out,'phase_records',data,'slot path law scope position mask annual endpoint both span base_endpoint base_both base_span excess_endpoint excess_both excess_span')
    fj_csv(out,'phase',A,'path law scope position mask annual exposure weighted_time endpoint both span base_endpoint base_both base_span excess_endpoint excess_both excess_span higher_endpoint higher_both higher_span')
    fj_csv(out,'phase_checks',lag_checks,'slot mask fraction zero_endpoint zero_both zero_span last_endpoint last_both last_span')
    fprintf('Phase %s. %d rows and %d cells. Maximum replay discrepancy %.4g.\n',tag,height(data),height(A),max_gap)
end
end
function p=match(flag)
n=numel(flag);v=find(flag);z=numel(v);p=zeros(n,3);
if z==0,return,end
a=fft(double(flag));u=real(ifft(a.*conj(a)));c=round(u);
assert(max(abs(u-c))<1e-5 && all(c>=0 & c<=z) && c(1)==z)
gap=diff([v;v(1)+n])-1;count=accumarray(gap+1,1,[n,1]);
h=z+[0;cumsum(z-cumsum(count(1:n-1)))];
p=[2*z-c c h]/n;
assert(all(0<=p(:,2) & p(:,2)<=p(:,1) & p(:,1)<=p(:,3) & p(:,3)<=1) && p(end,3)==1)
end
