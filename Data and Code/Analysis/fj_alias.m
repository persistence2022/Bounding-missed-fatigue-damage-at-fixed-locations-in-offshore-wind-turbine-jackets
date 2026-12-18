function fj_alias(out)
pulse=[1;0;0;1;1];h=cell(2,1);base=[];
for j=1:2
    u=pulse;if j==2,u=flipud(u);end
    V=[u zeros(5,1);zeros(2,2)];V(:,2)=[0;0;u];
    V=[0 0;V;0 0;-V;0 0];
    H=V*[2.5 .5;2.5 -.5];
    assert(isequal(sum(H,1),[0 0]) && size(H,1)==17)
    base=[base;repmat(j,17,1) (0:16)' V H H(:,1)+H(:,2) H(:,1)-H(:,2)];
    h{j}=H;
end
fj_csv(out,'histories',base,'case_id step first delay axial bending positive negative')
cd=cosd((0:720)'/4);m=numel(cd);
Z=unique([1 4 9 36 logspace(-1,2,47)]);test=zeros(2*m,14);
vol=0;
for j=1:2
    for i=1:m
        y=h{j}*[1;cd(i)];[q,s]=fj_range(y);
        t=cd(i)*(3-2*j);v=abs(t);a=2.5+v/2;b=2.5-v/2;
        if t>=0
            spec=[a 3;2*a .5];
        else
            spec=[a 1;2*a .5;b 2;v 2];
        end
        ux=fj_kernel(s,Z);uy=fj_kernel(spec,Z);
        err=max(abs(ux-uy)./uy);vol=max(err,vol);
        assert(err<1e-12)
        [~,k]=ismember([1 4 9 36],Z);
        test((j-1)*m+i,:)=[j (i-1)/4 cd(i) q(1:2) q(6:8) ux(k) err std(y,1)];
    end
end
fj_csv(out,'direction',test,'case_id angle_deg cosine M3 M5 largest cycles variation F1 F4 F9 F36 relative_formula sd')
g=1:4;g2=[1 4 9 36];f=@(r)r.^3.*min(r.^2,g2);
best=3*f(3)+.5*f(6);bad=f(3)+.5*f(6)+2*f(2)+2*f(1);loss=1-bad./best;
assert(max(abs(loss-[4/21 25/126 20/81 140/1539]))<1e-13)
fj_csv(out,'loss',[g' g2' best' bad' loss' loss'/2],'id squared_knee correct opposite deterministic randomized')
U=test(1:m,9:12);W=test(m+1:2*m,9:12);
assert(max(abs(U-flipud(W)),[],'all')<1e-10)
assert(max(abs(max(min(U,W),[],1)-bad))<1e-10)
assert(max(abs(max((U+W)/2,[],1)-(best+bad)/2))<1e-10)
assert(isequal(test([1 m m+1 2*m],4:5),[189 4617;153 4197;153 4197;189 4617]))
lags=[];checks=[];spectra=[];windows=[];
for repeat=[1 2 5 16 64]
    H=repelem(h{1},repeat,1);K=repelem(h{2},repeat,1);n=size(H,1);
    assert(isequal(sortrows(H),sortrows(K)))
    for l=1:repeat+1
        ix=(1:n-l+1)'+(0:l-1);
        A=sortrows([reshape(H(ix,1),size(ix)) reshape(H(ix,2),size(ix))]);
        B=sortrows([reshape(K(ix,1),size(ix)) reshape(K(ix,2),size(ix))]);
        assert(isequal(A,B));windows=[windows;repeat n l size(A,1) max(abs(A-B),[],'all')];
    end
    err=0;
    for lag=0:n-1
        u=H(1:n-lag,:)'*H(lag+1:n,:);w=K(1:n-lag,:)'*K(lag+1:n,:);
        err=max(err,max(abs(u-w),[],'all'));
        if repeat==1,lags=[lags;lag u(:)' w(:)'];end
    end
    assert(err==0)
    for col=1:2
        [p,c]=fj_range(H(:,col));[r,d]=fj_range(K(:,col));
        assert(isequal(sort(repelem(c(:,1),2*c(:,2))),sort(repelem(d(:,1),2*d(:,2)))))
        assert(isequal(p(1:2),r(1:2)))
        for which=1:2
            s=c;if which==2,s=d;end
            spectra=[spectra;repmat([repeat col which],size(s,1),1) s];
        end
    end
    A=fj_range(H*[1;1]);B=fj_range(K*[1;1]);
    assert(isequal([A(1:2);B(1:2)],[189 4617;153 4197]))
    checks=[checks;repeat n repeat+1 err A(1:2) B(1:2)];
end
fj_csv(out,'lags',lags,'lag A11 A21 A12 A22 B11 B21 B12 B22')
fj_csv(out,'windows',windows,'hold samples window count mismatch')
fj_csv(out,'tests',checks,'hold samples max_window lag_error A3 A5 B3 B5')
fj_csv(out,'marginal',spectra,'hold component case_id range count')
fj_json(fullfile(out,'minimax.json'),struct('max_formula_error',vol,'lower',min(loss),'upper',max(loss),...
    'worst_pure',[4/21 140/1539],'tests',size(windows,1),'orientation_degrees',[0 180]));
fprintf('Open pair. Exact edge and lag coincidence. Loss %.8f to %.8f.\n',min(loss),max(loss))
end
