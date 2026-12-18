function fj_counter_collect(c,d,R,E,U,out)
n=60*d.g;m=d.nr;tag=d.tag;w=d.w;
s=fullfile(c.out,'mapping',tag);p=fullfile(c.out,'projection',tag);
idx=[repmat((1:n)',m,1) repelem((1:m)',n,1)];
assert(all(isfinite(R)&R>=0,'all'))
labels=["I","K","I_plus_B","D","I_minus_B","K_minus_B","A","B"];
curves=["air","cp","free"];met=["nominal","effective"];
control=zeros(3,6);
for j=1:3
    k=[1 2 4];k=k(j);
    if k==2
        ref=readmatrix(fullfile(p,'record_values.csv'),'NumHeaderLines',1);
        assert(isequal(ref(:,[2 1]),idx))
    else
        ref=readmatrix(fullfile(s,labels(k),'record_values.csv'),'NumHeaderLines',1);
        assert(isequal(ref(:,1:2),idx));ref=ref(:,[1:5 12:14]);
    end
    z=reshape(permute(R(:,:,k,:,:),[1 5 2 4 3]),n*m,6);ref=ref(:,3:end);
    e=abs(z-ref);ratio=e./max(ref,1e-28);
    control(j,:)=[k numel(e) max(e,[],'all') max(ratio,[],'all') ...
        max(e,[],'all')/max(ref,[],'all') sum(e>1e-7*ref+1e-28,'all')];
    assert(control(j,end)==0,'Control disagrees with primary count or fitted field.')
end
fj_csv(out,'control',control,'field values max_abs max_relative peak_scaled violations')
e=reshape(permute(E,[1 3 2]),m*2,[]);
fj_csv(out,'energy',[repelem((1:m)',2) e],'slot metric D I K A B error I_plus_B I_minus_B K_minus_B orthogonality closure')
v=reshape(permute(U,[1 2 4 3]),16*m,[]);
fj_csv(out,'audit',[repelem((1:m)',16) repmat((1:2)',8*m,1) repmat(repelem((1:8)',2),m,1) v],...
    'slot metric field retained_samples compute_s relative_error')
fn=strjoin(["position","slot",reshape(curves'+"_"+labels,[],1)']," ");
for a=1:2
    loc=reshape(permute(R(:,:,:,a,:),[1 5 2 3 4]),n*m,24);
    fj_csv(out,met(a),[idx loc],fn)
end
A=sum(R.*reshape(w,1,1,1,1,m),5);
h=["reference_position","position","reference","peak","ratio","at_selected","at_reference","best_on_selected_end","loss","end_loss","angle_loss","same_end","same_point","tie_in_reference","runner","gap","runner_end","end_gap"];
Y=zeros(2*8*3,3+numel(h)+6);facts=zeros(6,17);t=0;
for a=1:2
    DD=A(:,:,4,a);
    for law=1:3
        D=DD(:,law);[mx,iq]=max(D);loss=zeros(1,8);margin=zeros(1,8);
        for k=1:8
            t=t+1;X=A(:,law,k,a);[z,b]=fj_metrics(D,X,d.g);
            hits=X>=max(X)*(1-1e-10);p=find(hits);
            block=max(reshape(X,d.g,[]),[],1);j=ceil(iq/d.g);
            range=max(X)-max(X(~ismember(ceil((1:n)'/d.g),ceil(z(2)/d.g))));
            margin(k)=(block(j)-max(block((1:60)~=j)))/max(X);loss(k)=z(9);
            Y(t,:)=[a law k z b sum(hits) numel(unique(ceil(p/d.g))) ...
                1-max(D(hits))/mx 1-min(D(hits))/mx range/max(X) margin(k)];
        end
        q=reshape(A(iq,law,:,a),1,8)/mx;
        interaction=q(4)-q(3)-q(2)+q(1);
        facts(3*(a-1)+law,:)=[a law iq mx q interaction ...
            loss(4)-loss(3)-loss(2)+loss(1) q(4)-q(6) q(3)-q(5) loss(6)-loss(4)];
    end
end
fj_csv(out,'outcomes',Y,"metric law field "+strjoin(h," ")+" n_top n_end min_tie_loss max_tie_loss lead over_other")
fj_csv(out,'interaction',facts,"metric law ref peak "+strjoin(labels," ")+" point_interaction loss_interaction K_signed I_signed reversed_loss")
fj_csv(out,'annual',[(1:n)' reshape(A,n,[])],strjoin(["position" reshape(reshape(curves'+"_"+labels,[],1)+"_"+met,1,[])]," "))
fprintf('Assembled %s. Relative disagreement with three reference fields %.4g.\n',tag,max(control(:,4)))
end
