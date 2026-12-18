function fj_report_screen(out,P,G,T,V)
N=size(P.Q,1);nr=numel(P.w);ids=(1:N)';q=P.q;ix=P.shape;q(:,ix)=P.q2(:,ix);
method=double(P.coarse)+2*double(P.shape);
lower=P.L;lower(ix)=P.L2(ix);
[op,target,weight]=find(q.*(method'>0));triples=[target(:) reshape(P.C(op),[],1) weight(:)];
fj_csv(out,'opponent_weights',triples,'position opponent fraction')
fj_csv(out,'screening',[(1:N)' ismember(ids,P.ids) P.called P.single P.L P.L2 method lower T.margin P.rank3 P.rank5 P.nknots],...
    'position anchor queried single_floor coarse_floor refined_floor certificate floor audit mean_B3_ratio mean_B5_ratio breakpoints')
b=zeros(N*nr,6);
for r=1:nr
    j=(1:N)+(r-1)*N;
    b(j,:)=[ids repmat(r,N,1) P.B(:,:,r) P.B(:,2,r)./P.B(:,1,r) P.called];
end
fj_csv(out,'moment_bounds',b,'position slot bound3 bound5 squared_knee queried')
K=cell(numel(P.extra),nr);
for k=1:numel(P.extra)
    j=P.extra(k);
    for r=1:nr
        z=P.knots{k,r};
        if ~isempty(z),K{k,r}=[repmat([j r],size(z,1),1),z];end
    end
end
fj_csv(out,'rank_bounds',vertcat(K{:}),'position slot squared_knee upper')
fj_csv(out,'membership',G.summary,'position status lower upper extra_rows knot_checks lp_count opponents witness_terms wall_s')
fj_csv(out,'membership_weights',G.mix,'position opponent fraction')
fj_csv(out,'witness',G.witness,'position slot squared_knee p target_value coefficient')
fj_csv(out,'membership_audit',V,'position status lower upper checked_lower checked_upper worst_all actual_winner checked_knots')
fj_csv(out,'membership_stop',table(G.ids,G.stop,'VariableNames',{'position','rule'}))
fj_csv(out,'eligible',G.active,'position')
fj_csv(out,'anchor_winners',[(1:(nr+1))' P.corners'],'slot_or_total m3 m5 air cp')
end
