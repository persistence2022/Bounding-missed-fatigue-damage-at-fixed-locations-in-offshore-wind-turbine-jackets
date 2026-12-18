function r=fj_xcheck(out)
if ~isfolder(out),mkdir(out);end
root=fileparts(mfilename('fullpath'));inp=fullfile(root,'inputs');
f=fj_xframe(inp,1);g=fj_xframe(inp,2);h=fj_xframe(inp,1,true);
W=diag(1./sqrt(diag(f.K)));B=diag([1e6 1e6 1e6 1e8 1e8 1e8]);
C=zeros(128,3);
for i=1:128
    v=norm(f.He(:,:,i)*B,'fro');
    C(i,:)=[i norm((f.He(:,:,i)-g.He(:,:,i))*B,'fro')/v norm((f.He(:,:,i)-h.He(:,:,i))*B,'fro')/v];
end
r=struct('checks',f.checks,'mesh',g.checks,'stiffness',norm(W*(f.K-g.K)*W,'fro'),...
    'max_map_change',max(C(:,2)),'straightened_K',norm(W*(f.K-h.K)*W,'fro'),...
    'straightened_max_map_change',max(C(:,3)),'mass_kg',f.mass,'offset_m',f.offset);
assert(max([r.mesh r.max_map_change r.stiffness])<1e-8)
writematrix(f.xyz,fullfile(out,'nodes.csv'));writematrix(f.members,fullfile(out,'members.csv'))
writematrix(f.key,fullfile(out,'sections.csv'));writematrix(f.K,fullfile(out,'stiffness.csv'))
writematrix(C,fullfile(out,'map_mesh.csv'))
writematrix(reshape(permute(f.He,[3 2 1]),128,18),fullfile(out,'maps.csv'))
save(fullfile(out,'model.mat'),'f','g','h')
fid=fopen(fullfile(out,'checks.json'),'wt','n','UTF-8');fprintf(fid,'%s',jsonencode(r,'PrettyPrint',true));fclose(fid);
fprintf('Four legs, %d sections, largest relative mesh change %.5g, equilibrium %.5g.\n',size(C,1),r.max_map_change,r.checks(2))
end
