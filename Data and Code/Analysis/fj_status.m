function [b,e]=fj_status(P)
b=[size(P.Q,1),numel(P.w),numel(P.ids),numel(P.C),sum(P.single>1+P.tol),nnz(P.coarse),...
    nnz(P.shape),nnz(P.called),length(P.sites),P.queries P.full P.queries/P.full,sum(P.nLP) P.time];
e=[P.peak P.locations];
end
