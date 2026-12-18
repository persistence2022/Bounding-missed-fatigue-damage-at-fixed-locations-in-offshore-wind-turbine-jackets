function v=fj_law(s,z)
v=zeros(size(z));finite=isfinite(z)&z>0;assert(all(z>=0,'all'))
if isempty(s),return,end
if any(z==0,'all'),v(z==0)=s(:,2)'*s(:,1).^3;end
if any(isinf(z),'all'),v(isinf(z))=s(:,2)'*s(:,1).^5;end
if any(finite,'all'),v(finite)=fj_kernel(s,z(finite));end
end
