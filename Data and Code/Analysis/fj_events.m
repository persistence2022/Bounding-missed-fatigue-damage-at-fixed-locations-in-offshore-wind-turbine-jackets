function [A,rz]=fj_events(F,G,J,idx)
nr=size(J,2);a=size(F,1);b=size(G,1);T=cell(nr,1);U=T;
for r=1:nr
    v=J{idx,r};if isempty(v),error('A transfer target is constant'),end
    z=v.z;t=zeros(numel(z),a+b);
    for i=1:a,t(:,i)=fj_get(F{i,r},z);end
    for i=1:b,t(:,a+i)=fj_get(G{i,r},z);end
    T{r}=t;U{r}=[repmat(r,numel(z),1),z];
end
A=vertcat(T{:});rz=vertcat(U{:});
end
