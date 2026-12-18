function value=fj_get(b,z)
if isempty(b),value=zeros(size(z));return,end
j=discretize(z,b.edges);
value=reshape(b.v(j),size(z))+z.*reshape(b.u(j),size(z));
end
