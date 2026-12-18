function X=fj_project(I,H)
assert(size(I,2)==size(H,2) && size(H,1)==3)
X=reshape(I*reshape(permute(H,[2 1 3]),size(H,2),[]),size(I,1),3,[]);
end
