function b=fj_annual_bank(S,w)
assert(isvector(S)&&numel(w)==numel(S)&&all(w>=0))
C=cell(numel(S),1);
for i=1:numel(S)
    if w(i)==0||isempty(S{i}),continue,end
    a=S{i};C{i}=[a(:,1),a(:,2)*w(i)];
end
s=vertcat(C{:});r=fj_bank({s});b=r{1};
end
