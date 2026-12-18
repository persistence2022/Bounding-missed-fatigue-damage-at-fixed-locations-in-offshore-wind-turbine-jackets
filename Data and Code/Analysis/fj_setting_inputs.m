function [X,b,m,y,L,base]=fj_setting_inputs(c)
base=fullfile(c.out,'readings');b=fj_share_bank(c,1024);
m=load_profile(base,'tolprofile','I18',8192,b);
y=load_profile(base,'focus','I52',4096,b);
L=readmatrix(fullfile(base,'frontier','proof.csv'),'NumHeaderLines',1);
L=L(L(:,1)==5,:);
X=zeros(33,3^11);ids=0:size(X,2)-1;
for j=1:11
    idx=3*(j-1)+1+mod(floor(ids/(3^(j-1))),3);
    X(idx+ids*33)=1;
end
assert(all(sum(X,1)==11))
end

function y=load_profile(base,label,key,n,b)
A=readmatrix(fullfile(base,label,string(key)+".csv"),'NumHeaderLines',1);
assert(isequal(A(:,1),repelem((1:33)',n))&&isequal(A(:,2),repmat((0:n-1)'*360/n,33,1)))
y=reshape(A(:,3:end),n,33,3,11).*b.w;
assert(all(isfinite(y),'all'))
end
