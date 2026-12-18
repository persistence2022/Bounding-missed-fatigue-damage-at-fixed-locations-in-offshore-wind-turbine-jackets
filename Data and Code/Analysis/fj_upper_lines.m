function o=fj_upper_lines(Y)
n=size(Y,1);r=(1:n)';s=Y(:,2)-Y(:,1);
v=sortrows([s Y(:,1) r],[1 -2 3]);
k=[true;diff(v(:,1))>0];order=v(k,3);
first=zeros(n,1);id=zeros(n,1);top=0;
for j=1:length(order)
    b=order(j);t=-inf;
    while top>0
        a=id(top);t=(Y(a,1)-Y(b,1))/(s(b)-s(a));
        if t>first(top),break,end
        top=top-1;
    end
    if top==0,t=-inf;end
    top=top+1;first(top)=t;id(top)=b;
end
left=max(0,first(1:top));right=min(1,[first(2:top);inf]);
o=[left right id(1:top)];o=o(right>left,:);
assert(o(1,1)==0&&o(end,2)==1&&isequal(o(1:end-1,2),o(2:end,1)))
end
