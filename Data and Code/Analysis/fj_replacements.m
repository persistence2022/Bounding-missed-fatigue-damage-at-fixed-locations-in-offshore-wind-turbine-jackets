function [P,V]=fj_replacements(t,n)
P=zeros(0,6);lab=["modes06";"mesh03";"timehalf";"modes30";"modes30"];
base=["aligned";"aligned";"aligned";"timehalf";"aligned"];
meaning=["modes 6 vs 21";"elements 3 vs 2";"step 0.0025 vs 0.005 s";"modes 30 vs 21 at 0.0025 s";"combined step and order"];
V=table((1:5)',lab,base,meaning,'VariableNames',{'contrast','variant','baseline','interpretation'});
for g=[4 5 11]
    i=find(t.group==g & t.realization==7);assert(isscalar(i))
    for j=1:height(V)
        k=find(n.group==g & n.series==lab(j));assert(isscalar(k))
        b=0;if base(j)~="aligned",b=find(n.group==g & n.series==base(j));end
        assert(isscalar(b)&&t.record(i)==n.record(k))
        P(end+1,:)=[g,j,i,b,k,t.weight(i)];
    end
end
end
