function [X,L,F,other]=fj_field(c,d)
if d.phys,F=fj_section(c.data);else,F=fj_xframe(c.data,1);end
X=cell(d.nr,1);other=cell(d.nr,1);m=numel(X);
if d.phys
    L=zeros(d.nr,17);
    for i=1:m
        a=fj_binary(d.files(i),F,d.short);
        if d.type=="D",X{i}=a.X;else,X{i}=fj_project(a.I,F.He);end
        L(i,:)=[i a.t(1) a.t(end) numel(a.t) mean(a.env) std(a.env) max(a.mach) max(abs(a.blade),[],'all') max(abs(X{i}),[],'all')];
        if nargout>=4
            other{i}=rmfield(a,'X');
        end
        clear a
    end
else
    L=zeros(d.nr,6);
    for i=1:m
        [a,t]=fj_xload(F.conditions,i);X{i}=fj_project(a,F.He);
        L(i,:)=[i t(1) t(end) numel(t) rank(a-mean(a)) max(abs(X{i}),[],'all')];
        if nargout>=4,other{i}=struct('I',a,'t',t);end
    end
end
end
