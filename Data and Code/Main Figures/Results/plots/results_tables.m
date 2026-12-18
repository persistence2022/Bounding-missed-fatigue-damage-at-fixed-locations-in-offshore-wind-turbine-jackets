function results_tables(root,out)
data=fullfile(root,"results");
select=@(s)readmatrix(fullfile(data,s+".csv"),'NumHeaderLines',1);
tags=["D","I"];
codes=["air","cp","free"];
T=readtable(fullfile(root,"display","Table_1.csv"),'TextType','string','VariableNamingRule','preserve');
Y=zeros(3840,3,2);
moving=zeros(2,3);
for j=1:2
    p="studies/T_"+tags(j)+"/";
    a=select(p+"record_values");
    info=readtable(fullfile(data,p+"records.csv"),'TextType','string');
    assert(isequal(info.slot,(1:33)')&&abs(sum(info.weight)-52560)<1e-8)
    a=sortrows(a,[2 1]);
    assert(isequal(a(:,1),repmat((1:3840)',33,1)))
    assert(isequal(a(:,2),repelem((1:33)',3840)))
    for h=1:3
        M=reshape(a(:,h+4),3840,33);
        Y(:,h,j)=M*info.weight;
        moving(j,h)=max(M,[],1)*info.weight;
    end
    F=select(p+"fixed");
    assert(max(abs(Y(:,:,j)-F(:,4:6)),[],'all')<1e-10)
end
for j=1:2
    p="studies/T_"+tags(j)+"/";
    loc=select(p+"locations");
    A=select("pairs/T_"+tags(j)+"_from_T_"+tags(3-j)+"/percentiles");
    for h=1:3
        r=(j-1)*3+h;
        [best,k]=max(Y(:,h,j));[~,l]=max(Y(:,h,3-j));
        assert(tags(j)==T.map(r)&&lower(T.law(r))==codes(h))
        assert(k==T.position(r)&&loc(k,6)==T.angle_deg(r))
        address="J"+string(loc(k,3))+string(char(8211))+"M"+string(loc(k,4));
        assert(T.("end")(r)==address,'TableOne:Address','Different governing end')
        Q=A(A(:,1)==h&A(:,2)==3,[4,6]);
        L=100*(1-Y(l,h,j)/best);
        E=100*(moving(j,h)/best-1);
        Z=[best Q E L];
        assert(max(abs(Z-[T.peak(r) T.p025(r) T.p975(r) T.moving_excess_pct(r) T.transfer_loss_pct(r)]))<1e-9)
    end
end
writetable(T(:,["map","law","end","angle_deg","peak","p025","p975","moving_excess_pct","transfer_loss_pct"]),fullfile(out,'Table_1.csv'),'Encoding','UTF-8')
labels=["J6_M36_deg","J22_M31_deg","J14_M58_deg"];
ends=[18 52 46];
for k=1:numel(ends)
    row=loc(find(loc(:,2)==ends(k),1),:);
    actual="J"+string(row(3))+"_M"+string(row(4))+"_deg";
    assert(actual==labels(k))
end
src=fullfile(root,"display","Table_2.csv");
U=read_settings(src,labels);
R=select("readings/integer/retained");
S=select("readings/integer/sites");
assert(isequal(sort(U.plan),sort(R(:,1))))
assert(isequal(sort(U.plan),unique(S(:,1))))
for i=1:height(U)
    plan=U.plan(i);
    r=R(R(:,1)==plan,:);
    z=S(S(:,1)==plan,:);
    losses=1e4*(1-r(4:6));
    assert(size(r,1)==1&&size(z,1)==U.readings(i)&&r(3)==U.readings(i)&&r(2)==U.radius_deg(i))
    assert(all(z(:,2)==U.radius_deg(i)) && all(ismember(z(:,4),ends)))
    for k=1:numel(labels)
        tokens=split(strip(U.(labels(k))(i)));
        degrees=str2double(tokens(:));
        expected=z(z(:,4)==ends(k),5);
        assert(~isempty(expected)&&all(isfinite(degrees))&&isequal(sort(degrees),sort(expected)), ...
            'TableTwo:Centre','Different angular centres for plan %d in %s',plan,labels(k))
    end
    assert(max(abs(losses-[U.loss_air_bp(i) U.loss_cp_bp(i) U.loss_free_bp(i)]))<1e-9)
    assert(min(r(4:6))>=.999)
end
dst=fullfile(out,'Table_2.csv');
keys=["radius_deg","readings",labels,"loss_air_bp","loss_cp_bp","loss_free_bp"];
writetable(U(:,keys),dst,'Encoding','UTF-8')
test=read_settings(dst,labels);
assert(isequal(U(:,labels),test(:,labels)))
assert(isequal(U.readings,test.readings)&&isequal(U.radius_deg,test.radius_deg))
assert(max(abs(table2array(U(:,keys(end-2:end)))-table2array(test(:,keys(end-2:end)))),[],'all')<1e-9)
end

function T=read_settings(file,labels)
options=detectImportOptions(file,'TextType','string','VariableNamingRule','preserve');
options=setvartype(options,labels,'string');
T=readtable(file,options);
assert(~any(ismissing(T(:,labels)),'all'),'TableTwo:Missing','Incomplete list of centres')
end
