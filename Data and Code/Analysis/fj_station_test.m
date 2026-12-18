function fj_station_test()
A=[1 0 .962 0;0 1 .96 0;0 0 1 .8];
[s,v,m]=fj_station_cover(A,.95);assert(isequal(s,3)&&v==1&&abs(m(3)-.96)<eps)
[s,v,m]=fj_station_cover(A,.99);assert(v==3&&numel(s)==3&&m(3)==1)
A=[1 .95 0;0 1 1];[s,v,m]=fj_station_cover(A,.95);
assert(v==1&&numel(s)==2&&m(end)==1)
rng(2915,'twister')
for k=1:16
    H=rand(7,8);H=H./max(H,[],2);
    for t=[.7 .9 .99]
        [~,v,m]=fj_station_cover(H,t);w=Inf;
        for i=1:255
            a=logical(bitget(uint32(i),1:8));if min(max(H(:,a),[],2))>=t,w=min(w,sum(a));end
        end
        assert(m(1)==m(2) && v==w)
    end
end
fprintf('Three constructed and 48 enumerated station cases passed.\n')
end
