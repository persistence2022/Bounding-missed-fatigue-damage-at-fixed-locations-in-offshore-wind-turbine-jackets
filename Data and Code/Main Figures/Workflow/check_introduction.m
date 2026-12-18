function report = check_introduction()
    base = fileparts(mfilename('fullpath'));
    data = @(rel) readmatrix(fullfile(base,'results',[rel '.csv']),'NumHeaderLines',1);
    fig = @(rel) readmatrix(fullfile(base,'figures','geometry',[rel '.csv']),'NumHeaderLines',1);
    assert(~isempty(ver('signal')) && license('test','Signal_Toolbox')==1);
    report.order = orderExample(data);
    report.mixture = mixtureExample();
    report.exposure = annualExposure(base);
    report.grid = gridDecision(base,data);
    report.budget = layoutBounds(data);
    report.setting = settingBounds(data);
    report.controls = additionalChecks(data,fig);
end

function out = orderExample(data)
    h = data('theory/order/histories');
    saved = data('theory/order/lags');
    spec = data('theory/order/marginal');
    scores = zeros(2,2);
    products = zeros(17,4,2);
    baseline = cell(1,2);
    for k = 1:2
        a = h(h(:,1)==k,:);
        x = a(:,5:6);
        assert(isequal(a(:,2),(0:16)') && isequal(x*[1 1;1 -1],a(:,7:8)));
        for lag = 0:16
            g = x(1:end-lag,:)'*x(1+lag:end,:);
            products(lag+1,:,k) = g(:)';
        end
        assert(isequal(products(:,:,k),saved(:,4*k-2:4*k+1)));
        for j = 1:2
            cycles = rainflow(x(:,j));
            z = spec(spec(:,1)==1 & spec(:,2)==j & spec(:,3)==k,4:5);
            assert(isequal(sortrows(cycles(:,[2,1])),sortrows(z)));
            if k==1
                baseline{j} = sortrows(z);
            else
                assert(isequal(sortrows(z),baseline{j}));
            end
            c = rainflow(a(:,6+j));
            scores(k,j) = c(:,1)' * (c(:,2).^3);
        end
    end
    assert(isequal(products(:,:,1),products(:,:,2)));
    assert(isequal(scores,[189 153;153 189]));
    out.diametralCubicScores = scores;
    out.largestProductDifference = max(abs(products(:,:,1)-products(:,:,2)),[],'all');
end

function out = mixtureExample()
    c = rainflow([0;2;0]);
    assert(isequal(c(:,1:2),[.5 2;.5 2]));
    out.upper = c(:,1)'*(c(:,2).^3.*min(c(:,2).^2,4));
    out.mixtures = [2 .5;.5 2]*[.5;.5]*32;
    assert(out.upper==32 && all(out.mixtures==40));
end

function out = annualExposure(root)
    w = readmatrix(fullfile(root,'inputs','environment.csv'),'NumHeaderLines',1);
    y = readtable(fullfile(root,'results','checks','source','formal','identity.csv'),'TextType','string');
    i = sortrows(y(y.study=="T_I",:),'slot');
    d = sortrows(y(y.study=="T_D",:),'slot');
    cols = {'series','record','group','realization','weight','slot','input_hash'};
    assert(isequal(i(:,cols),d(:,cols)));
    assert(height(d)==33 && numel(unique(d.record))==33 && all(d.series=="aligned"));
    assert(isequal(d.group,repelem((1:11)',3)) && isequal(d.realization,repmat([7;8;9],11,1)));
    assert(all(diff(reshape(d.weight,3,11),1,1)==0,'all'));
    out.pairedHistories = height(d);
    out.tenMinuteBlocks = sum(d.weight);
    assert(abs(out.tenMinuteBlocks-365*24*6)<1e-8);
    assert(max(abs(sum(reshape(d.weight,3,11),1)'/out.tenMinuteBlocks-w(:,5)))<1e-13);
    assert(isequal(w(:,3),(4:2:24)'));
end

function out = gridDecision(root,data)
    i = data('studies/T_I/fixed');
    d = data('studies/T_D/fixed');
    p = data('studies/T_D/locations');
    assert(isequal(i(:,1),d(:,1),p(:,1),(1:3840)'));
    assert(isequal(p(:,2),repelem((1:60)',64)));
    assert(isequal(p(:,6),repmat((0:63)'*360/64,60,1)));
    [~,a] = max(i(:,4));
    [~,b] = max(d(:,4));
    refs = [a 3319 b];
    assert(isequal(refs,[1152 3319 2914]));
    assert(isequal(p(refs,[3 4 6]),[6 36 354.375;22 31 303.75;14 58 185.625]));
    assert(nnz(i(:,4)==i(a,4))==1 && nnz(d(:,4)==d(b,4))==1);
    sameEnd = find(p(:,2)==p(a,2));
    [peakOnEnd,offset] = max(d(sameEnd,4));
    assert(numel(sameEnd)==64 && p(a,2)~=p(b,2) && peakOnEnd>0);
    assert(sameEnd(offset)==a && nnz(d(sameEnd,4)==peakOnEnd)==1);
    out.dynamicBestOnChosenEnd = sameEnd(offset);
    out.dynamicDamageAtChoiceAndPeak = [d(a,4) d(b,4)];
    out.lossByEndAndAnglePercent = 100*[d(b,4)-peakOnEnd, peakOnEnd-d(a,4)]/d(b,4);
    out.selectedInI = a;
    out.peakInD = b;
    out.missedPercent = 100*(1-d(a,4)/d(b,4));
    assert(round(out.missedPercent,4)==74.0623);
    assert(out.lossByEndAndAnglePercent(2)==0 && ...
        abs(sum(out.lossByEndAndAnglePercent)-out.missedPercent)<1e-11);
    vals = readtable(fullfile(root,'figures','geometry','method_values.csv'),'TextType','string');
    for tag = ["T_D" "T_I"]
        results = data(char("studies/"+tag+"/fixed"));
        q = data(char("studies/"+tag+"/audit"));
        assert(all(q(:,2)==0) && max(abs(q(:,3:4)),[],'all')<1e-10);
        u = vals(vals.series=="air_"+extractAfter(tag,"_"),:);
        assert(isequal(u.index,refs') && max(abs(u.value-results(refs,4)))<1e-12);
    end
    m = data('observation/fixed');
    clocks = data('observation/clock');
    q = vals(vals.series=="observed_normalized_M3",:);
    assert(isequal(clocks(:,1),(1:475)') && height(q)==64 && isequal(q.x,m(:,2)));
    assert(max(abs(q.value-m(:,3)/max(m(:,3))))<1e-12);
    out.towerRecords = size(clocks,1);
end

function out = layoutBounds(data)
    t = @(s) data(['readings/frontier/' s]);
    f = t('frontier');
    a = t('adverse');
    op = t('overlap');
    cl = t('cliques');
    st = t('sites');
    pf = t('performance');
    assert(isequal(a(:,1),(1:6)') && all(a(:,7:end)>=0,'all'));
    for row = 1:size(a,1)
        assert(max(abs(sum(reshape(a(row,7:end),3,11),1)-1))<1e-12);
    end
    thresholds = [.99 .999];
    minima = [3 5];
    intervals = zeros(2,2);
    for ix = 1:2
        n = minima(ix);
        target = thresholds(ix);
        candidates = cl(cl(:,1)==n-1,3:end);
        pairs = nchoosek(candidates(candidates>0),2);
        [found,which] = ismember(pairs,op(:,1:2),'rows');
        assert(all(found) && size(pairs,1)==n*(n-1)/2);
        incompatible = max(op(which,3));
        assert(abs(incompatible-cl(n-1,2))<1e-12);
        assert(all(op(which,3)<target) && f(n-1,3)<target);
        u = st(st(:,1)==n,2:4);
        assert(size(unique(u,'rows'),1)==n && all(abs((u(:,2)-1)*360/1024-u(:,3))<1e-12));
        v = pf(pf(:,1)==n,:);
        assert(isequal(v(:,2),(1:3)') && max(abs(min(v(:,3:5),[],2)-v(:,6)))<1e-12);
        feasible = min(v(:,6));
        assert(abs(feasible-f(n,2))<1e-12 && feasible>=target);
        intervals(ix,:) = [f(n-1,3) feasible];
    end
    out.targets = thresholds;
    out.exactSettingMinima = minima;
    out.fewerPointsUpperThenLayoutLower = intervals;
end

function out = additionalChecks(data,fig)
    w = fig('response_window');
    v = fig('response_check');
    assert(max(abs(w(:,1)-(100:.01:104)'))<1e-10);
    for j = 1:2
        a = w(:,(2:6)+(j-1)*5);
        assert(max(abs(a(:,2)-a(:,3)-a(:,4)))<1e-10);
        assert(max(abs((a(:,3)-a(:,4))*v(j,6)-a(:,5)))<1e-10);
    end
    r = data('mechanism/T/matched/decisions');
    select = r(r(:,1)==3 & r(:,2)==1,[3 5]);
    assert(isequal(select,[2914 3319]));
    audit = data('mechanism/T/matched/audit');
    out.rmsError = max(abs(audit(audit(:,2)==3,4)));
    assert(out.rmsError<1e-10);
    out.dynamicAndReflected = select;
    swaps = data('local/exchange/swaps');
    loadstats = data('local/exchange/T/loads');
    cases = data('local/exchange/T/paired');
    swap = swaps(swaps(:,4)==33 & swaps(:,5)==36,1);
    assert(isscalar(swap) && ~any(swaps(:,4:5)==26,'all'));
    assert(isequal(unique(loadstats(:,1:2),'rows'),[repelem((1:33)',10),repmat((1:10)',33,1)]));
    out.jointBalance = max(abs(loadstats(:,5)));
    use = cases(:,1)==8 & cases(:,2)==3 & cases(:,3)==1 & cases(:,4)==1 & cases(:,5)==swap;
    out.bestCommonFraction = cases(use,7);
    assert(nnz(use)==1 && out.jointBalance<1e-11 && round(100*out.bestCommonFraction,4)==92.1508);
end

function out = settingBounds(data)
    f = @(s) data(['readings/integer/' s]);
    arcs = sortrows(f('necessary'),1);
    limits = f('intersection');
    sites = f('sites');
    scores = f('summary');
    check = f('retained');
    tol = 1e-11;
    threshold = .999;
    radius = 1;
    assert(isequal(arcs(:,1),(1:7)') && all(isfinite(arcs),'all'));
    assert(all(arcs(:,8:9)<threshold,'all') && all(arcs(:,6)<arcs(:,7)));
    assert(all(arcs(:,6)>radius) && all(arcs(:,7)<360-radius));
    loc = data('studies/T_D/locations');
    assert(isequal(unique(loc(ismember(loc(:,2),[18 46 52]),[2 4]),'rows'),[18 36;46 58;52 31]));
    pairs = nchoosek(1:5,2);
    s = arcs(pairs(:,1),:);
    t = arcs(pairs(:,2),:);
    assert(all(s(:,5)~=t(:,5) | s(:,7)<t(:,6) | t(:,7)<s(:,6)));
    a = arcs(arcs(:,5)==18,:);
    assert(isequal(a(:,1),[1;6;7]) && nnz(arcs(1:5,5)==18)==1);
    interval = [max(a(:,6))+radius min(a(:,7))-radius];
    x = limits(limits(:,1)==radius,:);
    assert(size(x,1)==1 && max(abs(interval-x(2:3)))<tol);
    assert(ceil(interval(1))>floor(interval(2)));
    assert(ceil(10*interval(1))==floor(10*interval(2)));
    tenth = ceil(10*interval(1))/10;
    assert(isequal(x(4:7),[1 0 5 6]));
    nums = [6 5];
    floors = zeros(1,2);
    for i = 1:2
        plan = i+1;
        u = sortrows(sites(sites(:,1)==plan,:),3);
        v = sortrows(scores(scores(:,1)==plan,:),2);
        w = check(check(:,1)==plan,:);
        assert(isequal(u(:,3),(1:nums(i))') && size(unique(u(:,4:5),'rows'),1)==nums(i));
        assert(all(u(:,2)==radius) && all(v(:,3)==radius) && all(v(:,4)==nums(i)));
        assert(isequal(v(:,2),(1:3)') && size(w,1)==1 && w(2)==radius && w(3)==nums(i));
        z = u(:,5)*10^(i-1);
        assert(all(abs(z-round(z))<tol));
        if i==1
            assert(isequal(sort(u(u(:,4)==18,5)),[356;357]));
        else
            assert(nnz(u(:,4)==18)==1 && abs(u(u(:,4)==18,5)-tenth)<tol);
        end
        assert(all(isfinite(v(:,5:8)),'all') && all(v(:,8)<=min(v(:,5:7),[],2)));
        assert(max(abs(w(4:6)-v(:,8)'))<tol);
        floors(i) = min(v(:,8));
        assert(floors(i)>=threshold && abs(w(7)-floors(i))<tol);
    end
    out = struct('errorDeg',radius,'necessaryM36IntervalDeg',interval,...
        'soleTenthDeg',tenth,'integerAndTenthMinima',nums,'retentionFloors',floors);
end
