function fj_stations(c,selector)
if nargin<2,selector="";end
tags=["T","R","W"];
if selector=="demo",c.out=fullfile(c.record,'pilot');tags="pilot";end
root=fullfile(c.out,'local');dest=fullfile(root,'stations');
J=readtable(fullfile(root,'locations.csv'),'TextType','string');
N=height(J);assert(N==4207&&isequal(J.position,(1:N)'))
assert(all(J.arm(J.face=="brace")==26) && all(J.theta_deg==(J.point-1)*360/1024))
assert(isequal(J.arm(J.face=="host"),J.parent(J.face=="host")))
code=["A","B","C"];nm=["air","cp","free"];sides=["both","brace","host"];
keys=[J.point J.parent double(J.face=="host")];
ids=cell(3,2,3);pair=[];
for t=1:3
    for g=1:2
        for f=1:3
            take=find(J.construction==code(t)&(g==1|J.wall==1)&(f==1|J.face==sides(f)));
            assert(size(unique(keys(take,:),'rows'),1)==length(take))
            ids{t,g,f}=take;
        end
    end
end
for x=1:2
    for y=x+1:3
        ia=ids{x,1,1};ik=ids{y,1,1};
        [ok,j]=ismember(keys(ia,:),keys(ik,:),'rows');assert(all(ok));ib=ik(j);
        v=[J.x J.y J.z J.first_m J.second_m J.t_mm*.001];
        e=max(abs(v(ia,:)-v(ib,:)),[],2);
        assert(max(e)<1e-10 && isequal(J.wall(ia),J.wall(ib)))
        pair=[pair;repmat([x y],numel(ia),1) ia ib e];
    end
end
fj_csv(dest,'pairs',pair,'from_order to_order from_position to_position coordinate_error_m')
for tag=tags
    A=readtable(fullfile(root,tag,'fixed.csv'));
    assert(isequal(A.position,J.position))
    here=fullfile(dest,tag);Delta=[];transfer=[];b=cell(1,2);
    if tag=="T"||tag=="pilot",vs=1:10;else,vs=7:8;end
    for k=1:2
        path=["I","D"];u=fullfile(c.out,'studies',tag+"_"+path(k));
        labels=readtable(fullfile(u,'locations.csv'));fixed=readtable(fullfile(u,'fixed.csv'));
        ii=find(labels.joint==6 & labels.member==26 & labels.side==2);
        assert(ismember(length(ii),[32 64]))
        b{k}=[ii 1+labels.theta_deg(ii)*(1024/360) fixed{ii,cellstr(nm)}];
    end
    for g=1:2
        ratios=zeros(0,1024);conditions=[];positions=[];
        for f=1:3
            for l=1:3
                for v=vs
                    Y=A.(nm(l)+"_v"+v);
                    for x=1:2
                        for y=x+1:3
                            K=pair(:,1)==x & pair(:,2)==y & ismember(pair(:,3),ids{x,g,f});
                            a=pair(K,3);b0=pair(K,4);b1=ids{y,g,f};
                            [aa,i]=max(Y(a));[bb,j]=max(Y(b0));[cc,m]=max(Y(b1));
                            assert(cc>=bb && abs((bb/aa)*(cc/bb)-cc/aa)<1e-11*cc/aa)
                            inverse=find(b0==b1(m),1);if isempty(inverse),inverse=0;end
                            line=[x y g f l v length(a) length(b1) a(i) b0(j) b1(m) aa bb cc bb/aa cc/bb cc/aa ...
                                1-Y(b0(i))/bb 1-Y(a(j))/aa inverse==0 norm(Y(b0)-Y(a))/norm(Y(a))];
                            Delta=[Delta;line];
                        end
                    end
                    for x=1:3
                        id=ids{x,g,f};[h,q]=max(Y(id));q=id(q);
                        [peak,at]=groupmax(J.point(id),Y(id),id);
                        if f==1 && numel(vs)==10
                            ratios(end+1,:)=peak'/h;
                            positions(end+1,:)=at';
                            conditions(end+1,:)=[size(ratios,1) x g l v q h];
                        end
                        if ~ismember(v,[7 8]),continue,end
                        Y0=b{v-6};p=Y0(:,2);score=Y0(:,2+l);
                        available=find(at(p)>0);assert(~isempty(available))
                        [~,ip]=max(score);[~,ib]=max(score(available));ib=available(ib);
                        [coarse,kg]=max(peak(p));use=peak(p(ib));raw=NaN;
                        if at(p(ip))>0,raw=peak(p(ip))/h;end
                        value=[x g f l v numel(id) numel(available) q h numel(p) Y0(ip,1) p(ip) at(p(ip)) raw ...
                            Y0(ib,1) p(ib) at(p(ib)) at(p(kg)) use coarse coarse/h use/coarse use/h];
                        transfer=[transfer;value];
                    end
                end
            end
        end
        if numel(vs)==10
            assert(size(ratios,1)==90)
            report(conditions,ratios,positions,fullfile(here,"guard_"+g))
        end
    end
    fj_csv(here,'path_change',Delta,'from_order to_order guard side law variant n_shared n_expanded from_position to_shared_position to_full_position from_peak to_shared_peak to_full_peak transfer_factor support_factor total_factor loss_forward loss_reverse new_support relative_L2')
    fj_csv(here,'beam_selection',transfer,'sequence guard side law variant count available shell_position shell_peak grid beam_position beam_station raw_shell_position raw_retention feasible_beam_position feasible_beam_station chosen_shell_position grid_shell_position chosen_value grid_peak grid_fraction choice_fraction total_fraction')
end
fprintf('Matched local support, beam choices and station coverage complete.\n')
end
function [peak,at]=groupmax(p,y,id)
peak=zeros(1024,1);at=peak;
for k=1:length(id)
    a=p(k);if y(k)>peak(a),peak(a)=y(k);at(a)=id(k);end
end
end
function report(C,F,X,dest)
meta=[];chosen=[];basis=[];grid=[];scan=[];
for a=1:3
    switch a
        case 1,id=find(C(:,5)==8);
        case 2,id=find(ismember(C(:,5),[7,8]));
        case 3,id=(1:size(F,1))';
    end
    Y=F(id,:);
    for t=[.99 .95 .90]
        [sel,~,values]=fj_station_cover(Y,t);
        chosen=[chosen;repmat([a t],numel(sel),1) sel(:) (sel(:)-1)*360/1024];
        [rec,j]=max(Y(:,sel),[],2);p=reshape(sel(j),[],1);
        rr=sub2ind(size(X),id,p);
        meta=[meta;a numel(id) t values];
        basis=[basis;repmat([a t],numel(id),1) id p X(rr) rec];
    end
    for h=[8 16 32 64]
        stride=1024/h;worst=zeros(stride,2);
        for o=1:stride
            ix=o:stride:1024;R=max(Y(:,ix),[],2);
            [val,w]=min(R);worst(o,:)=[val id(w)];
            scan=[scan;a h o-1 (o-1)*360/1024 val id(w) nnz(R==0)];
        end
        [best,ib]=max(worst(:,1));[low,il]=min(worst(:,1));
        grid=[grid;a h stride worst(1,1) best low ib-1 il-1 median(worst(:,1))];
    end
end
fj_csv(dest,'conditions',C,'case sequence guard law variant position peak')
fj_csv(dest,'cover',meta,'scenario cases threshold lower_size upper_size fraction worst_row columns_relaxed columns_strict borderline')
fj_csv(dest,'selected',chosen,'scenario threshold station angle_deg')
fj_csv(dest,'performance',basis,'scenario threshold case station position fraction')
fj_csv(dest,'grids',grid,'scenario grid phases fixed_fraction best_fraction worst_fraction best_offset worst_offset median_fraction')
fj_csv(dest,'rotation',scan,'scenario grid offset phase_deg fraction worst_case unavailable')
fj_csv(dest,'ratios',[(1:1024)' (0:1023)'*360/1024 F'],"station theta_deg "+strjoin("s"+(1:90),' '))
end
