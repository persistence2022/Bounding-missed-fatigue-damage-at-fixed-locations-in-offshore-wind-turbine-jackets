function fj_ablation(c,selector)
if nargin<2 || (isscalar(selector)&&selector==""),selector=["R","W","T"];
elseif isscalar(selector) && selector=="demo"
    c.out=fullfile(c.record,'pilot');c.cache=fullfile(c.cache,'pilot');selector="pilot";
elseif isscalar(selector) && selector=="test",unit_test();return
end
for tag=reshape(selector,1,[])
    root=fullfile(c.out,'mapping',tag);comp=[];nominal=[];Y=cell(2,1);
    for p=1:2
        label=["I","D"];d=fj_cases(c,tag+"_"+label(p));out=fullfile(root,label(p));
        [V,Y{p},L]=fj_mapcount(c,d);g=d.g;
        tab=Y{p};n=size(tab,1);
        fj_csv(out,"time",L,'slot reused reconstruction_error scaled_range_error seconds')
        fj_csv(out,"annual",[(1:n)' reshape(tab,n,12)],...
            'position bare_air bare_cp bare_free wall_air wall_cp wall_free table_air table_cp table_free full_air full_cp full_free')
        rec=cell(d.nr,1);
        for r=1:d.nr
            rec{r}=[(1:n)' repmat(r,n,1) reshape(V(:,:,:,r),n,12)];
        end
        fj_csv(out,"record_values",vertcat(rec{:}),...
            'position slot bare_air bare_cp bare_free wall_air wall_cp wall_free table_air table_cp table_free full_air full_cp full_free')
        clear V rec
        [S,Q]=fj_restore(c,d.name);check=sum(Q(:,3:5,:).*reshape(d.w,1,1,[]),3);
        assert(max(abs(check./tab(:,:,4)-1),[],'all')<1e-9)
        radii=[];targets=[];
        for e=1:3
            [rr,mask]=fj_endmargin(S,tab(:,:,4),d.w,g,e);
            radii=[radii;rr];targets=[targets;repmat(e,numel(mask),1) mask];
        end
        clear Q S
        fj_csv(out,'end_margin',radii,'law winner runner peak second section next_section power_lower power_upper lower upper own_angle_index next_angle_index first_section boundary_peak gap incumbent_count outside_count')
        fj_csv(out,'targets',targets,'law position')
    end
    for p=1:2
        for e=1:3
            list=zeros(4,13);
            for u=1:4
                ref=Y{p}(:,e,u);sel=Y{3-p}(:,e,u);
                [top,i]=max(ref);[pk,k]=max(sel);
                own=ceil(i/g);proxy=ceil(k/g);[un,v]=max(ref((proxy-1)*g+(1:g)));
                anytie=find(sel>=pk*(1-1e-10));
                list(u,:)=[i k own proxy top pk ref(k) un 1-ref(k)/top 1-un/top (un-ref(k))/top numel(anytie) (proxy-1)*g+v];
                assert(abs(list(u,9)-sum(list(u,10:11)))<1e-12)
                for j=1:60
                    id=(j-1)*g+(1:g);[w,h]=max(ref(id));
                    nominal=[nominal;p e u j w id(h) w/top];
                end
            end
            comp=[comp;repmat([p e],4,1) (1:4)' [0;0;1;1] [0;1;0;1] list];
        end
    end
    dif=[];
    for p=1:2
        for e=1:3
            z=comp(comp(:,1)==p&comp(:,2)==e,14);
            dif=[dif;p e z' z(3)-z(1) z(4)-z(2) z(2)-z(1) z(4)-z(3) z(4)-z(3)-z(2)+z(1)];
        end
    end
    fj_csv(root,"transfer",comp,'reference law option stress_coeff thickness winner chosen winning_end chosen_end peak other_peak at_chosen end_max loss end_loss angle_loss tied end_position')
    fj_csv(root,"effects",dif,'reference law bare wall table full coeff_effect_bare coeff_effect_wall wall_effect_bare wall_effect_table interaction')
    fj_csv(root,"ends",nominal,'path law option section annual_peak position retained')
    fprintf('Path ablation %s. Full losses for D from I %.6g %.6g %.6g.\n',tag,dif(4:6,6))
end
end
function unit_test()
S={ [5,1];[4,1];[1,1];[2,1] };w=1;g=2;Y=zeros(4,3);
for i=1:4
    r=S{i}(1,1);Y(i,:)=[r^5/10^16.13,r^5/10^16.13,r^3/10^12.03];
end
for e=1:3
    [z,~]=fj_endmargin(S,Y,w,g,e);
    assert(abs(z(11)-3/7)<1e-10 && z(12)==1 && z(13)==4)
end
S{4}=S{1};Y(4,:)=Y(1,:);
for e=1:3
    [z,~]=fj_endmargin(S,Y,w,g,e);assert(z(11)==0)
end
fprintf('All three end margins match the analytic tie and the exact scaling example.\n')
end
