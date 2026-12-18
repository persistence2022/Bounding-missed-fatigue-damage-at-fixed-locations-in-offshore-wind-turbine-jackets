function fj_angles(c,selector)
if nargin<2,selector="";end
demo=selector=="demo";cohort=["T","R","W"];
root=fullfile(c.out,'angles');
if demo,c.out=fullfile(c.record,'pilot');cohort="pilot";root=fullfile(c.out,'angles');end
if ~demo && selector~="",cohort=selector;end
f=fj_section(c.data);baseline=readmatrix(fullfile(c.data,'legacy','point.csv'),'NumHeaderLines',1);
for tag=cohort
    out=fullfile(root,tag);legacy=[];j6=[];compare=[];summary=[];grouped=[];
    for path=1:2
        kind=["I","D"];d=fj_cases(c,tag+"_"+kind(path));g=d.g;
        a=load(fullfile(d.dest,'reference.mat'),'Q','Y','t');
        state=fj_key(c,d);assert(isequal(state.counts,a.t.counts))
        Y=a.Y;Q=a.Q;G=readmatrix(fullfile(d.dest,'continuous','sections.csv'),'NumHeaderLines',1);
        n=size(Y,1);sec=ceil((1:n)'/g);th=mod((1:n)'-1,g)*360/g;
        for e=1:3
            l=e+2;v=Y(:,l);bb=G(G(:,2)==e,:);
            assert(isequal(bb(:,1),(1:60)'))
            for s=0:61
                if s==0,scope=1:60;elseif s==61,scope=15:18;else,scope=s;end
                ix=find(ismember(sec,scope));[high,h]=max(v(ix));h=ix(h);
                [lo,t]=max(bb(scope,3));ub=max(bb(scope,4));z=scope(t);
                assert(high<=lo*(1+1e-8)&&lo<=ub*(1+1e-10))
                for k=2.^(3:round(log2(g)))
                    sub=ix(mod(ix-1,g/k)==0);[val,j]=max(v(sub));j=sub(j);
                    y=max(v(sec==sec(j)));
                    summary=[summary;path e s k j sec(j) th(j) val h high 1-val/high 1-y/high (y-val)/high ...
                        z bb(z,5) lo ub max(0,1-val/lo) max(0,1-val/ub)];
                end
            end
            for site=f.hj
                member=f.key(site,2);ix=find(sec==site & mod((1:n)'-1,g/8)==0);
                [p,t]=max(v(ix));h=ix(t);legacy0=nan(8,1);
                if ~demo
                    old=baseline(baseline(:,1)==path&baseline(:,2)==member&baseline(:,3)==e,:);
                    old=sortrows(old,4);assert(isequal(old(:,4),(1:8)')&&isequal(old(:,5),th(ix)))
                    legacy0=old(:,6);
                    [a0,t0]=max(legacy0);
                    legacy=[legacy;path e member t0 a0 t p p/a0 v(ix(t0))/a0 legacy0(t)/p];
                end
                j6=[j6;repmat([path e site member],8,1) (1:8)' ix th(ix) v(ix) v(ix)/p legacy0 v(ix)./legacy0];
                if site~=16,continue,end
                raw=reshape(Q(ix,l,:),8,[]);peak=max(raw,[],1);
                for r=unique(d.jobs.group(:))'
                    in=find(d.jobs.group==r);w=d.w(in);
                    fixed=raw(:,in)*w;peak0=peak(in)*w;[m,k]=max(fixed);
                    grouped=[grouped;path e r numel(in) sum(w) k m peak0 fixed(t) fixed(t)/p fixed(3) fixed(4) peak0-m];
                end
                max8=peak*d.w;same=v(h);
                pool=squeeze(sum(Q(ix,9:10,:).*reshape(d.w,1,1,[]),3));
                share=nan;if e<3,share=pool(t,e)/p;end
                compare=[compare;path e member t th(h) same v(ix(3)) v(ix(4)) share max8 max8/p sum(abs(raw(t,:)-peak)<1e-10.*peak) ...
                    bb(site,3:7) max(0,1-same/bb(site,3)) max(0,1-same/bb(site,4))];
            end
        end
    end
    fj_csv(out,'nested',summary,'path law scope grid position section angle_deg value full_position full_peak loss end_loss angle_loss refined_section refined_angle_deg lower upper loss_low loss_high')
    fj_csv(out,'J6',j6,'path law section member point position angle_deg value retained legacy_annual ratio_to_legacy')
    if ~demo,fj_csv(out,'legacy',legacy,'path law member old_point old_peak new_point new_peak ratio new_at_old_ratio old_at_new_ratio');end
    fj_csv(out,'M26',compare,'path law member point angle_deg annual P3 P4 above_fraction moving moving_ratio n_matched lower upper best_deg residual grid loss_low loss_high')
    fj_csv(out,'M26_groups',grouped,'path law group n exposure point group_best moving at_annual share P3 P4 moving_bias')
    for path=1:2
        for e=1:3
            t=grouped(grouped(:,1)==path & grouped(:,2)==e,:);
            assert(abs(sum(t(:,10))-1)<1e-10)
        end
    end
end
end
