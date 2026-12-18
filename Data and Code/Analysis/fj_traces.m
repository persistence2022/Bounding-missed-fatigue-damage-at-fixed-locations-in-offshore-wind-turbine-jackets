function fj_traces(c,selector)
if nargin<2,selector="";end
demo=selector=="demo";tags=["T","W","R"];
if demo
    c.out=fullfile(c.record,'pilot');tags="pilot";
else
    meta=readtable(fullfile(c.data,'operating','states.csv'),'TextType','string','VariableNamingRule','preserve');
    meta=meta(meta.window=="retained",:);
    evfile=fullfile(c.data,'operating','excursions.csv');ev=table;
    if isfile(evfile),ev=readtable(evfile,'TextType','string','VariableNamingRule','preserve');end
end
F=fj_section(c.data);base=fullfile(c.out,'synchronous');
if ~isfolder(base),mkdir(base);end
g0=64;if demo,g0=32;end
phi=0:45:315;V=[ones(1,8);cosd(phi);sind(phi)];C=F.eff(:,:,16);
fj_csv(base,'section_matrix',[(1:3)' C F.sec(:,:,16) F.nom(:,:,16)],...
    'row eff_Fx eff_Fy eff_Fz eff_Mx eff_My eff_Mz local_Fx local_Fy local_Fz local_Mx local_My local_Mz nominal_Fx nominal_Fy nominal_Fz nominal_Mx nominal_My nominal_Mz')
fj_csv(base,'support_vectors',[(1:8)' phi' (V'*C)],'point angle_deg Fx Fy Fz Mx My Mz')
fj_csv(base,'geometry',[(1:60)' F.key F.crown F.quad F.normal F.dim],'section joint member side zero_X zero_Y zero_Z quarter_X quarter_Y quarter_Z axis_X axis_Y axis_Z D_m t_m A_m2 W_m3 thickness_gain adjacent_m')
for tag=tags
    t0=tic;out=fullfile(base,tag);keys=["I","D"];
    sites=[];Y=cell(2,1);Q=Y;
    for path=1:2
        d=fj_cases(c,tag+"_"+keys(path));assert(d.g==g0)
        b=load(fullfile(d.dest,'reference.mat'),'Q','Y','t');Q{path}=b.Q;Y{path}=b.Y;
        e=fj_key(c,d);assert(isequal(b.t.counts,e.counts))
        sets={1:60,15:18,16};scope=[0,61,16];normal=ceil((1:60*g0)'/g0);
        for k=1:3
            use=find(ismember(normal,sets{k}));
            for law=1:3
                [v,h]=max(b.Y(use,law+2));i=use(h);
                sites=[sites;path law scope(k) i normal(i) mod(i-1,g0)*360/g0 v];
            end
        end
    end
    fj_csv(out,'records',d.jobs);fj_csv(out,'critical',sites,'path law scope position section angle_deg annual')
    n=d.nr;total=zeros(2,8,3);books=[];cnames=strings(n,4);trigger=cell(n,1);reg=zeros(n,6);
    for r=1:n
        rec=d.jobs.record(r);series=d.jobs.series(r);name=series+"_"+rec;
        a=fj_binary(d.files(r),F,demo);m=length(a.t);
        mask=false(m,4);
        if demo
            mask(10:21,1)=true;mask(25:39,2)=true;
        else
            mr=meta(meta.series==series&meta.record==rec,:);assert(height(mr)==1&&mr.samples==m)
            if height(ev)
                events=ev(ev.series==series&ev.record==rec,:);
                for j=1:height(events)
                    h=round(1+100*([events.first(j) events.last(j)]-100));
                    assert(h(2)-h(1)+1==events.samples(j) && h(1)>=1 && h(2)<=m)
                    z=find(events.indicator(j)==["angle","mach"]);assert(isscalar(z));mask(h(1):h(2),z)=true;
                end
            end
            assert(all(sum(mask(:,1:2),1)==[mr.angle_samples mr.mach_samples]))
            assert(all(mask(:,2)==(a.mach>.3)))
        end
        mask(:,3)=any(mask(:,1:2),2);mask(:,4)=movmax(mask(:,1),[500 500])>0;
        record=struct('t',a.t,'env',a.env,'I',a.I,'cuts_D',a.J6,'mask',mask,...
            'mach',a.mach,'members',F.slots(1:6,2)','side',F.slots(1:6,3)','angles',phi,...
            'M26_thickness_gain',F.dim(16,5),'series',series,'record',rec,'weight',d.w(r));
        record.cuts_I=zeros(m,6,6);
        for k=1:6,record.cuts_I(:,:,k)=a.I*F.H(:,:,k)';end
        X={fj_project(a.I,F.He),a.X};note=[];ledgers={};count=0;worst=0;maxdiff=0;
        for path=1:2
            j26=record.("cuts_"+keys(path));j26=j26(:,:,1);x=j26*C';
            v=norm(x-X{path}(:,:,16),'fro')/norm(x,'fro');assert(v<1e-9);maxdiff=max(maxdiff,v);
            record.("nominal_"+keys(path))=j26*F.nom(:,:,16)';
            record.("local_"+keys(path))=j26*F.sec(:,:,16)';
            record.("effective_"+keys(path))=x*V;
            pos=15*g0+1+(0:7)*g0/8;chosen=sites(sites(:,1)==path,:);
            ids=union(pos(:),chosen(:,4));
            for i=reshape(ids,1,[])
                j=ceil(i/g0);t=mod(i-1,g0)*360/g0;
                y=X{path}(:,:,j)*[1;cosd(t);sind(t)];
                [cc,dm,hits]=fj_time_windows(y,a.t,mask);
                dv=sum(dm,1);gap=max(abs(dv./Q{path}(i,3:5,r)-1));worst=max(worst,gap);assert(gap<1e-7)
                point=find(pos==i);
                if ~isempty(point)
                    total(path,point,:)=total(path,point,:)+d.w(r)*reshape(dv,1,1,3);
                    books=[books;r path point i d.w(r) sum(cc(:,1)) dv d.w(r)*dv];
                    ledgers{end+1,1}=[repmat([path point],size(cc,1),1) cc dm];
                    count=count+size(cc,1);
                end
                for h=reshape(find(chosen(:,4)==i),1,[])
                    law=chosen(h,2);z=dm(:,law);[p,l]=max(z);
                    for group=1:4
                        hit=hits(:,:,group);masses=z'*hit;
                        note=[note;r chosen(h,1:4) group d.w(r) mean(mask(:,group)) sum(z) masses sum(z)*d.w(r) ...
                            d.w(r)*masses p/sum(z) cc(l,4:5) hit(l,:)];
                    end
                end
            end
        end
        trigger{r}=note;
        payload=vertcat(ledgers{:});
        if tag~="R"
            folder=fullfile(out,'histories');if ~isfolder(folder),mkdir(folder);end
            dest=fullfile(folder,name+".mat");save(dest,'record','-v7')
            fld=fullfile(out,'cycles');fj_csv(fld,name,payload,...
                'path point count range_MPa mean_MPa start_s finish_s air cp free')
            dst=fullfile(fld,name+".csv");u=load(dest,'record');assert(isequal(record,u.record))
            rows=readmatrix(dst,'NumHeaderLines',1);
            assert(max(abs(rows-payload)./max(1,abs(payload)),[],'all')<1e-13)
            cnames(r,:)=[name fj_hash(d.files(r)) fj_hash(dest) fj_hash(dst)];
        end
        reg(r,:)=[r m count worst maxdiff nnz(mask(:,3))];
        fprintf('Trace %s. %s, %d/%d, %d cycle rows, check %.2g.\n',tag,name,r,n,count,worst)
    end
    if tag~="R",fj_csv(out,'hashes',array2table(cnames,'VariableNames',{'pair','source','mat','cycles'}));end
    annual=zeros(48,7);
    for path=1:2
        for e=1:3
            idx=((path-1)*3+e-1)*8+(1:8);
            reference=Y{path}(pos,2+e);y=reshape(total(path,:,e),8,1);
            assert(max(abs(y./reference-1))<1e-7)
            annual(idx,:)=[repmat([path e],8,1) (1:8)' phi' y reference y./reference-1];
        end
    end
    fj_csv(out,'annual',annual,'path law point angle_deg weighted_cycles direct relative')
    fj_csv(out,'record_damage',books,'slot path point position weight count air cp free weighted_air weighted_cp weighted_free')
    fj_csv(out,'checks',reg,'slot samples cycle_rows largest_relative section_check either')
    M=vertcat(trigger{:});
    fj_csv(out,'overlap',M,'slot path law scope position mask weight time_fraction total endpoint both span annual weighted_endpoint weighted_both weighted_span max_share first_s last_s max_endpoint max_both max_span')
    summary=[];
    for y=sites'
        for k=1:4
            I=all(M(:,2:5)==y(1:4)',2)&M(:,6)==k;assert(nnz(I)==n)
            value=sum(M(I,13));assert(abs(value/y(7)-1)<1e-7)
            v=sum(M(I,14:16),1)/value;
            assert(v(2)<=v(1)+1e-12&&v(1)<=v(3)+1e-12&&v(3)<1+1e-10)
            summary=[summary;y(1:4)' k value sum(M(I,7).*M(I,8))/sum(d.w) v nnz(M(I,8)) sum(M(I&M(:,8)>0,13))/value];
        end
    end
    fj_csv(out,'time_association',summary,'path law scope position mask annual exposure endpoint both span affected_records mass_affected_records')
    fprintf('Completed synchronized %s in %.2f s.\n',tag,toc(t0))
end
end
