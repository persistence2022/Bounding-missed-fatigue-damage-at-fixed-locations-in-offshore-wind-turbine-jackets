function fj_space(c,selector)
if nargin<2,selector="";end
if selector=="test",fj_space_test(c);return,end
tag=["bare","wall","table","full","X"];demo=selector=="demo";
if demo,tag="full";elseif selector~="",tag=selector;end
for name=tag
    started=tic;g=64;
    if name=="X"
        f=fj_xframe(c.data,1);H=f.He;groups=num2cell(1:128);
    else
        f=fj_section(c.data);groups=[num2cell(1:60),{[46 47]}];
        switch name
            case "bare",H=f.H0;
            case "wall",H=f.H0.*reshape(f.dim(:,5),1,1,[]);
            case "table",H=f.H3;
            case "full",H=f.He;
            otherwise,error('Unknown transfer %s',name)
        end
    end
    out=fullfile(c.out,'space',name);
    if demo,g=16;groups={16,46,[46 47]};out=fullfile(c.record,'pilot','space',name);end
    a=reshape(permute(H,[1 3 2]),[],6);
    fj_csv(out,'rows',[repelem((1:size(H,3))',3) repmat((1:3)',size(H,3),1) a],...
        'section component Fx Fy Fz Mx My Mz')
    count=numel(groups);details=cell(count,1);weights=details;loads=details;summary=details;
    tmp=fullfile(c.cache,'space');if ~isfolder(tmp),mkdir(tmp);end
    code=fj_codekey(c,["fj_spacegauge.m","fj_dilation.m","fj_space.m"]);basis=fj_hash(fullfile(out,'rows.csv'));
    for k=1:count
        pick=groups{k};pcode=pick(1);if numel(pick)>1,pcode=61;end
        key=fj_hash(code+"|"+basis+"|"+string(g)+"|"+string(mat2str(pick)),"text");
        path=fullfile(tmp,key);ok=false;step=tic;
        if isfile(path+".json") && isfile(path+".mat")
            info=jsondecode(fileread(path+".json"));
            if string(info.sha)==fj_hash(path+".mat")
                q=load(path+".mat",'L','W','V','U','id');assert(q.id==key)
                L=q.L;W=q.W;V=q.V;U=q.U;ok=true;
            end
        end
        if ~ok
            [L,W,V,U]=fj_spacegauge(H,pick,g);id=key;
            save(path+".mat",'L','W','V','U','id','-v7')
            fj_json(path+".json",struct('code',code,'basis',basis,'group',pick,'sha',fj_hash(path+".mat"),'elapsed',toc(step)))
        end
        details{k}=[repmat(pcode,size(L,1),1) L];weights{k}=[repmat(pcode,size(W,1),1) W];
        loads{k}=[repmat(pcode,size(V,1),1) V];summary{k}=[pcode U];
        if mod(k,10)==0||k==count||demo
            fprintf('%s %d/%d. Gauge [%.8g,%.8g]. Elapsed %.2f s.\n',name,k,count,U(3),U(4),toc(started))
        end
    end
    fj_csv(out,'positions',vertcat(details{:}),'group position section theta_deg lower upper l1 residual guard continuous_lower continuous_end coefficients LPs')
    fj_csv(out,'weights',vertcat(weights{:}),'group position opponent coefficient')
    fj_csv(out,'load',vertcat(loads{:}),'group position Fx_N Fy_N Fz_N Mx_Nm My_Nm Mz_Nm')
    tab=vertcat(summary{:});
    fj_csv(out,'sections',tab,'group grid size lower upper at_lower at_upper continuous_lower continuous_upper continuous_witness threshold bound continuous_bound grid_state continuous_state LPs reused pool inv_norm')
    fj_json(fullfile(out,'model.json'),struct('rows',basis,'code',code,'elapsed',toc(started),'groups',count,'at_grid',triplet(tab(:,14)),...
        'continuous',triplet(tab(:,15)),'guard',1e-8))
end
end
function x=triplet(v)
x=struct('excluded',nnz(v>0),'constructive',nnz(v<0),'open',nnz(v==0));
end
