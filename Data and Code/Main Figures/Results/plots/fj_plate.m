function b=fj_plate(c,id,rows,dy)
if nargin<4,dy=61;end
K=struct('navy','#103B55','D','#006FA8','I','#BA4900','green','#007C69',...
    'red','#AB415D','purple','#78508E','ink','#153142','gray','#657987',...
    'axis','#455F70','panel','#EDF5F8','rule','#B6CCD7','grid','#DAE6EB',...
    'orange','#E49B38','aqua','#57B9AC','pale','#CDE3EB','pink','#F9E6EA','sand','#F9EBD9');
W=190;H=dy*rows+.8;k=72/25.4;nm="Figure_"+string(id);out=fullfile(c.figs,nm);
if ~isfolder(out),mkdir(out);end
f=figure('Visible','off','Name',nm,'NumberTitle','off','Color','white','Renderer','painters',...
    'Units','points','Position',[20 20 W*k H*k],'PaperUnits','points','PaperSize',[W H]*k,...
    'PaperPositionMode','manual','PaperPosition',[0 0 W H]*k,'InvertHardcopy','off','MenuBar','none','ToolBar','none');
font='Times New Roman';
set(f,'DefaultAxesFontName',font,'DefaultTextFontName',font,'DefaultTextFontSize',8.5,...
    'DefaultLineLineWidth',1.15,'DefaultLegendInterpreter','none','DefaultTextInterpreter','none',...
    'DefaultAxesTickLabelInterpreter','none','DefaultAxesFontSize',8.5,'DefaultTextColor',K.ink)
annotation(f,'rectangle',[.0005 .0005 .999 .999],'Color','white','LineWidth',.25,'Tag','Canvas');
source=strings(0,1);j0=0;
data=fullfile(out,'Data');if ~isfolder(data),mkdir(data);end
b=struct('f',f,'c',K,'ax',@axisof,'key',@keys,'data',@savevalues,'panel',@pan,...
    'out',out,'finish',@finish,'read',@read_data,'path',@sourcefile,'line',@curve,'band',@strip,...
    'mark',@mark,'point',k,'W',W,'H',H,'dot',@dots,'range',@interval);
    function a=axisof(letter,col,row,xlab,ylab,opt)
        if nargin<6,opt=[];end
        dims=[16 4 9 13 1];dims(1:numel(opt))=opt;
        x0=max(0,col-1)*96.2+.7;width=92.4;if col==0,width=188.6;end
        y0=H-(row-1)*dy-.5;hi=y0-dims(3);lo=y0-dims(5)*dy+dims(4);
        rect=[x0+dims(1) lo width-dims(1)-dims(2) hi-lo];
        a=axes(f,'Units','points','Position',rect*k,'FontName',font,'FontSize',8.5,...
            'LabelFontSizeMultiplier',1.02,'XColor',K.ink,'YColor',K.ink,'LineWidth',.58,...
            'TickDir','out','TickLength',[.012 .012],'Box','off','Layer','bottom','XGrid','off',...
            'YGrid','on','GridColor',K.grid,'GridAlpha',1,'GridLineStyle','-',...
            'Color','white','TitleFontWeight','normal','Tag',"Panel_"+string(letter));
        if ~isempty(a.Toolbar),a.Toolbar.Visible='off';end
        hold(a,'on');a.XMinorTick='off';a.YMinorTick='off';
        xlabel(a,xlab,'Interpreter','none','FontName',font,'Color',K.ink);
        ylabel(a,ylab,'Interpreter','none','FontName',font,'Color',K.ink);
        setappdata(a,'Panel',[x0,y0,width,dy]);
        if strlength(string(letter))>0,pan(letter,x0,y0);end
    end
    function pan(letter,x0,y0)
        annotation(f,'textbox',[x0/W (y0-6.1)/H 8/W 5.6/H],...
            'String',"("+string(letter)+")",'FitBoxToText','off','Margin',0,...
            'FontWeight','bold','FontName',font,'FontSize',10,'Color',K.navy,'Interpreter','none',...
            'EdgeColor','none','HorizontalAlignment','left','VerticalAlignment','middle','Tag',"Tag_"+string(letter));
    end
    function g=keys(ax,handles,labels,columns)
        p=getappdata(ax,'Panel');if nargin<4,columns=numel(handles);end
        g=legend(ax,handles,labels,'Box','off','Color','none','AutoUpdate','off','FontSize',8.4,...
            'FontName',font,'Interpreter','none','TextColor',K.ink,'Orientation','horizontal',...
            'NumColumns',columns,'Units','points');
        if ~isscalar(columns)||columns<1,error('Check legend columns');end
        g.ItemTokenSize=[17 9];drawnow;
        v=g.Position;
        if v(3)/k>p(3)-7.8, warning('Legend width %.1f mm vs %.1f',v(3)/k,p(3)-7.8);end
        g.Position=[(p(1)+(p(3)+7)/2)*k-v(3)/2,(p(2)-3.5)*k-v(4)/2,v(3:4)];
    end
    function h=curve(ax,x,y,color,style,pt,ix,wide)
        if nargin<5,style='-';end
        if nargin<6,pt='none';end
        if nargin<7,ix=[];end
        if nargin<8,wide=1.15;end
        h=plot(ax,x,y,'LineStyle',style,'Color',color,'LineWidth',wide,'Marker',pt,'MarkerSize',4.25,'MarkerFaceColor','white');
        if ~isempty(ix),h.MarkerIndices=ix;end
    end
    function h=dots(ax,x,y,color,pt,sz,fc)
        if nargin<5,pt='o';end
        if nargin<6,sz=4.35;end
        if nargin<7,fc=color;end
        h=plot(ax,x,y,'LineStyle','none','Color',color,'LineWidth',.9,'Marker',pt,'MarkerSize',sz,'MarkerFaceColor',fc);
    end
    function h=interval(ax,x,lo,hi,col,wide,horizontal)
        if nargin<6,wide=1.2;end
        if nargin<7,horizontal=false;end
        assert(isequal(numel(x),numel(lo),numel(hi))&&all(hi(:)>=lo(:)))
        X=[x(:) x(:)]';Y=[lo(:) hi(:)]';Z=nan(1,numel(x));X=[X;Z];Y=[Y;Z];
        if horizontal,t=X;X=Y;Y=t;end
        h=plot(ax,X(:),Y(:),'-','Color',col,'LineWidth',wide);
    end
    function h=strip(ax,a0,b0,limits,color)
        h=patch(ax,[a0 b0 b0 a0],limits([1 1 2 2]),[1 1 1],'FaceColor',color,'LineStyle','none','Tag','IntervalFill');
    end
    function h=mark(ax,x,y,s,col,align,fs,weight)
        if nargin<6,align='center';end
        if nargin<7,fs=8.5;end
        if nargin<8,weight='normal';end
        h=text(ax,x,y,string(s),'FontName',font,'FontSize',fs,'Color',col,'FontWeight',weight,...
            'Interpreter','none','HorizontalAlignment',align,'VerticalAlignment','middle','Clipping','off');
    end
    function p=sourcefile(rel)
        p=fullfile(c.root,rel);assert(isfile(p),'Missing source %s',p);
        source=unique([source;string(rel)],'stable');
    end
    function values=read_data(rel)
        values=readmatrix(sourcefile(rel),'NumHeaderLines',1);
    end
    function savevalues(key,values,header)
        if nargin<3,header="";end
        fj_csv(data,key,values,header)
        j0=j0+1;
    end
    function finish()
        drawnow
        keepBorders(f)
        drawnow
        stem=fullfile(out,nm);
        savefig(f,stem+".fig",'compact');
        exportgraphics(f,stem+".pdf",'ContentType','vector','BackgroundColor','white')
        if ispc,print(f,stem+".emf",'-dmeta','-vector');end
        live_svg(f,stem+".svg")
        close(f)
        fprintf('%s. %d display tables, %d sources, %.1f by %.1f mm.\n',nm,j0,numel(source),W,H)
    end
end
function keepBorders(f)
for ax=reshape(findall(f,'Type','axes'),1,[])
    patches=findobj(ax,'Tag','IntervalFill');
    if isempty(patches),continue,end
    xl=xlim(ax);yl=ylim(ax);
    for p=reshape(patches,1,[])
        x0=max(xl(1),min(p.XData));x1=min(xl(2),max(p.XData));
        y0=max(yl(1),min(p.YData));y1=min(yl(2),max(p.YData));
        if x1<=x0||y1<=y0,continue,end
        if xl(1)==x0,border(ax,p,[x0 x0],[y0 y1],ax.YColor);end
        if yl(1)==y0,border(ax,p,[x0 x1],[y0 y0],ax.XColor);end
    end
    assert(isequal(xlim(ax),xl)&&isequal(ylim(ax),yl))
end
end
function border(ax,p,x,y,col)
h=line(ax,x,y,'LineStyle','-','LineWidth',ax.LineWidth,'Color',col,...
    'Tag','AxisRule','Clipping','off','HitTest','off','PickableParts','none');
ch=ax.Children;ch(ch==h)=[];i=find(ch==p);
ax.Children=[ch(1:i-1);h;ch(i:end)];
h.HandleVisibility='off';
end
function live_svg(h,file)
axes0=findall(h,'type','axes');prior=cell(0,3);labels=strings(0,1);
for j=1:numel(axes0)
    a=axes0(j);
    for field=["XTickLabel","YTickLabel"]
        q=a.(field);s=string(q);ix=contains(s,"−");
        if ~any(ix,'all'),continue,end
        labels=[labels;s(ix(:))];
        prior(end+1,:)={a,field,q};
        a.(field)=replace(s,"−","=");
    end
end
if isempty(labels),print(h,file,'-dsvg','-vector');return,end
tmp=string(tempname(fileparts(file)))+".svg";
guard=onCleanup(@()reset_axes(prior,tmp));
drawnow;print(h,tmp,'-dsvg','-vector')
buf=fileread(tmp,'Encoding','UTF-8');
for x=unique(labels(:))'
    trueLabel=">"+x+"</text";placeholder=replace(trueLabel,"−","=");
    assert(count(buf,placeholder)==nnz(x==labels),'Unexpected SVG text grouping at %s',x)
    buf=replace(buf,placeholder,trueLabel);
end
fd=fopen(file,'wb');assert(fd>0)
fcloseGuard=onCleanup(@()fclose(fd));
bytes=unicode2native(char(buf),'UTF-8');assert(fwrite(fd,bytes,'uint8')==numel(bytes))
end
function reset_axes(prior,tmp)
for j=1:size(prior,1)
    a=prior{j,1};a.(prior{j,2})=prior{j,3};
end
if isfile(tmp),delete(tmp);end
end
