from native import *
import xlsxwriter
from io import BytesIO
from pptx.enum.chart import XL_CHART_TYPE
from pptx.chart.data import XyChartData
from xlsxwriter.utility import xl_col_to_name

def xy_workbook(profiles,series,r0):
    f=BytesIO()
    wb=xlsxwriter.Workbook(f,{'in_memory':True})
    wb.set_properties({'title':'Annual dynamic damage at two brace ends','author':'','comments':''})
    wb.set_calc_mode('auto')
    def fmt(**kw):return wb.add_format(dict(font_name=FACE,font_size=12,**kw))
    txt=fmt(font_color=INK);hdr=fmt(bold=True,font_color=WHT,bg_color=INK)
    headB=fmt(bold=True,font_color=WHT,bg_color=B)
    headO=fmt(bold=True,font_color=WHT,bg_color=O)
    num=fmt(num_format='0.0000',font_color=INK)
    idx=fmt(num_format='0',font_color=SLATE)
    ang=fmt(num_format='0.000"°"',font_color=INK)
    dp=wb.add_worksheet('Damage')
    dp.hide_gridlines(2);dp.freeze_panes(1,1);dp.set_row(0,25)
    dp.set_column('A:A',15,ang);dp.set_column('B:C',20,num);dp.set_column('D:E',16,idx)
    dp.set_column('F:F',3);dp.set_column('G:G',30,txt);dp.set_column('H:H',18,num)
    for i,(k,st)in enumerate(zip(['Local angle','J14–M58','J6–M36','M58 index','M36 index'],[hdr,headB,headO,headB,headO])):dp.write(0,i,k,st)
    for i,(aa,bb)in enumerate(zip(profiles['58'],profiles['36'],strict=True)):
        dp.write_row(i+1,0,[aa[1],aa[2],bb[2],aa[0],bb[0]])
    dp.write(0,6,'Annual damage in air',hdr);dp.write(0,7,'Value',hdr)
    dp.write(1,6,'Inner radius offset',txt);dp.write_number(1,7,r0,num)
    dp.write(2,6,'Dynamic peak',txt);dp.write_formula(2,7,'=MAX(B2:B65)',num,max(x[2]for x in profiles['58']))
    dp.write(3,6,'At the static choice',txt);dp.write_formula(3,7,'=C65',num,profiles['36'][-1][2])
    dp.write(4,6,'Fraction missed',txt);dp.write_formula(4,7,'=1-H4/H3',fmt(num_format='0.0000%',font_color=O,bold=True),1-profiles['36'][-1][2]/max(x[2]for x in profiles['58']))
    for i,t in enumerate(['Each row is one local angle.','Both columns use dynamic transfer.','The air curve uses equal shares within each state.','The polar radius starts at the tube rim.','Zero degrees is local to each brace end.','The last plot point closes each profile.']):dp.write(7+i,6,t,txt)
    sh=wb.add_worksheet('Plot')
    sh.freeze_panes(1,0);sh.hide_gridlines(2);sh.set_row(0,24)
    for k,(title,m,style,source,coordinates,_,_) in enumerate(series):
        col='C' if m==36 else 'B';h=headO if m==36 else headB
        sh.set_column(k*2,k*2,15,num);sh.set_column(k*2+1,k*2+1,29,num)
        sh.write(0,2*k,'Horizontal',h);sh.write(0,2*k+1,title,h)
        for j,((i,val),(x,y))in enumerate(zip(source,coordinates,strict=True),1):
            urow=i+2
            expr='(Damage!$H$2+Damage!$%s$%d)'%(col,urow) if val else 'Damage!$H$2'
            for axis,fun,n in [(0,'COS',x),(1,'SIN',y)]:
                sh.write_formula(j,2*k+axis,'=%s*%s(RADIANS(Damage!$A$%d))'%(expr,fun,urow),num,n)
    wb.close()
    return f.getvalue()

def chart_object(c,d,cx,cy,unit,zero,horizontal):
    profiles=d['profiles'];r0=zero/unit
    series=[]
    def new_series(name,m,mode,tint,width):
        if mode=='spokes':seq=[(j,inc)for j in range(64) for inc in [0,1,0]]+[(0,0)]
        elif mode=='curve':seq=[(k%64,1)for k in range(65)]
        else:seq=[(max(range(64),key=lambda j:profiles[str(m)][j][2]),1)]
        xy=[]
        for k,inc in seq:
            _,a,dam,_=profiles[str(m)][k]
            rad=r0+dam*inc;xy.append((rad*cos(radians(a)),rad*sin(radians(a))))
        series.append((name,m,mode,seq,xy,tint,width))
    new_series('M58 samples',58,'spokes','7DBFD8',5.65)
    new_series('M36 samples',36,'spokes','F09D5F',5.15)
    new_series('J14–M58 profile',58,'curve',B,3.7)
    new_series('J6–M36 profile',36,'curve',O,3.6)
    new_series('Dynamic peak',58,'point',B,22.5)
    new_series('Static choice',36,'point',O,11.2)
    cc=XyChartData()
    for name,m,mode,seq,xy,col,wd in series:
        sr=cc.add_series(name)
        for x,y in xy:sr.add_data_point(x,y)
    ct=c.objects.add_chart(XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS,u(cx-horizontal),u(cy-horizontal),u(2*horizontal),u(2*horizontal),cc)
    ct.name='Annual damage by angle'
    ct._element.find('.//'+P+'cNvPr').set('descr','Dynamic annual fatigue damage in air at the 64 local angles of J14 on M58 and J6 on M36. The inner circle is zero.')
    ch=ct.chart;ch.has_legend=False;ch.has_title=False
    ch.font.name=FACE;ch.font.size=u(18)
    plot=ch._chartSpace.find(C+'chart').find(C+'plotArea')
    def fillline(node,col,wd=1):
        ln=et.SubElement(node,A+'ln',w=str(u(wd)),cap='rnd')
        if col:et.SubElement(et.SubElement(ln,A+'solidFill'),A+'srgbClr',val=col)
        else:et.SubElement(ln,A+'noFill')
        et.SubElement(ln,A+'round')
    layout=et.Element(C+'layout');plot.insert(0,layout)
    manual=et.SubElement(layout,C+'manualLayout')
    for k,v in [('layoutTarget','inner'),('xMode','edge'),('yMode','edge'),('wMode','factor'),('hMode','factor'),('x',0),('y',0),('w',1),('h',1)]:et.SubElement(manual,C+k,val=str(v))
    for i,ax in enumerate(plot.findall(C+'valAx')):
        for kk in ['majorGridlines','minorGridlines']:
            q=ax.find(C+kk)
            if q is not None:ax.remove(q)
        sc=ax.find(C+'scaling')
        ax.find(C+'delete').set('val','1')
        for nm in ('majorTickMark','minorTickMark','tickLblPos'):ax.find(C+nm).set('val','none')
        for key,v in [('max',horizontal/unit),('min',-horizontal/unit)]:et.SubElement(sc,C+key,val=str(v))
    for a,b in [('-2128940872','700001'),('-2129643912','700002')]:
        for n in plot.iter():
            if n.get('val')==a:n.set('val',b)
    for i,(sr,item)in enumerate(zip(plot.findall('.//'+C+'ser'),series,strict=True)):
        title,m,mode,seq,xy,col,wd=item
        refx=xl_col_to_name(2*i);refy=xl_col_to_name(2*i+1)
        sr.find('./'+C+'tx/'+C+'strRef/'+C+'f').text='Plot!$'+refy+'$1'
        for tg,letter in [('xVal',refx),('yVal',refy)]:sr.find(C+tg+'/'+C+'numRef/'+C+'f').text='Plot!$%s$2:$%s$%d'%(letter,letter,len(xy)+1)
        sp=et.Element(C+'spPr');marker=sr.find(C+'marker')
        sr.insert(list(sr).index(marker),sp)
        if mode!='point':fillline(sp,col,wd)
        else:
            fillline(sp,None)
            marker.find(C+'symbol').set('val','diamond' if m==58 else 'circle')
            et.SubElement(marker,C+'size',val=str(round(S*wd)))
            mp=et.SubElement(marker,C+'spPr')
            et.SubElement(et.SubElement(mp,A+'solidFill'),A+'srgbClr',val=col)
            fillline(mp,WHT,2.5)
    for root in [plot,ch._chartSpace]:
        fg=et.Element(C+'spPr');et.SubElement(fg,A+'noFill');fillline(fg,None)
        if root==plot:root.append(fg)
        else:root.insert(list(root).index(root.find(C+'txPr')),fg)
    ch._chartSpace.find(C+'chart').find(C+'plotVisOnly').set('val','0')
    ch.part.chart_workbook.update_from_xlsx_blob(xy_workbook(profiles,series,r0))
    c.layout['chart']=dict(centre=[cx,cy],unit=unit,zero=zero,r=horizontal,series=[dict(name=n,colour=col,width=wd,n=len(xy))for n,m,mode,seq,xy,col,wd in series])
    c.chart=ch
