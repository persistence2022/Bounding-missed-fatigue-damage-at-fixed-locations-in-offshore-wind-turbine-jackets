import math,sys,os,json,zipfile,re
from pathlib import Path
from math import sin,cos,radians,hypot
from copy import deepcopy
from pptx import Presentation
from pptx.util import Pt
from pptx.enum.shapes import MSO_SHAPE as SH,MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN,MSO_AUTO_SIZE,MSO_ANCHOR
from pptx.dml.color import RGBColor
from lxml import etree as et
from pptx.oxml.ns import qn
from collections import Counter

FACE='Times New Roman'
INK='092F49'
SLATE='35576C'
MUTED='496B7D'
LIGHT='A9C2CD'
ICE='DCEBF0'
WHT='FFFFFF'
B='006FA8'
B2='0097BF'
O='B94907'
G='007B69'
FIRE='C85114'
TUBE='25485E'
HUES={36:O,58:B,31:G}
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'
P='{http://schemas.openxmlformats.org/presentationml/2006/main}'
M='{http://schemas.openxmlformats.org/officeDocument/2006/math}'
C='{http://schemas.openxmlformats.org/drawingml/2006/chart}'
MC='{http://schemas.openxmlformats.org/markup-compatibility/2006}'
A14='{http://schemas.microsoft.com/office/drawing/2010/main}'
WIDTH,HEIGHT=1800,720
S=0.60
def u(z):return Pt(z*S)
def rgb(s):return RGBColor.from_string(s)
def mix(a,b,f):
    return ''.join('%02X'%round((1-f)*int(a[i:i+2],16)+f*int(b[i:i+2],16))for i in (0,2,4))
def at(cx,cy,r,degree):
    ang=radians(degree)
    return cx+r*cos(ang),cy-r*sin(ang)
def format_shape(s,label):
    s.name=label

    for t in list(s._element):
        if t.tag==P+'style':s._element.remove(t)
    return s
def brush(s,color):
    if color:s.fill.solid();s.fill.fore_color.rgb=rgb(color)
    else:s.fill.background()
def pen(s,color,width=1,rounded=False,dash=None,arrow=False,both=False):
    if not color:
        s.line.fill.background();return
    s.line.color.rgb=rgb(color)
    s.line.width=u(width)
    ln=s._element.find('.//'+A+'ln')
    ln.set('cap','rnd' if rounded else 'flat')
    if dash:
        style=ln.find(A+'prstDash')
        if style is None:style=et.SubElement(ln,A+'prstDash')
        style.set('val',dash)
    if arrow:
        if both:et.SubElement(ln,A+'headEnd',type='triangle',w='med',len='med')
        et.SubElement(ln,A+'tailEnd',type='triangle',w='med',len='med')

class Canvas:
    def __init__(self,template):
        standalone=template.suffix.lower()=='.xml'
        self.deck=Presentation(None if standalone else template)
        if standalone:
            self.deck.slides.add_slide(self.deck.slide_layouts[6])
            for master in self.deck.slide_masters:
                for layout in [master]+list(master.slide_layouts):
                    for ph in list(layout.placeholders):
                        item=ph._element
                        item.getparent().remove(item)
        self.deck.slide_width=u(WIDTH);self.deck.slide_height=u(HEIGHT)
        self.s=self.deck.slides[0]
        self.top=self.s.shapes
        tree=self.top._spTree
        self.eq=et.parse(str(template)).getroot()if standalone else deepcopy(tree.find(MC+'AlternateContent'))
        if self.eq is None:raise ValueError('The editable source equation is required')
        for e in list(tree):
            if e.tag not in [P+'nvGrpSpPr',P+'grpSpPr']:tree.remove(e)
        for rid,rel in list(self.s.part.rels.items()):
            if rel.reltype.endswith('/chart'):self.s.part.drop_rel(rid)
        self.top.turbo_add_enabled=True
        self.s._element.find(P+'cSld').set('name','Fixed points for offshore jacket fatigue')
        self.gr=None;self.name=None;self.names=Counter()
        self.arrow_names=[];self.txt=[];self.boxes={}
        self.chart=None;self.layout={}
    def start(self,name):
        self.close()
        self.gr=self.top.add_group_shape()
        self.gr.name=name
        self.gr.shapes.turbo_add_enabled=True
        self.name=name
    def close(self):
        if self.gr is not None:
            assert len(self.gr.shapes)>1,(self.gr.name,len(self.gr.shapes))
            self.gr.shapes.turbo_add_enabled=False
            self.gr.shapes._recalculate_extents()

            self.top.turbo_add_enabled=True
            self.gr=None;self.name=None
    def shape_name(self,name):
        self.names[name]+=1
        if self.names[name]>1:return f'{name} {self.names[name]}'
        return name
    @property
    def objects(self):return self.gr.shapes if self.gr is not None else self.top
    def label(self,name,string,x,y,w,size,colour=INK,bold=False,anchor='c',ital=False):
        height=size*1.23
        l=x-{'c':.5,'r':1.,'l':0.}[anchor]*w
        s=self.objects.add_textbox(u(l),u(y-height*.5),u(w),u(height))
        format_shape(s,self.shape_name(name))
        t=s.text_frame
        t.auto_size=MSO_AUTO_SIZE.NONE
        t.word_wrap=False;t.vertical_anchor=MSO_ANCHOR.MIDDLE
        t.margin_left=t.margin_right=t.margin_top=t.margin_bottom=0
        p=t.paragraphs[0]
        p.alignment={'c':PP_ALIGN.CENTER,'l':PP_ALIGN.LEFT,'r':PP_ALIGN.RIGHT}[anchor]
        p.space_before=p.space_after=Pt(0);p.line_spacing=1.
        r=p.add_run();r.text=str(string)
        font=r.font;font.name=FACE;font.size=u(size)
        font.bold=bold;font.italic=ital;font.color.rgb=rgb(colour)
        r._r.get_or_add_rPr().set('lang','en-US')
        self.txt.append(dict(name=s.name,text=string,pos=[l,y-height*.5,w,height],size=size,bold=bold,font=FACE,align=anchor,colour=colour))
        return s
    def line(self,name,x,y,a,b,tint=SLATE,width=1,dash=None,edge=False,arrow=False,both=False):
        s=self.objects.add_connector(MSO_CONNECTOR.STRAIGHT,u(x),u(y),u(a),u(b))
        format_shape(s,self.shape_name(name))
        pen(s,tint,width,edge,dash,arrow,both)
        if arrow:self.arrow_names.append(s.name)
        return s
    def path(self,name,pts,color=None,stroke=None,width=1,loop=False,rounded=True,dash=None):
        pts=[(round(x*120),round(y*120)) for x,y in pts]
        q=self.objects.build_freeform(*pts[0],scale=float(u(1))/120)
        q.add_line_segments(pts[1:],close=loop)
        s=q.convert_to_shape()
        self.objects.turbo_add_enabled=True
        format_shape(s,self.shape_name(name));brush(s,color);pen(s,stroke,width,rounded,dash)
        if stroke:
            ln=s._element.find('.//'+A+'ln')
            if ln is not None:et.SubElement(ln,A+'round')
        return s
    def blob(self,name,pts,color,stroke=None,width=1):return self.path(name,pts,color,stroke,width,True)
    def shape(self,name,kind,x,y,w,h,fill=None,outline=None,lw=1,dash=None):
        s=self.objects.add_shape(kind,u(x),u(y),u(w),u(h));format_shape(s,self.shape_name(name))
        brush(s,fill);pen(s,outline,lw,dash=dash)
        body=s._element.find(P+'txBody')
        if body is not None:s._element.remove(body)
        return s
    def ellipse(self,name,x,y,rx,ry,colour=None,outline=None,lw=1,dash=None):
        return self.shape(name,SH.OVAL,x-rx,y-ry,rx*2,ry*2,colour,outline,lw,dash)
    def dot(self,name,x,y,r,fill=None,outline=None,lw=1,dash=None):
        return self.ellipse(name,x,y,r,r,fill,outline,lw,dash)
    def rect(self,name,x,y,w,h,fill,outline=None,lw=1):
        return self.shape(name,SH.RECTANGLE,x,y,w,h,fill,outline,lw)
    def site(self,name,m,x,y,r,fill=None,border=WHT,lw=2.5):
        dim=r*{36:1,31:.89,58:1.21}[m]
        kind={36:SH.OVAL,31:SH.RECTANGLE,58:SH.DIAMOND}[m]
        return self.shape(name,kind,x-dim,y-dim,2*dim,2*dim,fill or HUES[m],border,lw)
    def add_math(self,x,y,w,h,size,colour):
        self.close()
        g=deepcopy(self.eq)
        ident=str(self.top._next_shape_id)
        for n in g.iter(P+'cNvPr'):
            n.set('id',ident);n.set('name','Open interval for one M36 centre')
        for v in g.iter(A+'xfrm'):
            v.find(A+'off').attrib.update({'x':str(u(x-.5*w)),'y':str(u(y-.5*h))})
            v.find(A+'ext').attrib.update({'cx':str(u(w)),'cy':str(u(h))})
        for q in g.iter():
            if q.tag in (A+'rPr',A+'endParaRPr',A+'defRPr'):q.set('sz',str(round(S*size*100)))
            if q.tag==A+'srgbClr':q.set('val',colour)
        self.top._spTree.append(g)
        self.top.turbo_add_enabled=True
        self.layout['math_box']=[x-.5*w,y-.5*h,w,h]
    def save(self,target,notes):
        self.close()
        self.s.notes_slide.notes_text_frame.text=notes
        tf=self.s.notes_slide.notes_text_frame
        for p in tf.paragraphs:
            for r in p.runs:
                r.font.name=FACE;r.font.size=Pt(12)
        self.deck.core_properties.title='Bounding missed fatigue damage at fixed locations in offshore wind turbine jackets'
        self.deck.core_properties.subject='Graphical abstract'
        self.deck.core_properties.author=''
        self.deck.core_properties.keywords=''
        self.deck.core_properties.comments=''
        self.deck.core_properties.last_modified_by=''
        self.deck.save(str(target))
        self.layout.update(scale=S,width=WIDTH,height=HEIGHT,arrows=self.arrow_names,labels=self.txt,notes=notes)
        (target.parent/'layout.json').write_text(json.dumps(self.layout,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
