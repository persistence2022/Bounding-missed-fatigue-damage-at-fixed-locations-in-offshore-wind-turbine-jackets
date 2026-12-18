from copy import deepcopy
from zipfile import ZIP_DEFLATED, ZipFile
from io import BytesIO
from lxml import etree as et
from pathlib import Path
import sys
FACE='Times New Roman'
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'
P='{http://schemas.openxmlformats.org/presentationml/2006/main}'
M='{http://schemas.openxmlformats.org/officeDocument/2006/math}'
A14='{http://schemas.microsoft.com/office/drawing/2010/main}'
MC='{http://schemas.openxmlformats.org/markup-compatibility/2006}'
def existing_math(root):
    for pair in root.iter(MC+'AlternateContent'):
        chose=pair.find(MC+'Choice')
        fb=pair.find(MC+'Fallback')
        if chose is None or chose.find('.//'+A14+'m')is None:continue
        item=deepcopy(chose.find(P+'sp'))
        if fb is None:fb=et.SubElement(pair,MC+'Fallback')
        for p in item.iter(A+'p'):
            for q in list(p):
                if q.tag!=A14+'m':continue
                at=list(p).index(q)
                for r in q.iter(M+'r'):
                    normal=et.Element(A+'r')
                    normal.append(deepcopy(r.find(A+'rPr')))
                    et.SubElement(normal,A+'t').text=r.findtext(M+'t')
                    p.insert(at,normal);at+=1
                p.remove(q)
        fb[:]=[item]
    assert len(list(root.iter(M+'oMath')))==1
    assert not any(True for k in (P+'pic',A+'blip') for el in root.iter(k))
def fonts(r):
    for e in r.iter():
        if e.get('altLang')is not None:e.set('altLang','en-US')
        if e.tag in (A+'latin',A+'ea',A+'cs',A+'font',A+'buFont') and e.get('typeface')is not None:
            e.set('typeface',FACE)
        if e.tag in (A+'rPr',A+'defRPr',A+'endParaRPr'):
            for idx,n in enumerate(('latin','ea','cs')):
                if e.find(A+n) is not None:continue
                p=et.Element(A+n,typeface=FACE)
                order=['latin','ea','cs','sym','hlinkClick','hlinkMouseOver','rtl','extLst']
                k=next((k for k,a in enumerate(e) if et.QName(a).localname in order[idx+1:]),len(e))
                e.insert(k,p)
def clean(r,name):
    if name=='docProps/core.xml':
        for p in list(r):
            if et.QName(p).localname not in ('title','subject'):r.remove(p)
    elif name=='docProps/app.xml':
        for p in list(r):
            if et.QName(p).localname in ('Company','Manager','TotalTime','HyperlinkBase','Template','HyperlinksChanged','SharedDoc','LinksUpToDate','ScaleCrop','PresentationFormat','TitlesOfParts','HeadingPairs'):r.remove(p)
def keep(source,out,book=False):
    with ZipFile(source)as a,ZipFile(out,'w',ZIP_DEFLATED,compresslevel=8)as dest:
        media=[]
        for name in a.namelist():
            if name.startswith(('ppt/media/','docProps/thumbnail.')):
                media.append(name);continue
            content=a.read(name)
            if name.startswith('ppt/embeddings/')and name.endswith('.xlsx'):
                b=BytesIO()
                keep(BytesIO(content),b,book=True)
                content=b.getvalue()
            elif name.endswith(('.rels','.xml')):
                r=et.fromstring(content)
                if name.startswith('docProps/'):clean(r,name)
                if name=='ppt/slides/slide1.xml':existing_math(r)
                if name.startswith('ppt/') or name.startswith('xl/theme/'):fonts(r)
                if name=='xl/styles.xml':
                    for font in r.findall('.//{*}font'):
                        for item in font:
                            if et.QName(item).localname=='name':item.set('val',FACE)
                            if et.QName(item).localname=='scheme':item.set('val','none')
                if name.endswith('.rels'):
                    for node in list(r):
                        if node.get('Type','').endswith(('/thumbnail','/image')):r.remove(node)
                        elif node.get('TargetMode')=='External' and not node.get('Type','').endswith('/hyperlink'):
                            raise ValueError('The chart must embed the data')
                if name=='[Content_Types].xml':
                    for node in list(r):
                        if node.get('ContentType','').startswith('image/'):r.remove(node)
                content=et.tostring(r,encoding='UTF-8',xml_declaration=True,standalone=True)
            dest.writestr(name,content)
    with ZipFile(out)as check:
        assert check.testzip() is None
        if not book:
            assert len([n for n in check.namelist()if n.endswith('.xlsx')])==1
            assert not any(n.startswith('ppt/media/')for n in check.namelist())
            assert 'ppt/notesSlides/notesSlide1.xml'in check.namelist()
if __name__=='__main__':
    src,dst=map(Path,sys.argv[1:3])
    if dst.exists():raise FileExistsError(dst)
    keep(src,dst)
