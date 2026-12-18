import argparse
import re
from pathlib import Path
import xml.etree.ElementTree as ET
import pymupdf

def svg(source):
    with pymupdf.open(source) as document:
        if len(document) != 1:
            raise ValueError(source.name)
        page = document[0]
        if page.get_image_info():
            raise ValueError("An image object requires a separate review")
        drawing = page.get_svg_image(text_as_path=True)
        width, height = page.rect.width, page.rect.height
    root = ET.fromstring(drawing)
    box = [float(s) for s in root.get("viewBox").split()]
    if max(abs(a-b) for a,b in zip(box, (0,0,width,height))) > 0.001:
        raise ValueError("Inconsistent artboard")
    elements = [node.tag.rsplit("}",1)[-1] for node in root.iter()]
    if any(t in elements for t in ["image","script","foreignObject"]) or "path" not in elements:
        raise ValueError("Expected vector elements")
    ids = [node.attrib["id"] for node in root.iter() if "id" in node.attrib]
    if len(ids) != len(set(ids)):
        raise ValueError("Repeated drawing identifiers")
    for tag in root.iter():
        for key,value in tag.attrib.items():
            if key.rsplit("}",1)[-1] == "href" and (not value.startswith("#") or value[1:] not in ids):
                raise ValueError("Missing shape reference")
    for name in ["width","height"]:
        prefix,rest = drawing.split(">",1)
        value = root.get(name)
        if not re.fullmatch("[0-9.]+", value):
            raise ValueError("Expected an artboard in points")
        drawing = prefix.replace(name+'="'+value+'"',name+'="'+value+'pt"')+">"+rest
    return drawing

def main():
    parser = argparse.ArgumentParser(description="Export the vector geometry and glyph outlines of the figure PDFs")
    parser.add_argument("sources",type=Path)
    parser.add_argument("destination",type=Path)
    args = parser.parse_args()
    files = sorted(args.sources.rglob("*.pdf"))
    files = [p for p in files if p.stem.startswith("Figure_") or p.stem=="graphical_abstract_final"]
    if not files:
        parser.error("The figure directory must contain the individual PDF files")
    for file in files:
        target = (args.destination / file.relative_to(args.sources)).with_suffix(".svg")
        text = svg(file)
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_text(text,encoding="utf-8",newline="\n")
    print(f"Exported {len(files)} vector drawings")

if __name__ == "__main__":
    main()
