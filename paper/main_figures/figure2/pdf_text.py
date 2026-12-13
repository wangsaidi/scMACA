"""Edit identified text objects in the supplementary plates while retaining the data graphics."""
from collections import Counter, defaultdict
import re

import numpy as np
import pymupdf as pdf
from matplotlib import font_manager


# These archived Matplotlib plates emit one BT / ET object per line of text.
# Identify the target through the PDF interpreter. Reject ambiguous objects.
TEXT_OBJECT = re.compile(rb"^BT\r?\n.*?^ET(?=\r?$)", re.MULTILINE | re.DOTALL)



def spans(page):
    return [dict(span, direction=line["dir"])
            for block in page.get_text("dict",flags=pdf.TEXTFLAGS_TEXT)["blocks"]
            for line in block.get("lines",[]) for span in line["spans"]]

def span_key(span):
    return span["text"].replace("\u00a0"," "), tuple(round(v,2) for v in span["origin"])

def mark_objects(source):
    streams={}
    page=source[0]
    refs=set(page.get_contents()) | {x for x,_,_,_ in page.get_xobjects()}
    by_tag={}
    with pdf.open(stream=source.tobytes(),filetype="pdf") as marked:
        for xref in sorted(refs):
            raw=source.xref_stream(xref)
            if not raw or not TEXT_OBJECT.search(raw):
                continue
            streams[xref]=raw
            def tag(match):
                code=0x975000+len(by_tag)
                by_tag[code]=(xref,match.start(),match.end())
                rgb=" ".join(f"{(code>>shift & 255)/255:.9f}" for shift in (16,8,0)).encode("ascii")
                return b"q "+rgb+b" rg\n"+match[0]+b"\nQ"
            marked.update_stream(xref,TEXT_OBJECT.sub(tag,raw))
        tagged=spans(marked[0])
    index=defaultdict(list)
    for s in tagged:
        if s["color"] in by_tag:
            index[span_key(s)].append(by_tag[s["color"]])
    return streams,index
