from xml.etree import ElementTree as ET
import re
SVG="http://www.w3.org/2000/svg"
ET.register_namespace("",SVG)
ET.register_namespace("xlink","http://www.w3.org/1999/xlink")
def svg_group(payload, prefix, offset):
    node = ET.fromstring(payload)
    keys = {elem.get("id") for elem in node.iter() if elem.get("id")}
    def namespaced(value):
        if value.startswith("#") and value[1:] in keys:
            return "#" + prefix + "_" + value[1:]
        return re.sub(r"url\(#([^)]*)\)", lambda m: f"url(#{prefix}_{m[1]})" if m[1] in keys else m[0], value)
    for elem in node.iter():
        for key, value in elem.attrib.copy().items():
            elem.set(key, prefix+"_"+value if key == "id" else namespaced(value))
        if elem.tag == f"{{{SVG}}}style" and elem.text:
            elem.text = namespaced(elem.text)
    _, _, w, h = node.get("viewBox").split()
    node.attrib.update(x="0", y=f"{offset:.7f}", width=w, height=h)
    return node
