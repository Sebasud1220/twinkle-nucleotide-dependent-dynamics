from lxml import etree as E
def flat(p, path):
    """We unpack plot layers and retain separate text labels for editing."""
    root = E.fromstring(p.get_svg_image(text_as_path=False).encode())
    ns = '{http://www.w3.org/2000/svg}'
    for g in reversed(list(root.iter(ns + 'g'))):
        par = g.getparent()
        for k in g:
            for (key, val) in g.attrib.items():
                if key not in ['id', 'clip-path']:
                    k.set(key, val)
            g.addprevious(k)
        par.remove(g)
    for q in list(root.iter(ns + 'clipPath')):
        q.getparent().remove(q)
    for k in list(root.iter()):
        k.attrib.pop('clip-path', None)
        if k.tag == ns + 'text':
            family = k.get('font-family', '')
            if 'Bold' in family:
                k.set('font-weight', 'bold')
            if 'Arial' in family or 'Helvetica' in family:
                k.set('font-family', 'Arial')
            for t in k:
                xs = list(map(float, t.get('x', '').split()))
                if not xs or not t.text:
                    continue
                fs = float(k.get('font-size'))
                cuts = [0] + [j for j in range(1, min(len(xs), len(t.text))) if xs[j] - xs[j - 1] > fs * 1.18 or xs[j] < xs[j - 1] - 0.1] + [len(t.text)]
                for (j, e) in zip(cuts, cuts[1:]):
                    new = E.Element(k.tag, dict(k.attrib))
                    new.set('x', str(xs[j]))
                    new.set('y', t.get('y', '0'))
                    new.text = t.text[j:e]
                    k.addprevious(new)
            k.getparent().remove(k)
    for k in list(root.iter()):
        for att in list(k.attrib):
            if 'inkscape' in att:
                del k.attrib[att]
    for k in list(root):
        if k.tag == ns + 'defs' and (not len(k)):
            root.remove(k)
        if k.tag == ns + 'path' and k.get('fill') == '#ffffff' and (len(k.get('d', '')) < 95) and (k.get('d', '').count('H') >= 1):
            root.remove(k)
    for v in ['width', 'height']:
        root.set(v, root.get(v) + 'pt')
    E.ElementTree(root).write(str(path), encoding='utf-8')
    print(path.name, len(root), len(p.get_images()), len(root.findall(ns + 'text')), len(root.findall(ns + 'use')))
# We export only the current rebuild. We leave the supplied SVGs intact.
