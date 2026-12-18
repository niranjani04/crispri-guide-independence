#!/usr/bin/env python3
"""Markdown -> .docx for the CRISPRi project reports.

Hand-rolled OOXML: python-docx is not available on this cluster, and
LibreOffice's HTML->DOCX path produces a web-layout document with no page
structure (so no page numbers and no working internal links).

What it produces: Times New Roman 11 pt, single spaced, justified body,
centred figures and tables, italic captions, a PAGE-field footer, numbered
citations hyperlinked to the reference list, and blue underlined links for
figures, tables, appendices, DOIs, Zenodo records and bare URLs.

Usage:  md2docx.py <in.md> <out.docx>
"""
import io, os, re, sys, zipfile, struct

NS = ('xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
      'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
      'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"')

STYLES = '''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
<w:docDefaults><w:rPrDefault><w:rPr>
<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/><w:sz w:val="24"/><w:szCs w:val="24"/>
</w:rPr></w:rPrDefault><w:pPrDefault><w:pPr>
<w:spacing w:after="120" w:line="240" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>
<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/></w:style>
<w:style w:type="paragraph" w:styleId="Body"><w:name w:val="Body Text"/><w:basedOn w:val="Normal"/>
<w:pPr><w:jc w:val="both"/></w:pPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/>
<w:pPr><w:outlineLvl w:val="0"/><w:jc w:val="center"/><w:spacing w:before="0" w:after="120"/></w:pPr>
<w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/><w:b/><w:sz w:val="32"/><w:szCs w:val="32"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/>
<w:pPr><w:outlineLvl w:val="1"/><w:spacing w:before="280" w:after="120"/>
<w:keepNext/></w:pPr>
<w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman"/><w:b/><w:sz w:val="28"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Byline"><w:name w:val="Byline"/><w:basedOn w:val="Normal"/>
<w:pPr><w:jc w:val="center"/><w:spacing w:before="0" w:after="200"/></w:pPr><w:rPr><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Caption"><w:name w:val="caption"/><w:basedOn w:val="Normal"/>
<w:pPr><w:jc w:val="both"/><w:spacing w:before="40" w:after="160"/><w:keepLines/></w:pPr>
<w:rPr><w:i/><w:sz w:val="20"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Reference"><w:name w:val="Reference"/><w:basedOn w:val="Normal"/>
<w:pPr><w:ind w:left="340" w:hanging="340"/><w:spacing w:after="60"/></w:pPr>
<w:rPr><w:sz w:val="22"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Figure"><w:name w:val="Figure"/><w:basedOn w:val="Normal"/>
<w:pPr><w:jc w:val="center"/><w:spacing w:before="200" w:after="40"/><w:keepNext/></w:pPr></w:style>
<w:style w:type="paragraph" w:styleId="Cell"><w:name w:val="Cell"/><w:basedOn w:val="Normal"/>
<w:pPr><w:spacing w:before="40" w:after="40" w:line="240" w:lineRule="auto"/></w:pPr>
<w:rPr><w:sz w:val="20"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Gap"><w:name w:val="Gap"/><w:basedOn w:val="Normal"/>
<w:pPr><w:spacing w:after="0" w:line="120" w:lineRule="auto"/></w:pPr>
<w:rPr><w:sz w:val="6"/></w:rPr></w:style>
<w:style w:type="paragraph" w:styleId="Footer"><w:name w:val="footer"/><w:basedOn w:val="Normal"/>
<w:pPr><w:jc w:val="center"/><w:spacing w:after="0"/></w:pPr><w:rPr><w:sz w:val="20"/>
<w:color w:val="666666"/></w:rPr></w:style>
<w:style w:type="table" w:styleId="Grid"><w:name w:val="Table Grid"/></w:style>
</w:styles>'''

FOOTER = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
 '<w:p><w:pPr><w:pStyle w:val="Footer"/></w:pPr>'
 '<w:r><w:fldChar w:fldCharType="begin"/></w:r>'
 '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
 '<w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>1</w:t></w:r>'
 '<w:r><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>')

CONTENT_TYPES = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
 '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
 '<Default Extension="xml" ContentType="application/xml"/>'
 '<Default Extension="png" ContentType="image/png"/>'
 '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
 '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
 '<Override PartName="/word/footer1.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>'
 '</Types>')

ROOT_RELS = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
 '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
 '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
 '</Relationships>')

EMU_CM = 360000
MAX_W = 15.0 * EMU_CM
MAX_H = 18.5 * EMU_CM


def esc(s):
    return (s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;'))


def png_size(path):
    with open(path, 'rb') as fh:
        head = fh.read(32)
    w, h = struct.unpack('>II', head[16:24])
    return w, h


class Doc:
    def __init__(self, base):
        self.base = base
        self.body = []
        self.images = []          # list of absolute paths, in order
        self.ext = {}             # url -> rIdExtN
        self.ext_order = []
        self.bmk = 0

    # ---------- relationships ----------
    def ext_id(self, url):
        if url not in self.ext:
            self.ext[url] = 'rIdExt%d' % (len(self.ext) + 1)
            self.ext_order.append(url)
        return self.ext[url]

    def img_id(self, path):
        self.images.append(path)
        return 'rIdImg%d' % len(self.images), len(self.images)

    # ---------- runs ----------
    def _run(self, txt, props=''):
        if not txt:
            return ''
        rpr = '<w:rPr>%s</w:rPr>' % props if props else ''
        return '<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>' % (rpr, esc(txt))

    def _link(self, txt, anchor, props=''):
        return ('<w:hyperlink w:anchor="%s">%s</w:hyperlink>'
                % (anchor, self._run(txt, props + '<w:color w:val="0000CC"/><w:u w:val="single"/>')))

    def _xlink(self, txt, url, props=''):
        return ('<w:hyperlink r:id="%s">%s</w:hyperlink>'
                % (self.ext_id(url), self._run(txt, props + '<w:color w:val="0000CC"/><w:u w:val="single"/>')))

    def bookmark(self, name):
        self.bmk += 1
        return ('<w:bookmarkStart w:id="%d" w:name="%s"/><w:bookmarkEnd w:id="%d"/>'
                % (self.bmk, name, self.bmk))

    # ---------- inline markup ----------
    TOK = re.compile(r'\*\*(.+?)\*\*|\*(.+?)\*|`(.+?)`')

    def inline(self, text, props='', allow_objects=True):
        out = []
        pos = 0
        for m in self.TOK.finditer(text):
            out.append(self._xrefs(text[pos:m.start()], props, allow_objects))
            if m.group(1) is not None:
                out.append(self._xrefs(m.group(1), props + '<w:b/>', allow_objects))
            elif m.group(2) is not None:
                out.append(self._xrefs(m.group(2), props + '<w:i/>', allow_objects))
            else:
                out.append(self._run(m.group(3), props + '<w:rFonts w:ascii="Courier New" w:hAnsi="Courier New"/><w:sz w:val="20"/>'))
            pos = m.end()
        out.append(self._xrefs(text[pos:], props, allow_objects))
        return ''.join(out)

    def _xrefs(self, text, props, allow_objects):
        pats = [
            ('mdlink', r'\[([^\]\n]+)\]\((https?://[^)\s]+)\)'),
            ('cite', r'\[(\d+(?:,\s*\d+)*)\]'),
            ('doi', r'doi:(10\.\S+?)(?=[\s,;)]|$)'),
            ('url', r'https?://[^\s,;)\]]+'),
            ('zen', r'Zenodo(?:\s+record)?\s+(\d{6,})'),
        ]
        if allow_objects:
            pats += [('fig', r'\bFigure\s+([A-Z]?\d+)\b'),
                     ('tab', r'\bTable\s+([A-Z]?\d+)\b'),
                     ('app', r'\bAppendix\s+A\b')]
        rx = re.compile('|'.join('(?P<%s>%s)' % (k, v) for k, v in pats))
        out, pos = [], 0
        for m in rx.finditer(text):
            out.append(self._run(text[pos:m.start()], props))
            kind = m.lastgroup
            whole = m.group(0)
            if kind == 'mdlink':
                out.append(self._xlink(m.group(m.lastindex + 1),
                                       m.group(m.lastindex + 2), props))
            elif kind == 'cite':
                out.append(self._run('[', props))
                nums = [n.strip() for n in m.group(m.lastindex + 1).split(',')]
                for i, n in enumerate(nums):
                    if i:
                        out.append(self._run(', ', props))
                    out.append(self._link(n, 'ref%s' % n, props))
                out.append(self._run(']', props))
            elif kind == 'doi':
                out.append(self._xlink(whole, 'https://doi.org/' + m.group(m.lastindex + 1), props))
            elif kind == 'url':
                out.append(self._xlink(whole, whole, props))
            elif kind == 'zen':
                out.append(self._xlink(whole, 'https://zenodo.org/records/' + m.group(m.lastindex + 1), props))
            elif kind == 'fig':
                out.append(self._link(whole, 'fig%s' % m.group(m.lastindex + 1).lower(), props))
            elif kind == 'tab':
                out.append(self._link(whole, 'table%s' % m.group(m.lastindex + 1).lower(), props))
            else:
                out.append(self._link(whole, 'appendixa', props))
            pos = m.end()
        out.append(self._run(text[pos:], props))
        return ''.join(out)

    # ---------- blocks ----------
    def para(self, style, content, extra=''):
        self.body.append('<w:p><w:pPr><w:pStyle w:val="%s"/>%s</w:pPr>%s</w:p>'
                         % (style, extra, content))

    def image(self, relpath):
        path = os.path.join(self.base, relpath)
        pw, ph = png_size(path)
        cx, cy = pw * 9525, ph * 9525
        if cx > MAX_W:
            cy = int(cy * MAX_W / cx); cx = int(MAX_W)
        if cy > MAX_H:
            cx = int(cx * MAX_H / cy); cy = int(MAX_H)
        rid, n = self.img_id(path)
        dr = ('<w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0">'
              '<wp:extent cx="%d" cy="%d"/><wp:docPr id="%d" name="Figure %d"/>'
              '<a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
              '<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
              '<pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture">'
              '<pic:nvPicPr><pic:cNvPr id="%d" name="image%d.png"/><pic:cNvPicPr/></pic:nvPicPr>'
              '<pic:blipFill><a:blip r:embed="%s"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
              '<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="%d" cy="%d"/></a:xfrm>'
              '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic>'
              '</a:graphicData></a:graphic></wp:inline></w:drawing></w:r>'
              % (cx, cy, n, n, n, n, rid, cx, cy))
        self.para('Figure', dr)

    def cover(self, relpath):
        """A graphical abstract on its own page: centred, at the full text
        width, with the page's spare height split above and below it."""
        side = 16.0 * EMU_CM                      # the text width at 2.2 cm margins
        spare_cm = (29.7 - 2 * 2.0 - 16.0 - 1.2) / 2.0   # page - margins - art - label
        self.body.append('<w:p><w:pPr><w:pStyle w:val="Gap"/>'
                         '<w:spacing w:before="0" w:after="0" w:line="%d" '
                         'w:lineRule="exact"/></w:pPr></w:p>'
                         % int(spare_cm * 567))
        path = os.path.join(self.base, relpath)
        pw, ph = png_size(path)
        cx = int(side); cy = int(side * ph / float(pw))
        rid, n = self.img_id(path)
        dr = ('<w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0">'
              '<wp:extent cx="%d" cy="%d"/><wp:docPr id="%d" name="Graphical abstract"/>'
              '<a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
              '<a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
              '<pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture">'
              '<pic:nvPicPr><pic:cNvPr id="%d" name="image%d.png"/><pic:cNvPicPr/></pic:nvPicPr>'
              '<pic:blipFill><a:blip r:embed="%s"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
              '<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="%d" cy="%d"/></a:xfrm>'
              '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic>'
              '</a:graphicData></a:graphic></wp:inline></w:drawing></w:r>'
              % (cx, cy, n, n, n, rid, cx, cy))
        self.body.append('<w:p><w:pPr><w:pStyle w:val="Figure"/>'
                         '<w:spacing w:before="0" w:after="160"/></w:pPr>%s</w:p>' % dr)
        self.body.append('<w:p><w:pPr><w:pStyle w:val="Caption"/>'
                         '<w:jc w:val="center"/></w:pPr>'
                         '<w:r><w:rPr><w:i/></w:rPr><w:t>Graphical abstract</w:t></w:r></w:p>')

    def table(self, rows):
        ncol = max(len(r) for r in rows)
        # size the columns by their widest cell, so a long first column is not
        # wrapped mid-phrase while the others sit half empty
        TOTAL = 9412          # the full text width at 2.2 cm side margins
        PAD = 220             # the cell's own left and right padding, in twips
        CH = 92               # mean glyph advance at 10 pt Times, in twips
        want = []
        for ci in range(ncol):
            longest = max(len(re.sub(r'[*`\[\]]|\(https?://[^)]*\)', '', r[ci]))
                          for r in rows if ci < len(r))
            want.append(CH * max(longest, 6) + PAD)
        lo, hi = 0.14 * TOTAL, 0.60 * TOTAL
        ws = [min(max(TOTAL * x / float(sum(want)), lo), hi) for x in want]
        ws = [int(round(TOTAL * x / sum(ws))) for x in ws]
        ws[-1] = TOTAL - sum(ws[:-1])
        out = ['<w:tbl><w:tblPr><w:tblStyle w:val="Grid"/><w:tblW w:w="%d" w:type="dxa"/>' % TOTAL,
               '<w:jc w:val="center"/><w:tblLayout w:type="fixed"/><w:tblBorders>'
               '<w:top w:val="single" w:sz="6" w:color="888888"/>'
               '<w:bottom w:val="single" w:sz="6" w:color="888888"/>'
               '<w:insideH w:val="single" w:sz="2" w:color="CCCCCC"/></w:tblBorders></w:tblPr>'
               + '<w:tblGrid>' + ''.join('<w:gridCol w:w="%d"/>' % x for x in ws) + '</w:tblGrid>']
        for ri, row in enumerate(rows):
            trpr = '<w:trPr><w:tblHeader/></w:trPr>' if ri == 0 else ''
            out.append('<w:tr>%s' % trpr)
            for ci in range(ncol):
                cell = row[ci] if ci < len(row) else ''
                shd = '<w:shd w:val="clear" w:fill="EFEFEF"/>' if ri == 0 else ''
                jc = 'left' if ci == 0 else 'center'
                props = '<w:b/>' if ri == 0 else ''
                out.append('<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/>%s<w:vAlign w:val="center"/></w:tcPr>'
                           '<w:p><w:pPr><w:pStyle w:val="Cell"/><w:jc w:val="%s"/></w:pPr>%s</w:p></w:tc>'
                           % (ws[ci], shd, jc, self.inline(cell, props)))
            out.append('</w:tr>')
        out.append('</w:tbl>')
        self.body.append(''.join(out))
        self.para('Gap', '')


CAP = re.compile(r'^\*\*(Figure|Table)\s+([A-Z]?\d+)\.\*\*')
REFLINE = re.compile(r'^(\d+)\.\s')


def convert(src, dst):
    base = os.path.dirname(os.path.abspath(src))
    md = io.open(src, encoding='utf-8').read().split('\n')
    d = Doc(base)
    in_refs = False
    front = True          # before the first level-2 heading: title and byline
    i = 0
    while i < len(md):
        ln = md[i].rstrip()
        st = ln.strip()
        if not st:
            i += 1; continue
        if st.startswith('#'):
            lvl = len(st) - len(st.lstrip('#'))
            title = st.lstrip('#').strip()
            in_refs = title.lower().startswith('references')
            if lvl > 1:
                front = False
            style = 'Heading1' if lvl == 1 else 'Heading2'
            anchor = ''
            low = title.lower()
            if low.startswith('appendix a'):
                anchor = d.bookmark('appendixa')
            d.body.append('<w:p><w:pPr><w:pStyle w:val="%s"/></w:pPr>%s%s</w:p>'
                          % (style, anchor, d._run(title)))
            i += 1; continue
        if re.match(r'^-{3,}$', st):
            i += 1; continue          # the heading's own space-before is enough
        m = re.match(r'^!\[([^\]]*)\]\(([^)]+)\)$', st)
        if m:
            if m.group(1).strip().lower() == 'cover':
                # a graphical abstract stands on its own page, before the title
                d.cover(m.group(2))
                d.body.append('<w:p><w:pPr><w:pStyle w:val="Gap"/>'
                              '<w:spacing w:before="0" w:after="0"/></w:pPr>'
                              '<w:r><w:br w:type="page"/></w:r></w:p>')
            else:
                d.image(m.group(2))
            i += 1; continue
        if st.startswith('|'):
            rows = []
            while i < len(md) and md[i].strip().startswith('|'):
                cells = [c.strip() for c in md[i].strip().strip('|').split('|')]
                if not all(re.match(r'^:?-{2,}:?$', c) for c in cells):
                    rows.append(cells)
                i += 1
            d.table(rows); continue
        cm = CAP.match(st)
        if cm:
            name = ('fig' if cm.group(1) == 'Figure' else 'table') + cm.group(2).lower()
            d.body.append('<w:p><w:pPr><w:pStyle w:val="Caption"/></w:pPr>%s%s</w:p>'
                          % (d.bookmark(name), d.inline(st, '<w:i/>', allow_objects=False)))
            i += 1; continue
        if in_refs:
            rm = REFLINE.match(st)
            if rm:
                d.body.append('<w:p><w:pPr><w:pStyle w:val="Reference"/></w:pPr>%s%s</w:p>'
                              % (d.bookmark('ref%s' % rm.group(1)), d.inline(st, allow_objects=False)))
                i += 1; continue
        d.para('Byline' if front else 'Body', d.inline(st))
        i += 1

    border = '<w:bottom w:val="single" w:sz="6" w:space="24" w:color="777777"/>'
    sect = ('<w:sectPr><w:footerReference w:type="default" r:id="rIdFooter"/>'
            '<w:pgSz w:w="11906" w:h="16838"/>'
            '<w:pgMar w:top="1134" w:right="1247" w:bottom="1134" w:left="1247" '
            'w:header="709" w:footer="709" w:gutter="0"/>'
            '<w:pgBorders w:offsetFrom="page" w:display="allPages" w:zOrder="front">'
            + border.replace('w:bottom', 'w:top')
            + border.replace('w:bottom', 'w:left')
            + border
            + border.replace('w:bottom', 'w:right')
            + '</w:pgBorders></w:sectPr>')
    document = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
                '<w:document %s><w:body>%s%s</w:body></w:document>'
                % (NS, ''.join(d.body), sect))

    rels = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
            '<Relationship Id="rIdFooter" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" Target="footer1.xml"/>']
    for n, _p in enumerate(d.images, 1):
        rels.append('<Relationship Id="rIdImg%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/image%d.png"/>' % (n, n))
    for url in d.ext_order:
        rels.append('<Relationship Id="%s" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink" Target="%s" TargetMode="External"/>'
                    % (d.ext[url], esc(url)))
    rels.append('</Relationships>')

    with zipfile.ZipFile(dst, 'w', zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml', CONTENT_TYPES)
        z.writestr('_rels/.rels', ROOT_RELS)
        z.writestr('word/document.xml', document)
        z.writestr('word/_rels/document.xml.rels', ''.join(rels))
        z.writestr('word/styles.xml', STYLES)
        z.writestr('word/footer1.xml', FOOTER)
        for n, p in enumerate(d.images, 1):
            z.write(p, 'word/media/image%d.png' % n)

    anchors = set(re.findall(r'w:anchor="([^"]+)"', document))
    names = set(re.findall(r'w:bookmarkStart[^>]*w:name="([^"]+)"', document))
    print('%s: %d paragraphs/tables, %d images, %d external links, '
          '%d internal anchors, %d dangling'
          % (os.path.basename(dst), len(d.body), len(d.images), len(d.ext_order),
             len(anchors), len(anchors - names)))
    for a in sorted(anchors - names):
        print('   DANGLING ANCHOR:', a)


if __name__ == '__main__':
    convert(sys.argv[1], sys.argv[2])
