import zipfile, sys, csv, re
import xml.etree.ElementTree as ET

NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'

def col2idx(ref):
    m = re.match(r'([A-Z]+)', ref)
    s = m.group(1)
    n = 0
    for ch in s:
        n = n * 26 + (ord(ch) - 64)
    return n - 1

def main(xlsx, sheet, out):
    z = zipfile.ZipFile(xlsx)
    ss = []
    root = ET.fromstring(z.read('xl/sharedStrings.xml'))
    for si in root.iter(NS + 'si'):
        ss.append(''.join(t.text or '' for t in si.iter(NS + 't')))
    with z.open('xl/worksheets/%s.xml' % sheet) as f, open(out, 'w', newline='') as fo:
        w = csv.writer(fo)
        for ev, el in ET.iterparse(f, events=('end',)):
            if el.tag == NS + 'row':
                vals = {}
                for c in el.findall(NS + 'c'):
                    t = c.get('t')
                    v = c.find(NS + 'v')
                    if v is None:
                        is_ = c.find(NS + 'is')
                        val = ''.join(x.text or '' for x in is_.iter(NS + 't')) if is_ is not None else ''
                    elif t == 's':
                        val = ss[int(v.text)]
                    else:
                        val = v.text
                    vals[col2idx(c.get('r'))] = val
                if vals:
                    n = max(vals) + 1
                    w.writerow([vals.get(i, '') for i in range(n)])
                el.clear()

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3])
