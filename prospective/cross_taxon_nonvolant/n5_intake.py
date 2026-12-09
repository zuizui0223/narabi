import urllib.request,pathlib,hashlib,zipfile,xml.etree.ElementTree as ET,json,collections
import openpyxl
root=pathlib.Path('intake');root.mkdir(exist_ok=True)
base='https://raw.githubusercontent.com/KatkaSam/CATEX_BABE/01727da08c0c5cc5e2068a9942e0a5c4810c1003/'
for path,sha in [('data/input/CATEX_birds_Raw.xlsx','ea6f36fcdc89cd966c06798f13df9523b7c77345'),('data/Read_me_datasets.docx','967067f467f0d9321de526661ec5a840a5dea136')]:
    with urllib.request.urlopen(base+path,timeout=45) as r:b=r.read()
    assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==sha
    p=root/pathlib.PurePosixPath(path).name;p.write_bytes(b)
    print('SOURCE',p.name,len(b),hashlib.sha256(b).hexdigest(),flush=True)
    if p.suffix=='.docx':
        with zipfile.ZipFile(p) as z:
            node=ET.fromstring(z.read('word/document.xml'))
            print('README',' '.join(x.text for x in node.iter() if x.tag.endswith('}t') and x.text),flush=True)
    else:
        w=openpyxl.load_workbook(p,read_only=True,data_only=True)
        for s in w:
            print('SHEET',s.title,s.max_row,s.max_column,flush=True)
            for r in s.iter_rows(min_row=1,max_row=min(s.max_row,6),values_only=True):
                print('ROW',json.dumps(r,default=str,ensure_ascii=False),flush=True)
