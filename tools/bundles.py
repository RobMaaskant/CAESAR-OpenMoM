"""Build the two project downloads from reviewed sources and measured data."""
from pathlib import Path
import zipfile

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'docs/challenges'

def bundle(key):
    files={}
    prefix='projects/'+key+'/'
    for name in (ROOT/'tools/public.txt').read_text().splitlines():
        if name.startswith(prefix):
            files[name[len(prefix):]]=ROOT/name
    assert 'README.md' in files and 'LICENSE' in files
    files[key+'.json']=OUT/(key+'.json')
    with zipfile.ZipFile(OUT/(key+'.zip'),'w') as archive:
        for name,path in sorted(files.items()):
            info=zipfile.ZipInfo(name,date_time=(2026,1,1,0,0,0))
            info.create_system=3
            info.external_attr=0o100644 << 16
            archive.writestr(info,path.read_bytes(),compress_type=zipfile.ZIP_DEFLATED)

if __name__=='__main__':
    for key in ['pythonmom','printed']:
        bundle(key)
