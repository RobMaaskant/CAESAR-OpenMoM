"""Check internal links, examples, browser data and packaged source integrity."""
import base64
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import sys
import zipfile

from package import ROOT, OUT, NAME, read, require, inventory, sha, validate


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.urls=[]
        self.ids=set()

    def handle_starttag(self,tag,attrs):
        for k,v in attrs:
            if k in ('href','src'):
                self.urls.append(v)
            if k=='id':
                require(v not in self.ids,'Duplicate ID '+v)
                self.ids.add(v)


def data(file,variable):
    prefix='window.'+variable+'='
    source=read('docs/'+file+'.js')
    require(source.startswith(prefix),file)
    return json.loads(source[len(prefix):].rstrip(';\n'))


def check():
    names=inventory()
    cards=data('projects','projects')
    samples=data('samples','samples')
    require(len(cards)==10 and len({c['id'] for c in cards})==10,'Challenge count')
    for card in cards:
        require(card['prompt'] in read('prompts/README.md'),'Stale prompt for '+card['id'])
        stem='docs/challenges/'+card['id']
        for suffix in ['.pdf','.png','.json','.zip' if card.get('bundle') else '_challenge.m']:
            require(sha(ROOT/(stem+suffix))==card['sha256'][suffix],stem+suffix+' changed since rendering')
            require(stem+suffix in names and (ROOT/(stem+suffix)).stat().st_size>500,stem+suffix)
        require((ROOT/(stem+'.pdf')).read_bytes().startswith(b'%PDF-'),stem)
        actual=json.loads(read(stem+'.json'))
        require(actual==samples[card['id']],stem)
        if card.get('bundle'):
            with zipfile.ZipFile(ROOT/(stem+'.zip')) as archive:
                prefix='projects/'+card['id']+'/'
                expected={p[len(prefix):] for p in names if p.startswith(prefix)}
                require(expected and set(archive.namelist())==expected.union({card['id']+'.json'}),stem+' ZIP inventory')
                for file in expected:
                    require(archive.read(file)==(ROOT/(prefix+file)).read_bytes(),prefix+file)
                require(json.loads(archive.read(card['id']+'.json'))==actual,stem+' ZIP samples')
    m=samples['mie']['mesh']
    require(m[-1]['E']<.02 and m[-1]['H']<.02 and m[-1]['E']<m[0]['E'],'Mie error')
    f=samples['focus']
    require(f['pass'] and max(f['mapError'])<.001 and f['final']['overGeometric_dB']>0,'Focusing')
    gpu=samples['pythonmom']
    require(all(gpu['checks'].values()) and len(gpu['sweep'])==33 and gpu['relative_matrix_error']<1e-10,'GPU checks')
    p=samples['printed']
    require(len(p['caesar']['records'])==5 and len(p['openEMS']['fine']['GHz'])==13,'Printed sweep')
    require(all(t['residual']<1e-8 and t['reciprocity']<1e-7 for t in p['caesar']['records']),'Printed internal checks')
    hf=p['hfss']
    require(hf['version']=='2025.1.0' and len(hf['sweep']['GHz'])==13,'Review HFSS export')
    require(all(abs(a-b)<1e-8 for a,b in zip(hf['sweep']['GHz'],p['openEMS']['fine']['GHz'],strict=True)),'HFSS sweep alignment')
    require(len(p['modes'])==2 and p['modes'][1]['gain'] < -35,'Odd-mode cancellation')
    records=p['caesar']['records']
    grid=p['openEMS']['fine']
    require(sorted(round(row['GHz'],3) for row in records[2:])==[.9,1,1.1],'Printed frequency grid')
    for row,summary in zip(records,p['checks'],strict=True):
        j=min(range(len(grid['GHz'])),key=lambda i:abs(grid['GHz'][i]-row['GHz']))
        require(abs(grid['GHz'][j]-row['GHz'])<1e-8,'Frequency mismatch')
        for key in ['S11','S21']:
            delta=abs(complex(*row[key])-complex(*grid[key][j]))
            require(abs(delta-summary[key+'Error'])<1e-10,'Cross-solver comparison')
            reference=hf[key] if abs(row['GHz']-1)<1e-8 else hf['sweep'][key][j]
            delta=abs(complex(*row[key])-complex(*reference))
            require(abs(delta-summary[key+'HFSSerror'])<1e-10,'HFSS comparison')
    a=samples['array']
    require(a['gain'][0]>=max(a['gain'][1:]) and abs(a['gain'][0]-a['eigenGain'])<1e-7,'Array optimum')
    require(max(abs(p-1) for p in a['accepted']+a['radiated'])<0.001,'Array normalization')
    require(abs(a['gain'][0]-a['wireGain'][0])<0.15,'Independent image model')
    require(abs(a['gain'][0]-a['convergence'][-2]['gain'][0])<.01,'Array resolution')
    y=samples['yagi']
    require(y['pass'] and y['final']['realized_dBi']>y['seed']['realized_dBi'],'Yagi search')
    require(samples['huygens']['pass'],'Equivalent current reconstruction')
    plate=samples['plate']
    require(max(plate['energy_error'])<.005 and plate['mesh_change'][-1]<.02,'Plate energy or mesh')
    c=samples['coupling']
    require(c['passivity']<=1.000001 and c['modeError']<.005 and max(c['powerError'])<.02,'Two ports')
    lens=samples['lens']
    require(lens['refined']['gap']==max(lens['sweep'],key=lambda t:t['gain'])['gap'],'Lens sampling')
    for r in lens['sweep']+[lens['refined'],lens['bare']]:
        require(r['accepted']>0 and abs(r['radiated']/r['accepted']-1)<.01,'Lens power')
    pages=Links()
    pages.feed(read('docs/index.html'))
    for url in pages.urls:
        if url.startswith('#'):
            require(url[1:] in pages.ids,url)
        elif not url.startswith('https://'):
            require('docs/'+url in names,url)
    for n in names:
        if n.endswith('.md'):
            for ref in re.findall(r'\]\(([^)]+)\)',read(n)):
                if '://' in ref or ref.startswith('#'):
                    continue
                q=(ROOT/n).parent / ref.split('#')[0]
                require(q.resolve().relative_to(ROOT).as_posix() in names, n+' -> '+ref)
    d=data('record','results')
    validate(d)
    require(d==json.loads(read('validation/record.json')),'Record mismatch')
    g=data('gallery','gallery')
    for key in ['box','sphere','dipole']:
        m=g[key]
        require(len(m['faces'])==len(m['current'])==len(m['re'])==len(m['im']),key)
        require(all(len(t)==3 and min(t)>=0 and max(t)<len(m['vertices']) for t in m['faces']),key)
    require(len(g['sphere']['faces'])==2420 and len(g['box']['faces'])==1232,'Mesh mismatch')
    p=g['dipole']['pattern']
    require(len(p)==72 and all(len(row)==37 for row in p),'Angular grid')
    require(abs(g['dipole']['integratedGain']-1)<.02,'Gain integral')
    for i,row in enumerate(p):
        require(abs(row[18]-10**(d['dipole']['gainCut_dBi'][i*5]/10))<1e-5,'Gain sample')
    s=data('scattering','scattering')
    require(0<=s['relativeL2']<.03 and s['probes']==33,'Probe mismatch')
    require(len(s['sigma_m2'])==72 and all(len(row)==37 and min(row)>=0 for row in s['sigma_m2']),'Scattering')
    require(len(g['patch']['degrees'])==361 and len(g['patch']['freq'])==5,'Patch samples')
    checks=(OUT/'SHA256SUMS.txt').read_text().splitlines()
    require(len(checks)==7,'Artifact count')
    artifacts=[line.split('  ')[1] for line in checks]
    starter,=[n for n in artifacts if n.endswith('-Examples.zip')]
    lab,=[n for n in artifacts if n.endswith('-Lab.html')]
    payload=base64.b64encode((OUT/starter).read_bytes())
    require(b'data:application/zip;base64,'+payload+b'"' in (OUT/lab).read_bytes(),'Offline starter mismatch')
    for line in checks:
        digest,n=line.split('  ')
        require(sha(OUT/n)==digest,n)
        if n.endswith('.zip'):
            with zipfile.ZipFile(OUT/n) as z:
                require(z.testzip() is None,n)
                files=[x.removeprefix(NAME+'/') for x in z.namelist()]
                require(set(files)<=set(names),n)
                if n.endswith('-Reports.zip'):
                    require(sorted(files)==sorted('docs/challenges/'+c['id']+'.pdf' for c in cards),n)
                elif not n.endswith('Examples.zip'):
                    require(sorted(files)==names,'Inventory drift')
                else:
                    require(not any(f.startswith('docs/challenges/') or f.endswith('.js') for f in files),'Challenge solution leak')
                    require({'AGENTS.md','docs/API.md','prompts/README.md'}<=set(files),'Starter context')
                    require(all(f in files for f in names if f.startswith('src/')),'Starter source')
                for f in files:
                    require(hashlib.sha256(z.read(NAME+'/'+f)).hexdigest()==sha(ROOT/f),f)
    print('Passed internal links, current meshes, pattern cuts, probe comparison, archived files and checksums.')


if __name__=='__main__':
    check()
