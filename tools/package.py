"""Build the local preview. Only inventory entries are ever exported."""
import argparse
import base64
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'dist'
NAME = 'CAESAR-OpenMoM'
PROJECTS = 'src/matlab/projects/'
DATA = ROOT / 'validation/record.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    return (ROOT / name).read_text(encoding='utf-8-sig')


def require(flag, message):
    if not flag:
        raise ValueError(message)


def inventory():
    names = read('tools/public.txt').splitlines()
    require(len(names) == len(set(n.lower() for n in names)), 'Duplicate path')
    for n in names:
        p = ROOT / n
        require(p.resolve().is_relative_to(ROOT) and p.resolve() == p and
                p.is_file() and p.relative_to(ROOT).as_posix() == n, n)
        require(not n.startswith(('build/', 'dist/')) and
                p.suffix.lower() in {'.c','.h','.m','.md','.py','.yml','.cff',
                                     '.tex','.bib','.pdf','.csv','.png','.mat',
                                     '.txt','.toml','.cmd','.zip','.json','.html','.js','.css',''}, n)
        if p.suffix.lower() not in {'.mat','.pdf','.png','.zip'}:
            require(not re.search(r'(?i)[a-z]:[\\/]+(?:users|xilinx|program files)|/(?:home|users)/|[-]{5}BEGIN .*PRIVATE KEY', read(n)), n)
    return sorted(names)


def validate(d):
    require(d['mode']=='full', 'Need full run')
    a, b, s = d['dipole'], d['box'], d['sphere']
    require(abs(complex(*a['ohm'])-complex(89.3257,41.1485))<.05 and
            abs(a['gain_dBi']-2.1835)<.005 and abs(a['load_uW']-15.693658)<.02
            and 0 <= a['apertureRelativeError']<.001 and 0 <= a['residual']<1e-9, 'Dipole regression')
    require(len(a['gainCut_dBi'])==361 and all(math.isfinite(x) for x in a['gainCut_dBi']), 'Pattern')
    require(len(b['relativeRMS'])==3 and all(0<=x<t for x,t in zip(b['relativeRMS'],[.005,.012,.006])), 'Box')
    require(len(s['relativeL2'])==2 and all(0<=x<.015 for x in s['relativeL2']), 'Sphere')
    require(len(s['Ex'])==len(s['mieEx'])==len(s['zLambda'])>100, 'Samples')
    require(all(math.isfinite(v) for key in ('Ex','mieEx','zLambda') for v in s[key]), 'Fields')


def archive(target, names):
    with zipfile.ZipFile(target,'w') as z:
        for n in names:
            info=zipfile.ZipInfo(NAME+'/'+n, date_time=(2026,1,1,0,0,0))
            info.create_system=3
            info.external_attr=0o100644 << 16
            z.writestr(info,(ROOT/n).read_bytes(),compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(target) as z:
        require(z.testzip() is None and len(z.namelist())==len(names),'Archive integrity')
        for n in names:
            require(z.read(NAME+'/'+n)==(ROOT/n).read_bytes(), n)


def context(version,names):
    sections=[f'# CAESAR OpenMoM · {version}\n\nPortable reading copy. Extract the source archive to execute code. All paths refer to its root.']
    for n in ['AGENTS.md','START_HERE.md','docs/API.md','validation/README.md','docs/VISUALS.md',
              'prompts/README.md',PROJECTS+'Example1_dipole_antenna.m','PROVENANCE.md',
              'LICENSE','LICENSE-DOCUMENTATION']:
        body=read(n)
        if n.endswith('.m'):
            body='~~~matlab\n'+body+'\n~~~'
        sections.append('## '+n+'\n\n'+body)
    sections.append('## Source index\n\n'+'\n'.join('- '+n for n in names if n.startswith('src/')))
    return '\n\n---\n\n'.join(sections)+'\n'


def reference_scripts():
    scripts={}
    for i,key in enumerate(['dipole','sphere','box'],1):
        path,=(ROOT/PROJECTS).glob(f'Example{i}_*.m')
        scripts[key]=[path.name,base64.b64encode(path.read_bytes()).decode()]
    return 'window.referenceScripts='+json.dumps(scripts)+';\n'


def standalone(target,starter=None):
    """Build a portable lab with embedded local assets and downloadable notes."""
    page=read('docs/index.html')
    if starter:
        link='data:application/zip;base64,'+base64.b64encode(starter.read_bytes()).decode()
        page=page.replace('<!-- starter -->',f'<a class="button" download="{starter.name}" href="{link}">Get the Examples ZIP ↓</a>')
    else:
        page=page.replace('<head>','<head><meta name="robots" content="noindex,nofollow">')
        page=page.replace('<script src="references.js"></script>','')
        page=re.sub(r'<a [^>]*href="main.pdf">.*?</a>','',page)
        page=re.sub(r'<a [^>]*href="Context.txt">.*?</a>','the reading guide',page)
        page=re.sub(r'<p class="note"><a id="reference-source">.*?</p>','',page)
        page=page.replace('<div class="actions">the reading guide</div>','')
        page=page.replace('<!-- starter -->','Use the separate Examples ZIP from your host.')
        page=page.replace('Local development preview','Colleague review')
        page=page.replace('<main id="top">','<main id="top"><p class="note"><b>Private review</b> · Please keep this copy within the review group. Try a plot, a PDF and a custom prompt. Solver code is distributed separately.</p>')
    page=page.replace('<link rel="stylesheet" href="style.css">','<style>'+read('docs/style.css')+'</style>')
    embedded={}
    for path in sorted((ROOT/'docs/challenges').iterdir()):
        if not starter and path.suffix=='.zip':
            continue
        if (path.suffix not in ('.pdf','.png') and path.name!='pythonmom.zip') or path.relative_to(ROOT).as_posix() not in read('tools/public.txt').splitlines():
            continue
        mime={'.zip':'application/zip','.pdf':'application/pdf','.png':'image/png','.m':'text/plain'}[path.suffix]
        embedded['challenges/'+path.name]='data:'+mime+';base64,'+base64.b64encode(path.read_bytes()).decode()
    page=page.replace('<script src="projects.js">','<script>window.embedded='+json.dumps(embedded)+'</script><script src="projects.js">')
    for name in ['references.js','projects.js','samples.js','record.js','gallery.js','scattering.js','viewer.js','explore.js']:
        page=page.replace('<script src="'+name+'"></script>','<script>'+read('docs/'+name)+'</script>')
    for name,mime in [('Example5/Current.png','image/png'),('Example5/Impedance.png','image/png'),
                      ('Context.txt','text/plain'),('main.pdf','application/pdf')]:
        data='data:'+mime+';base64,'+base64.b64encode((ROOT/'docs'/name).read_bytes()).decode()
        if name.endswith(('.pdf','Impedance.png')):
            page=page.replace('href="'+name+'"','download="'+Path(name).name+'" href="'+data+'"')
        else:
            page=page.replace('"'+name+'"','"'+data+'"')
    target.write_text(page,encoding='utf8',newline='\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refresh',action='store_true',help='Adopt reviewed local MATLAB run')
    parser.add_argument('--context',action='store_true',help='Regenerate reading copy only, then build')
    args=parser.parse_args()
    version=re.search(r'^version: "([0-9A-Za-z.-]+)"$', read('CITATION.cff'),re.M)[1]
    if args.refresh:
        d=json.loads(read('build/full.json'))
        validate(d)
        q=json.loads(read('build/quick.json'))
        require(q['mode']=='quick' and abs(q['dipole']['gain_dBi']-d['dipole']['gain_dBi'])<1e-6,'Quick mismatch')
        d['sha256']={p.relative_to(ROOT).as_posix():sha(p) for p in sorted((ROOT/'src').rglob('*'))
                     if p.is_file() and p.suffix in {'.m','.c','.h','.mat','.csv'}}
        d['sha256']['caesar_verify.m']=sha(ROOT/'caesar_verify.m')
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf8',newline='\n')
        (ROOT/'docs/record.js').write_text('window.results='+json.dumps(d,allow_nan=False)+';\n',encoding='utf8',newline='\n')
    context_path=ROOT/'docs/Context.txt'
    if args.refresh or args.context:
        context_path.write_text(context(version,read('tools/public.txt').splitlines()),encoding='utf8',newline='\n')
        (ROOT/'docs/references.js').write_text(reference_scripts(),encoding='utf8',newline='\n')
    require(read('docs/references.js')==reference_scripts(),'Refresh the three MATLAB references with --context')
    names=inventory()
    require(read('docs/Context.txt')==context(version,names),'Use --context to update portable context')
    d=json.loads(DATA.read_bytes())
    validate(d)
    require(json.loads(read('docs/record.js').removeprefix('window.results=').rstrip(';\n'))==d,'Viewer data drift')
    expected={n for n in names if n.startswith('src/')} | {'caesar_verify.m'}
    require(expected==set(d['sha256']),'Source inventory mismatch')
    for n,h in d['sha256'].items():
        require(sha(ROOT/n)==h,'Evidence is stale for '+n)
    OUT.mkdir(exist_ok=True)
    from report import render
    base=NAME+'-'+version
    files=[OUT/(base+tag) for tag in ['.zip','-Examples.zip','-Context.md','-Theory.pdf','-Validation.pdf']]
    archive(files[1],[n for n in names if n.startswith(('src/','docs/Example5/')) or n in
                       {'START_HERE.md','AGENTS.md','docs/API.md','LICENSE','LICENSE-DOCUMENTATION',
                        'CITATION.cff','caesar_verify.m','PROVENANCE.md','verify_receiver.m','verify_patch_replay.m','verify_reactions.m',
                        'prompts/README.md','docs/main.pdf','docs/main.tex','docs/MyBibFile.bib','docs/RELEASE.md','docs/VISUALS.md'}])
    if args.context:
        shutil.copyfile(files[1],ROOT/'docs/Examples.zip')
    with zipfile.ZipFile(files[1]) as built, zipfile.ZipFile(ROOT/'docs/Examples.zip') as site:
        require(site.namelist()==built.namelist() and all(
            site.read(n)==built.read(n) for n in built.namelist()),
            'Refresh docs/Examples.zip with --context')
    archive(files[0],names)
    shutil.copyfile(context_path,files[2])
    shutil.copyfile(ROOT/'docs/main.pdf',files[3])
    render(files[4],version,d)
    files.append(OUT/(base+'-Lab.html'))
    standalone(files[-1],files[1])
    files.append(OUT/(base+'-Reports.zip'))
    archive(files[-1],[n for n in names if n.startswith('docs/challenges/') and n.endswith('.pdf')])
    checks=''.join(sha(f)+'  '+f.name+'\n' for f in files)
    (OUT/'SHA256SUMS.txt').write_text(checks,encoding='ascii',newline='\n')
    print(len(names),'source files verified')
    print(checks)


if __name__=='__main__':
    main()
