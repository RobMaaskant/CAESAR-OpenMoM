"""Build a source-free solver preview for sharing with authorized reviewers."""
import zipfile
from package import OUT, require, standalone

def main():
    directory=OUT/'review'
    directory.mkdir(exist_ok=True,parents=True)
    index=directory/'index.html'
    standalone(index)
    html=index.read_text(encoding='utf8')
    # Drop the inactive local download handler as well as its payload.
    start=html.index(' if(window.referenceScripts){')
    end=html.index(' model=name;',start)
    html=html[:start]+html[end:]
    index.write_text(html,encoding='utf8',newline='\n')
    for term in ('application/zip;base64,','data:text/plain;base64,','window.referenceScripts=',
                 'href="main.pdf"','href="Context.txt"','<script src=', 'function d=mie_challenge'):
        require(term not in html,'Unexpected embedded content '+term)
    require(html.count('data:application/pdf;base64,')==10,'Unexpected PDF count')
    with zipfile.ZipFile(directory/'colleague-preview.zip','w',zipfile.ZIP_DEFLATED) as z:
        z.write(index,'index.html')
        z.writestr('_headers','/*\n  X-Robots-Tag: noindex, nofollow\n  Cache-Control: private, no-store\n')
    print('Preview includes reports, plots, JavaScript and numerical records. Restrict access before deployment.')

if __name__=='__main__':
    main()
