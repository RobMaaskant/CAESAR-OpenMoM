"""One-page summary derived from an executed full verification record."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor


def render(target,version,d):
    c=Canvas(str(target),pagesize=(595,842),invariant=True)
    c.setTitle('CAESAR OpenMoM | Numerical verification')
    c.setAuthor('CAESAR OpenMoM')
    ink,blue,muted='#102940','#036E75','#435974'
    def line(y,text,size=11,bold=False,color=ink,x=42):
        c.setFillColor(HexColor(color))
        c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
        c.drawString(x,y,text)
    def rule(y):
        c.setStrokeColor(HexColor('#C7D7DB'))
        c.line(42,y,553,y)
    a,b,s=d['dipole'],d['box'],d['sphere']
    line(794,'CAESAR   /   OpenMoM      +      '+version,12,True,blue)
    line(748,'Numerical verification',29,True)
    line(724,'MATLAB '+d['matlab']+'   /   '+d['platform']+'   /   caesar_verify(\'full\')',10,False,muted)
    rule(704)
    line(674,'01   Half-wave strip at 1 GHz',16,True)
    line(647,'Input impedance',10,True,muted)
    line(647,'Peak gain in xy',10,True,muted,253)
    line(647,'Matched load',10,True,muted,415)
    line(624,'%.4f + j%.4f ohm'%tuple(a['ohm']),14,True,blue)
    line(624,'%.4f dBi'%a['gain_dBi'],14,True,blue,253)
    line(624,'%.6f uW'%a['load_uW'],14,True,blue,415)
    line(596,'Relative solve residual %.2e. Effective aperture and receive-power mismatch %.2e.'%
         (a['residual'],a['apertureRelativeError']),10)
    line(578,'The power comparison checks normalization using the same simulated gain.',10)
    rule(555)
    line(525,'02   Dielectric sphere against Mie theory',16,True)
    line(500,'Relative complex L2 error along z. The plot shows only the electric field magnitude.',10)
    for i,(tag,e) in enumerate(zip(['Ex','Hy'],s['relativeL2'])):
        line(475,tag+'   %.3f%%'%(100*e),14,True,blue,42+i*130)
    line(475,'Limit per component   1.5%',10,False,muted,360)
    peak=max(max(s['Ex']),max(s['mieEx']))
    for values,color,width in [(s['mieEx'],ink,2.4),(s['Ex'],'#12A69B',1)]:
        c.setStrokeColor(HexColor(color))
        c.setLineWidth(width)
        path=c.beginPath()
        for i,(z,v) in enumerate(zip(s['zLambda'],values)):
            (path.moveTo if i==0 or z-s['zLambda'][i-1]>.015 else path.lineTo)(42+(z+5)*51,382+78*v/peak)
        c.drawPath(path)
    line(362,'-5 wavelengths',9,False,muted)
    line(362,'Mie',9,True,ink,248)
    line(362,'MoM',9,True,blue,295)
    line(362,'+5 wavelengths',9,False,muted,487)
    rule(343)
    line(313,'03   Interior cancellation in the PEC box',16,True)
    line(290,'RMS total field relative to the incident wave at the sampled interior points.',10)
    for i,(name,e,lim) in enumerate(zip(['EFIE','MFIE','CFIE'],b['relativeRMS'],[.5,1.2,.6])):
        x=42+i*172
        line(265,name,11,True,muted,x)
        line(242,'%.3f%%'%(100*e),15,True,blue,x)
        line(224,'Limit %.1f%%'%lim,10,False,muted,x)
    rule(201)
    line(171,'Limits of this evidence',14,True)
    line(148,'These checks apply to the included meshes and excitations. The two patch studies',11)
    line(131,'remain experimental. Their port discrepancies are outside the acceptance suite.',11)
    line(103,'See validation/record.json for the raw samples and source hashes.',10,False,muted)
    rule(77)
    line(53,'CAESAR OpenMoM    /    Development preview    /    CC BY 4.0',9,True,blue)
    c.save()
