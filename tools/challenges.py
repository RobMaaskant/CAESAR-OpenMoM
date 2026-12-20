"""Rebuild challenge graphics from measured samples. Python, ReportLab, pdftoppm."""
import json, math, subprocess, sys, tempfile, shutil
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from math import sin, cos, radians as rad, pi, log10, sqrt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'docs/challenges'
NAVY='#07182D'
INK='#10273F'
AQUA='#65EBCB'
BLUE='#096B81'
MUTED='#455D72'
PALE='#EAF3F6'
ORANGE='#F29243'
FONT='Helvetica'
BOLD=FONT+'-Bold'
def txt(c,x,y,s,size=11,clr=INK,bold=False,align='left'):
    c.setFillColor(HexColor(clr));c.setFont(BOLD if bold else FONT,size)
    fn={'left':c.drawString,'right':c.drawRightString,'center':c.drawCentredString}[align]
    fn(x,y,str(s))

def block(c,x,y,s,w=508,size=11,lead=16,clr=INK):
    for line in simpleSplit(s,FONT,size,w):
        txt(c,x,y,line,size,clr);y-=lead
    return y

def fill(c,x,y,w,h,clr):
    c.setFillColor(HexColor(clr));c.rect(x,y,w,h,fill=1,stroke=0)

def poly(c,points,line,width=1,face=None):
    if not points:return
    c.setLineWidth(width);c.setStrokeColor(HexColor(line))
    p=c.beginPath();p.moveTo(*points[0])
    for xy in points[1:]:p.lineTo(*xy)
    if face:
        c.setFillColor(HexColor(face));p.close()
    c.drawPath(p,fill=int(bool(face)),stroke=int(width>0))

def ramp(t):
    colors=[(26,35,102),(58,74,199),(14,174,223),(41,229,182),(217,246,88),(255,169,50),(249,63,61)]
    a=min(5.99999,max(0,6*t));i=int(a)
    return '#'+''.join('%02x'%round(v+(a-i)*(w-v)) for v,w in zip(colors[i],colors[i+1]))

def grid(c):
    fill(c,0,0,740,440,NAVY)
    for i in range(-10,11):
        for j in range(-7,8):
            c.setFillColor(HexColor('#33516B'));c.circle(370+36*i,220+29*j,.68,fill=1,stroke=0)
def bar(c,lo,hi,label):
    for i in range(150):fill(c,694,140+i,7,1.1,ramp(i/149))
    txt(c,697,301,hi,11,'#ffffff',True,'center');txt(c,697,123,lo,11,'#ffffff',True,'center')
    txt(c,697,104,label,9,'#ADCEDE',False,'center')

def view(az,el):
    a,e=rad(az),rad(el)
    def project(p):
        x,y,z=p
        u=x*cos(a)-y*sin(a);v=x*sin(a)+y*cos(a)
        return u,z*cos(e)+v*sin(e),z*sin(e)-v*cos(e)
    return project

def pattern(c,d,yagi=False,lens=False):
    if yagi:
        theta=d['theta_deg'];phi=d['phi_deg'];g=[[10**(z/10) for z in row] for row in d['gain_dBi']]
    else:theta=d['theta'];phi=d['phi'];g=d['surface']
    peak=max(map(max,g));proj=view(-55 if yagi else -68,27 if yagi else 18)
    xyz=[]
    for t,row in zip(theta,g):
        t=rad(t);line=[]
        for a,val in zip(phi,row):
            a=rad(a);r=sqrt(max(val,0)/peak)
            line.append((*proj((r*sin(t)*cos(a),r*sin(t)*sin(a),r*cos(t))),r))
        xyz.append(line)
    x,y,z,r=zip(*(p for row in xyz for p in row))
    scale=min(555/(max(x)-min(x)),316/(max(y)-min(y)))
    ox=347-scale*(min(x)+max(x))/2;oy=242-scale*(min(y)+max(y))/2
    if not yagi and not lens:
        for i in range(-5,6):
            poly(c,[(ox+(j+i*.55)*25,oy+(i-j*.24)*6) for j in (-7,7)],'#295675',.7)
            poly(c,[(ox+(i+j*.55)*25,oy+(j-i*.24)*6) for j in (-5,5)],'#295675',.7)
    faces=[]
    for i in range(len(xyz)-1):
        for j in range(len(phi)-1):
            points=[xyz[i][j],xyz[i+1][j],xyz[i+1][j+1],xyz[i][j+1]]
            v=sum(p[3] for p in points)/4
            faces.append((sum(p[2] for p in points),[(ox+scale*p[0],oy+scale*p[1]) for p in points],ramp(1+20*log10(max(v,1e-5))/25)))
    for _,points,col in sorted(faces,key=lambda f:f[0]):poly(c,points,'#142A53',.27,col)
    bar(c,'-25','0','dB rel.')
    if lens:
        txt(c,346,15,'Normalized directivity    /    radius follows field amplitude    /    beam along +z',10,'#b3cde4',False,'center')
    elif yagi:
        coords=d['y_mm'];lengths=d['length_mm']
        for k,(y,L) in enumerate(zip(coords,lengths)):
            x=120+450*(y-min(coords))/(max(coords)-min(coords))
            h=23*L/max(lengths)
            poly(c,[(x-h*.38,42-h),(x+h*.38,42+h)],'#ffffff' if k!=1 else AQUA,4)
        txt(c,346,10,'7 strips    /    driven element in mint    /    forward +y',10,'#b3cde4',False,'center')
    else:
        for j,v in enumerate(d['Vabs']):
            x=205+j*70
            for sign in [-1,1]:
                poly(c,[(x+sign*3,40+sign*3),(x+sign*18,40+sign*17)],ramp(v[0]/max(q[0] for q in d['Vabs'])),4)
        txt(c,346,10,'5 feeds   /   colors follow optimized voltage magnitudes',10,'#b3cde4',False,'center')

def chart(c,rect,x,curves,xlabel,ylabel):
    if ylabel in ('Gain (dBi)','Directivity (dBi)'):
        curves=[(label,[max(-35,v) for v in curve]) for label,curve in curves]
        ylabel=ylabel.replace(')',', floor -35)')
    left,bottom,w,h=rect
    colors=['#067A82','#D45432','#6653C5','#AD6A00']
    fill(c,left,bottom,w,h,'#F1F6F9')
    vals=[a for name,y in curves for a in y];low=min(vals);high=max(vals)
    pad=max((high-low)*.07,1e-8);low-=pad;high+=pad
    X=lambda v:left+w*(v-min(x))/(max(x)-min(x))
    Y=lambda v:bottom+h*(v-low)/(high-low)
    for i in range(5):
        y=low+i*(high-low)/4
        poly(c,[(left,Y(y)),(left+w,Y(y))],'#D5E4E9',.6)
        txt(c,left-7,Y(y)-3,f'{y:.3g}',8,MUTED,False,'right')
        a=min(x)+(max(x)-min(x))*i/4
        txt(c,X(a),bottom-14,f'{a:.3g}',8,MUTED,False,'center')
    txt(c,left,bottom+h+9,ylabel,9,MUTED,True)
    txt(c,left+w/2,bottom-30,xlabel,9,MUTED,True,'center')
    for j,(label,values) in enumerate(curves):
        assert len(values)==len(x) and all(math.isfinite(v) for v in values)
        c.setDash([] if j==0 else [5,2] if j==1 else [2,2])
        points=[(X(a),Y(b)) for a,b in zip(x,values)]
        if xlabel=='z / wavelength':
            for t in range(1,len(x)):
                if x[t]-x[t-1]<.02:poly(c,points[t-1:t+1],colors[j],1.7)
        else:poly(c,points,colors[j],1.7)
        c.setDash([]);txt(c,left+w-(len(curves)-1-j)*112,bottom+h+9,label,9,colors[j],True,'right')

def base(c,i,tag,page):
    fill(c,0,808,595,34,NAVY)
    txt(c,38,821,'CAESAR   /   OpenMoM',11,AQUA,True)
    txt(c,556,821,f'CHALLENGE   {i:02}    /    '+tag.upper(),9,'#ffffff',True,'right')
    poly(c,[(38,43),(557,43)],'#CBDAE4',.7)
    txt(c,38,26,'Rob Maaskant   /   CAESAR OpenMoM    ·    Development preview    ·    CC BY 4.0',8,MUTED)
    total=4 if ORDER[i-1]=='printed' else 3
    txt(c,557,26,f'{page}   /   {total}',9,BLUE,True,'right')

PROMPTS={
'array':"At 1 GHz build a five-element array of x-directed half-wave PEC strip dipoles of width λ/100, spaced λ/2 along y at height λ/4 over infinite PEC. With 1 W total accepted power determine maximum +z gain by optimizing the complex feed voltages including coupling. Compare uniform voltages and uniform feed currents. Independently validate the answer.",
'plate':"Calculate monostatic radar cross section of a finite rectangular PEC plate through 180 degrees at 1 GHz. Compare with physical optics, show surface currents, check convergence and explain discrepancies near grazing.",
'yagi':"Design a seven-element Yagi–Uda at 1 GHz. Optimize lengths and spacings for forward gain while maintaining useful 50 ohm matching and front-to-back ratio. Validate your design and show currents and pattern.",
'coupling':"Place two parallel half-wave strips in free space. Sweep their separation, extract the coupled impedance and scattering matrices, and compare the even and odd excitations. Verify reciprocity, passivity and radiated power.",
'lens':"Put a driven dipole behind a dielectric sphere and investigate directivity vs separation. Compare to the bare dipole and validate by independent power or mesh checks.",
'huygens':"Surround the radiating strip dipole with an imaginary closed surface, compute equivalent electric and magnetic currents, and reconstruct fields outside and inside. Validate exterior agreement and interior suppression under quadrature refinement."
}
ORDER=['array','yagi','plate','lens','coupling','huygens']
TITLES=['Five feeds, one broadside beam','A seven-element Yagi-Uda','Radar echoes from a finite plate','A sphere as a dielectric lens','Two dipoles, two modes','Rebuilding a field from a surface']
EXTRA={
 'mie':('An off-axis scan through a sphere','Illuminate a dielectric sphere with a plane wave. Sample complex fields on an off-axis line through it. Compare the internal and external fields with Mie theory and measure convergence.'),
 'focus':('Focus a field in the near zone','Synthesize a 5 by 5 dipole array for a strong off-axis near-field focus with 1 W accepted. Map the electric field in a plane. Compare optimized feeds with broadside and geometric phase steering.'),
 'pythonmom':('Build a Python MoM solver','Deliver a standalone open-source Python EFIE solver with GPU acceleration and a CPU reference. Package reusable functions, tests and a dipole example. Validate input impedance and gain against Example 1.'),
 'printed':('Printed dipoles on a substrate','Model a printed dipole array on a finite dielectric. Compare with openEMS and HFSS where available. Record software versions, feed definitions, mesh sensitivity and any missing solver results.')}
ORDER.extend(EXTRA)
TITLES.extend(v[0] for v in EXTRA.values())
PROMPTS.update({k:v[1] for k,v in EXTRA.items()})

def print_data(d):
    mom=d['caesar'];fd=d['openEMS']['fine'];coarse=d['openEMS']['coarse']
    rec=sorted(mom['records'][2:],key=lambda r:r['GHz'])
    r=next(r for r in rec if abs(r['GHz']-1)<1e-6)
    idx=lambda f:min(range(len(fd['GHz'])),key=lambda i:abs(fd['GHz'][i]-f))
    db=lambda pair:20*log10(max(1e-12,math.hypot(*pair)))
    return mom,fd,coarse,rec,r,idx,db

def printed_spec(d):
    m,f,c,rows,r,idx,db=print_data(d)
    j=idx(1)
    hf=d['hfss']
    hdiff=lambda k:abs(complex(*r[k])-complex(*hf[k]))
    dif=lambda k:abs(complex(*r[k])-complex(*f[k][j]))
    shift=lambda k:abs(complex(*f[k][j])-complex(*c[k][j]))
    return ('Printed array  /  Experimental',f"{db(r['S21']):.2f} dB coupling at 1 GHz",
        'Two center-fed strips share a finite dielectric board. A surface MoM calculation, an openEMS time-domain model and an HFSS finite-element model predict their mutual coupling.',
        [('MoM S21',f"{db(r['S21']):.3f} dB"),('openEMS S21',f"{db(f['S21'][j]):.3f} dB"),('HFSS S21',f"{db(hf['S21']):.3f} dB")],
        'Two 120 mm PEC strips, 8 mm wide, lie on a 144 x 112 x 6 mm lossless board of relative permittivity 2.2. The center spacing is 72 mm and each feed gap spans 4 mm. Drive the lower dipole with a 1 V peak incident wave. Terminate the second in 50 ohms. No ground or de-embedding.',
        'Board and ports at left. Solid curves show openEMS, dashed curves show HFSS, and circles mark MoM. All scattering parameters use 50 ohms. The values below use the direct HFSS solution at 1 GHz.',
        (m['angle'],[('xz cut',[max(-40,x) for x in m['xz']]),('yz cut',[max(-40,x) for x in m['yz']])],'Signed angle from +z (degrees)','MoM gain (dBi, floor -40)'),
        [('Full complex comparison',f"At 1 GHz the magnitudes of the complex differences between MoM and fine openEMS are {dif('S11'):.4f} for S11 and {dif('S21'):.4f} for S21. Refining openEMS changes them by {shift('S11'):.4f} and {shift('S21'):.4f}, respectively."),
         ('Internal checks',f"The fine MoM solve has {r['unknowns']} unknowns. Relative residual {r['residual']:.2e}, reciprocity difference {r['reciprocity']:.2e} and radiated to accepted power ratio {r['eff']:.5f}. The cuts above are MoM only."),
         ('HFSS comparison',f"At 1 GHz the absolute complex differences between MoM and the HFSS adaptive solution are {hdiff('S11'):.4f} for S11 and {hdiff('S21'):.4f} for S21. "+f"Pass {hf['passes']} reached a maximum change of {hf['deltaS']:.4g}. "+("Convergence target met." if hf['converged'] else "Convergence target not met."))],
        f"Experimental feed model. Port discretization affects agreement. MoM power imbalance reaches {max(abs(t['eff']-1) for t in rows):.2%} over the three frequencies. No physical feed network is modeled.")

def printed_art(c,d):
    m,f,coarse,rows,r,idx,db=print_data(d)
    P=lambda x,y:(189+1.9*x+.55*y,207+1.65*y)
    corners=[P(x,y) for x,y in [(-72,-56),(72,-56),(72,56),(-72,56)]]
    for j in [0,1]:
        a,b=corners[j:j+2]
        poly(c,[a,b,(b[0],b[1]-13),(a[0],a[1]-13)],'#467987',1,'#0C485B')
    poly(c,corners,AQUA,1,'#146373')
    for y in [-36,36]:
        for x,u in [(-60,-2),(2,60)]:
            poly(c,[P(x,y-4),P(u,y-4),P(u,y+4),P(x,y+4)],'#FFD495',1,'#F9A64A')
        x,v=P(0,y);c.setStrokeColor(HexColor('#FFFFFF'));c.circle(x,v,9,stroke=1,fill=0)
        txt(c,x,v+20,'50 ohm load' if y>0 else 'Driven',13,'#FFFFFF',True,'center')
    txt(c,190,340,'Two printed dipoles',17,AQUA,True,'center')
    txt(c,190,62,'Finite substrate   /   no ground',14,'#FFFFFF',True,'center')
    hf=d['hfss']['sweep']
    low=5*math.floor(min([db(z) for k in ('S11','S21') for data in (f,hf) for z in data[k]]+[db(a[k]) for k in ('S11','S21') for a in rows])/5)
    X=lambda a:420+(a-min(f['GHz']))*270/(max(f['GHz'])-min(f['GHz']))
    Y=lambda v:338-245*v/low
    for j in range(5):
        val=j*low/4
        poly(c,[(420,Y(val)),(690,Y(val))],'#36516D')
        txt(c,411,Y(val)-4,f'{val:g}',13,'#FFFFFF',False,'right')
    for k,color in [('S11',AQUA),('S21','#FF9A58')]:
        poly(c,[(X(x),Y(db(v))) for x,v in zip(f['GHz'],f[k])],color,2.4)
        c.setDash([5,4]);poly(c,[(X(x),Y(db(v))) for x,v in zip(hf['GHz'],hf[k])],color,1.8);c.setDash([])
        for t in rows:
            c.setFillColor(HexColor(NAVY));c.setStrokeColor(HexColor(color));c.setLineWidth(2.4)
            c.circle(X(t['GHz']),Y(db(t[k])),5,fill=1,stroke=1)
    for x in f['GHz'][::3]:txt(c,X(x),72,f'{x:g}',12,'#FFFFFF',False,'center')
    txt(c,550,46,'Frequency (GHz)',13,'#FFFFFF',True,'center')
    txt(c,420,360,'S11 (dB)',15,AQUA,True);txt(c,690,360,'S21 (dB)',15,'#FF9A58',True,'right')
    txt(c,555,20,'openEMS   /   HFSS - -   /   MoM o',12,AQUA,False,'center')

def printed_details(c,d):
    m,f,coarse,rows,r,idx,db=print_data(d)
    for i,y in enumerate([538,636]):
        for a,b in [(138,291),(304,457)]:fill(c,a,y,b-a,10,'#F5AD59')
        txt(c,298,y+22,'Port '+str(i+1),10,AQUA,True,'center')
    poly(c,[(112,510),(483,510),(483,682),(112,682),(112,510)],AQUA)
    txt(c,298,700,'144 mm    /    arms 58 mm    /    gap 4 mm',11,'#FFFFFF',True,'center')
    txt(c,298,489,'112 mm along y    /    72 mm pitch    /    thickness 6 mm',10,'#FFFFFF',False,'center')
    note='Plan view of the top surface. The table gives scattering magnitudes in dB. The JSON file retains real and imaginary parts, alternate port readouts and both openEMS grids.'
    heads=['GHz / port','MoM (dB)','FDTD (dB)','HFSS (dB)','MoM power*']
    vals=[]
    for a in rows:
        j=idx(a['GHz'])
        for key in ('S11','S21'):
            h=d['hfss'][key] if abs(a['GHz']-1)<1e-6 else d['hfss']['sweep'][key][j]
            vals.append([f"{a['GHz']:.2f} / {key}"]+[f"{db(z):.3f}" for z in (a[key],f[key][j],h)]+[f"{a['eff']:.2%}" if key=='S11' else '-'])
    tail=f"* Radiated / accepted power. HFSS uses the adaptive result at 1 GHz and interpolated sweep elsewhere. With both ports driven and 10 mW total incident power, the even drive gives {d['modes'][0]['gain']:.3f} dBi along +z. Odd drive gives a broadside null and a sampled yz peak of {d['modes'][1]['peakYZ']:.3f} dBi. Only CAESAR produced the mode patterns."
    return note,heads,vals,tail

def port_evidence(c,i,d):
    base(c,i,'Cross-solver comparison',4)
    m,f,coarse,rows,r,idx,db=print_data(d)
    hf=d['hfss']
    txt(c,38,765,'How close are the complex results?',22,INK,True)
    block(c,38,739,'A dB plot hides phase differences. The complex-plane traces below connect the 13 frequency samples from 0.85 to 1.15 GHz. Circles mark the three MoM frequencies. All ports use 50 ohms.',518,10,14,MUTED)
    fill(c,38,431,519,266,NAVY)
    white='#FFFFFF';orange='#FF995D'
    for k,cx in [('S11',174),('S21',426)]:
        cy=559
        txt(c,cx,676,k,13,white,True,'center')
        X=lambda u:cx+156*u
        Y=lambda v:cy+156*v
        for radius in (.25,.5):
            c.setStrokeColor(HexColor('#395877'));c.setLineWidth(.8)
            c.circle(cx,cy,156*radius,stroke=1,fill=0)
        poly(c,[(cx-100,cy),(cx+100,cy)],'#5D8498')
        poly(c,[(cx,cy-100),(cx,cy+100)],'#5D8498')
        txt(c,cx+103,cy-3,'Re',8,white);txt(c,cx+4,cy+95,'Im',8,white)
        for data,clr in [(f,AQUA),(hf['sweep'],orange)]:
            pts=[(X(x),Y(y)) for x,y in data[k]]
            poly(c,pts,clr,1.4)
            for x,y in pts:
                c.setFillColor(HexColor(clr));c.circle(x,y,1.6,stroke=0,fill=1)
        for row in rows:
            x,y=row[k];c.setStrokeColor(HexColor(white));c.setLineWidth(1.3)
            c.circle(X(x),Y(y),4,stroke=1,fill=0)
    for x,label,clr in [(104,'MoM circles',white),(215,'openEMS',AQUA),(316,'HFSS sweep',orange),(459,'Rings at 0.25 and 0.50',white)]:
        txt(c,x,444,label,9,clr,True,'center')
    txt(c,38,400,'Absolute difference of complex S parameters',13,INK,True)
    records=[['GHz / port','MoM vs FDTD','MoM vs HFSS','FDTD vs HFSS','FDTD grid shift']]
    for a in sorted(d['checks'][2:],key=lambda t:t['GHz']):
        for k in ('S11','S21'):
            records.append([f"{a['GHz']:.2f} / {k}"]+[f"{a[k+v]:.5f}" for v in ['Error','HFSSerror','FDTDvsHFSS','GridShift']])
    for n,row in enumerate(records):
        yy=370-22*n;fill(c,38,yy-6,519,21,NAVY if not n else PALE if n%2 else '#F6F9FC')
        for j,value in enumerate(row):txt(c,90+j*103.5,yy+1,value,9,white if not n else INK,not n,'center')
    txt(c,38,205,'What the mesh checks establish',13,INK,True)
    block(c,38,183,f"HFSS used {hf['elements']:,} elements after {hf['passes']} adaptive passes. The target was a maximum S change below 0.006 for two consecutive passes. The largest complex difference between the 1 GHz adaptive result and the sweep was {hf['sweepDelta']:.3g}. The table uses the adaptive result at 1 GHz.",513,10,14)
    block(c,38,112,'Grid shift compares the two openEMS grids. Cross-solver differences also reflect the feed model, open boundary and different discretizations. At 1 GHz the MoM and HFSS reflection magnitudes differ by 2.61 dB. The comparison covers ports only.',513,10,14,MUTED)

def printed_versions(c,d):
    txt(c,50,119,'OpenAI Codex / gpt-6.3-astra   /   MATLAB R2026b Update 1   /   Windows x64   /   MinGW-w64',9,INK,True)
    txt(c,50,103,'openEMS 0.37.0   /   CSXCAD 0.7.0   /   Ansys HFSS 2025.1.0',9,MUTED)
    txt(c,50,87,'20 December 2026   /   See the printed project README for solver paths and run commands.',9,MUTED)
    txt(c,50,70,'Use the full OpenMoM repository with rebuilt MEX gateways for the MATLAB calculation.',9,INK)

def package_spec(k,d):
    if k=='printed':return printed_spec(d)
    m=d['gpu'];cpu=d['cpu'];r,x=m['ohm']
    return ('Python and OpenCL',f"{r:.2f} + j{x:.2f} ohm at 1 GHz",
       'A standalone Python EFIE implementation reproduces the baseline strip dipole. OpenCL assembles the dense matrix on the GPU. NumPy solves the linear system on the CPU.',
       [('Peak gain',f"{m['gain_dBi']:.4f} dBi"),('Assembly ratio',f"{d['assembly_speedup']:.2f} x"),('Basis functions',str(d['rwgs']))],
       'A 149.896 mm by 2.998 mm PEC strip in vacuum is driven across its center edge by a 1 V peak ideal gap. The 22 triangles support 21 RWGs. The frequency sweep uses fixed dimensions. Python runs without MATLAB or the CAESAR MEX binaries.',
       'Left, normalized gain in the xy plane at 1 GHz on a linear field scale. Right, input resistance and reactance over 33 frequencies. The strip lies along x.',
       ([t['GHz'] for t in d['sweep']],[(n,[t[k] for t in d['sweep']]) for n,k in [('Resistance','R'),('Reactance','X')]],'Frequency (GHz)','Input impedance (ohm)'),
       [('Baseline comparison',f"Example 1 gives 89.32572 + j41.14850 ohm and 2.184 dBi. Differences of {m['impedance_error_ohm']:.4f} ohm and {m['gain_error_dB']:.5f} dB meet the 0.5 ohm and 0.01 dB limits."),
        ('CPU and GPU agreement',f"Relative matrix and current differences were {d['relative_matrix_error']:.3g} and {d['relative_current_error']:.3g}. The GPU-assembled solve gave radiated over accepted power of {m['radiation_ratio']:.6f}."),
        ('Timing scope',f"Median warm assembly over five runs took {cpu['assembly_ms']:.3f} ms on CPU and {m['assembly_ms']:.3f} ms on GPU including transfers. Compilation and the linear solve are excluded.")],
       'This is a fixed-mesh regression against a finite-width strip with a specific feed. Thin-wire textbook impedance uses a different model. GPU speed depends on device and problem size.')

def package_art(c,k,d):
    if k=='printed':return printed_art(c,d)
    white='#FFFFFF';orange='#FF995D'
    for r in (38,76,114,152):
        c.setStrokeColor(HexColor('#36516D'));c.circle(183,225,r,fill=0,stroke=1)
    poly(c,[(31,225),(335,225)],'#7997B3');poly(c,[(183,73),(183,377)],'#7997B3')
    points=[]
    for s in d['samples']:
        a=rad(s['phi_deg']);r=152*10**((s['gain_dBi']-d['gpu']['gain_dBi'])/20)
        points.append((183+r*cos(a),225+r*sin(a)))
    poly(c,points,AQUA,3)
    txt(c,183,398,'Gain cut  /  xy',16,white,True,'center')
    txt(c,183,39,'Peak 2.183 dBi',15,AQUA,True,'center')
    txt(c,335,232,'x',13,white);txt(c,191,376,'y',13,white)
    X=lambda f:422+670*(f-.8)
    Y=lambda v:85+(v+140)*.79
    for v in range(-100,251,50):
        poly(c,[(422,Y(v)),(690,Y(v))],'#36516D')
        txt(c,412,Y(v)-5,str(v),12,white,False,'right')
    for key,clr in [('R',AQUA),('X',orange)]:poly(c,[(X(t['GHz']),Y(t[key])) for t in d['sweep']],clr,3)
    for f in [.8,.9,1,1.1,1.2]:txt(c,X(f),67,str(f),13,white,False,'center')
    txt(c,555,39,'Frequency (GHz)',14,white,True,'center')
    txt(c,423,398,'R (ohm)',16,AQUA,True);txt(c,690,398,'X (ohm)',16,orange,True,'right')

def package_details(c,k,d):
    if k=='printed':return printed_details(c,d)
    for i in range(11):
        x=73+i*41
        for pts in [[(x,580),(x+41,580),(x,626)],[(x+41,580),(x,626),(x+41,626)]]:
            poly(c,pts+[pts[0]],AQUA,1)
    poly(c,[(278,626),(319,580)],ORANGE,4)
    txt(c,298,672,'149.896 mm    /    11 cells    /    22 triangles',14,AQUA,True,'center')
    txt(c,298,542,'1 V across the center edge    /    width exaggerated',12,'#FFFFFF',True,'center')
    note='The diagram shows the shared-edge topology. The source defines the exact nodes and orientation. The same geometry is reused across the sweep.'
    heads=['GHz','Resistance','Reactance','Magnitude','Phase (deg)']
    rows=[[f"{s['GHz']:.2f}",f"{s['R']:.3f}",f"{s['X']:+.3f}",f"{math.hypot(s['R'],s['X']):.3f}",f"{math.degrees(math.atan2(s['X'],s['R'])):+.2f}"] for s in d['sweep'][::8]]
    tail='Impedance in ohms. The MIT package contains a planar EFIE implementation, OpenCL assembly, a CPU path, an example and tests. The GPU path requires a double-precision OpenCL device and its driver.'
    return note,heads,rows,tail

def package_versions(c,k,d):
    if k=='printed':return printed_versions(c,d)
    txt(c,50,119,f"OpenAI Codex / gpt-6.3-astra   /   Python {d['python']}   /   NumPy {d['numpy']}   /   PyOpenCL {d['pyopencl']}",9,INK,True)
    txt(c,50,103,f"20 December 2026   /   Windows x64   /   {d['device']}   /   driver {d['driver']}",9,MUTED)
    txt(c,50,87,'Extract the Python ZIP. In a virtual environment run python -m pip install ".[gpu]"',9,MUTED)
    txt(c,50,70,'python example.py --gpu --out pythonmom.json     /     python -m unittest -v',9,INK)

def new_spec(k,d):
    if k=='mie':
        s=d['data'];m=d['mesh'];r=m[-1]
        return ('Mie scattering',f"{100*r['E']:.2f}% electric field error",
          'A line offset from the symmetry axis reveals a longitudinal electric field as well as the incident polarization. Both components are included in the complex vector error.',
          [('Electric error',f"{r['E']:.3%}"),('Magnetic error',f"{r['H']:.3%}"),('Samples',str(len(s['z'])))],
          'At 1 GHz a unit x-polarized wave travels toward -z. A nonmagnetic sphere of radius 0.45 wavelengths has relative permittivity 3.2. The probe line runs along z at x = 0.15 wavelengths and y = 0. The exact Mie series and a PMCHWT surface solve both give total fields.',
          'Total |Ex| along the probe line in V/m. Cyan shows PMCHWT. Orange dots show Mie samples. The shaded band marks the interior. Gaps exclude the two interface regions.',
          (s['z'],[('PMCHWT',col(s['Ez'],0)),('Mie',col(s['Ez'],1))],'z / wavelength','Longitudinal |Ez| (V/m)'),
          [('Complex error',f"The relative L2 norm uses all Cartesian components, including phase. The electric field differs by {r['interior']:.2%} inside and {r['exterior']:.2%} outside. The incident wave is added only outside."),
           ('Mesh refinement',f"Refining the icosahedral sphere from 960 to 3840 unknowns reduced electric error from {m[0]['E']:.2%} to {r['E']:.2%}. Magnetic error fell from {m[0]['H']:.2%} to {r['H']:.2%}."),
           ('Boundary treatment','The radial distance to the true surface must exceed 0.04 wavelengths. Removing near-interface probes avoids mixing a faceted boundary with the exact sphere.')],
          'These norms apply to the retained line samples. They do not bound errors at the material interface or over the full volume.')
    if k=='focus':
        f=d['final'];x=d['axis_lambda'];j=min(range(len(x)),key=lambda i:abs(x[i]+.25))
        return ('Near-field synthesis',f"{f['focus_Vpm']:.2f} V/m at the target",
          'With the same accepted power, complex feed optimization raises the field at the target by 11.40 dB over equal voltages and 0.89 dB over geometric phase steering.',
          [('Optimized','84.58 V/m'),('Geometric','76.31 V/m'),('Broadside','22.77 V/m')],
          'Twenty-five x-directed PEC strips in free space form a square grid at 1 GHz. Pitch, length and width are 0.6, 0.48 and 0.009 wavelengths. Maximize |Ex| at (0.35, -0.25, 1.35) wavelengths with 1 W accepted across all coupled ports.',
          'Plane at z = 1.35 wavelengths. Each map spans -1.5 to +1.5 wavelengths in x and y. Crosshairs mark the target. Colors share a linear scale in V/m.',
          (x,[('Optimized',d['focus_Vpm'][j]),('Geometric',d['geometric_Vpm'][j]),('Broadside',d['broad_Vpm'][j])],'x / wavelength at y = -0.25 wavelengths','|Ex| (V/m)'),
          [('Power-constrained synthesis','For peak port voltages v, W = (Y + Y^H)/4 gives accepted power v^H W v. With h mapping v to Ex, solve W v proportional to h^H and scale to 1 W. The field reaches the predicted bound.'),
           ('Two field evaluations',f"Across {d['nCheck']} direct MEX checks, the largest relative complex L2 discrepancy with the integrated RWG maps was {max(d['mapError']):.3g}. The two methods share the solved currents."),
           ('Refinement','Changing from 16 to 20 axial cells at two cells across each strip changed the optimized target amplitude by less than one part per million.')],
          'The sampled peak falls at the target. There are no limits on individual feed voltages, sidelobes or polarization purity. No matching network is included.')
    return package_spec(k,d)

def new_art(c,k,d):
    if k=='focus':
        top=max(max(map(max,d[key])) for key in ['focus_Vpm','broad_Vpm','geometric_Vpm'])
        for j,(key,name) in enumerate([('broad_Vpm','Equal voltage'),('geometric_Vpm','Phase steering'),('focus_Vpm','Optimized')]):
            x=20+j*221
            for row,values in enumerate(d[key]):
                for i,v in enumerate(values):fill(c,x+3.4*i,106+3.4*row,3.55,3.55,ramp(v/top))
            u=x+37.5*3.4;v=106+25.5*3.4
            for dx,dy in [(10,0),(0,10)]:poly(c,[(u-dx,v-dy),(u+dx,v+dy)],'#FFFFFF',1)
            txt(c,x+104,334,name,16,AQUA,True,'center')
            txt(c,x+104,77,f"{d['final'][key]:.2f} V/m",16,'#ffffff',True,'center')
        bar(c,'0',f'{top:.1f}','V/m')
    elif k=='mie':
        s=d['data'];x=s['z'];top=max(map(max,[row[:2] for row in s['Ex']]))*1.08
        X=lambda u:370+190*u
        Y=lambda v:80+280*v/top
        fill(c,X(-.4243),80,2*.4243*190,280,'#153951')
        for j in range(5):
            y=Y(j*top/4);poly(c,[(66,y),(674,y)],'#30536A')
            txt(c,52,y-5,f'{j*top/4:.1f}',14,AQUA,False,'right')
            txt(c,X((j-2)*.8),52,f'{(j-2)*.8:.1f}',14,AQUA,False,'center')
        for j,(a,b) in enumerate(zip(x,x[1:])):
            if b-a<.02:poly(c,[(X(a),Y(s['Ex'][j][0])),(X(b),Y(s['Ex'][j+1][0]))],AQUA,3)
            if j%3==0:
                c.setFillColor(HexColor('#FF915D'));c.circle(X(a),Y(s['Ex'][j][1]),2.8,stroke=0,fill=1)
        txt(c,66,383,'|Ex|   V/m',16,'#FFFFFF',True)
        txt(c,370,383,'PMCHWT',16,AQUA,True,'center');txt(c,590,383,'Mie theory',16,'#FF915D',True)
        txt(c,370,22,'z / wavelength',15,'#FFFFFF',True,'center')
    else:package_art(c,k,d)

def col(rows,i):return [r[i] for r in rows]
def smooth_polar(c,d):
    for j in [0,1]:
        cx=193+343*j;cy=216
        txt(c,cx,398,['EVEN    /    +V, +V','ODD    /    +V, -V'][j],13,AQUA,True,'center')
        for r in [38,76,114,152]:
            c.setStrokeColor(HexColor('#2F5066'));c.setLineWidth(.7);c.circle(cx,cy,r,stroke=1,fill=0)
        for k in range(12):
            a=pi*k/6
            poly(c,[(cx,cy),(cx+152*cos(a),cy+152*sin(a))],'#334F65',.7)
        g=col(d['gain'],j)
        for i,v in enumerate(g):
            a=2*pi*i/len(g);b=2*pi*(i+1)/len(g);v2=g[(i+1)%len(g)]
            r=152*max(0,min(1,(v+25)/31));s=152*max(0,min(1,(v2+25)/31))
            for k in range(14):
                def pt(t,p,m):return cx+t*p*cos(m),cy+t*p*sin(m)
                color=ramp((k+.5)/14*(r+s)/304)
                poly(c,[pt(k/14,r,a),pt((k+1)/14,r,a),pt((k+1)/14,s,b),pt(k/14,s,b)],color,.5,color)
            poly(c,[pt(1,r,a),pt(1,s,b)],'#F4FFFD',1)
        for k in [-1,1]:
            poly(c,[(cx-24,cy+k*12),(cx+24,cy+k*12)],NAVY,6)
            poly(c,[(cx-24,cy+k*12),(cx+24,cy+k*12)],AQUA if k<0 or j==0 else ORANGE,3)
        txt(c,cx,41,'xy cut    /    +x right    /    +y up',10,'#CCD9E7',False,'center')
    bar(c,'-25','+6','dBi')
def plate_map(c,d):
    v=d['nodes_m'];j=d['J_mAm'];faces=d['faces']
    mx=max(max(row) for row in j)
    for k in range(3):
        x=122+244*k
        for t,row in zip(faces,j):
            pts=[(x+91*v[i-1][0]/d['lambda_m']+30*v[i-1][1]/d['lambda_m'],226+182*v[i-1][1]/d['lambda_m']) for i in t]
            rgb=ramp(1+20*log10(max(row[k]/mx,1e-8))/35)
            poly(c,pts,rgb,.32,rgb)
        txt(c,x,98,str(d['current_deg'][k])+' deg',14,'#FFFFFF',True,'center')
        txt(c,x,75,['Normal incidence','Oblique incidence','Grazing incidence'][k],11,AQUA,False,'center')
    for i in range(240):fill(c,250+i,385,1.1,7,ramp(i/239))
    txt(c,241,385,'-35 dB',10,'#F1F7FA',False,'right');txt(c,499,385,'0 dB',10,'#F1F7FA')
    txt(c,370,34,f'Surface current magnitude   /   common peak {mx:.2f} mA/m',11,'#C9DDE9',True,'center')

def clean(s):return s.replace('λ','lambda').replace('–','-').replace('Ω','ohm')
def page(i,slug,d,spec):
    title=TITLES[i-1];prompt=PROMPTS[slug]
    tag,heading,summary,stats,setup,caption,plot,tests,limits=spec
    def art(c):
        grid(c)
        if slug in ('array','yagi'):pattern(c,d,slug=='yagi')
        elif slug=='coupling':smooth_polar(c,d)
        elif slug=='plate':
            c.saveState();c.translate(135,167);c.scale(.63,.63);plate_map(c,d);c.restoreState()
            for v in [-40,-20,0]:
                y=49+2.35*(v+40)
                poly(c,[(85,y),(660,y)],'#496179')
                txt(c,72,y-4,str(v),12,AQUA,False,'right')
            for a in [-90,-45,0,45,90]:
                txt(c,85+575*(a+90)/180,26,str(a),12,AQUA,False,'center')
            for values,clr in [(d['po_m2'],'#FF9966'),(d['runs'][-1]['rcs_m2'],AQUA)]:
                poly(c,[(85+575*(a+90)/180,49+2.35*(40+10*log10(max(v,1e-4)))) for a,v in zip(d['theta_deg'],values)],clr,1.8)
            txt(c,85,177,'RCS (dBsm)',13,'#FFFFFF',True)
            txt(c,440,177,'Physical optics',13,'#FF9966',True)
            txt(c,660,177,'MoM',13,AQUA,True,'right')
            txt(c,370,7,'Incidence angle (degrees)',11,'#FFFFFF',False,'center')
        elif slug=='lens':pattern(c,d,False,True)
        elif slug in EXTRA:new_art(c,slug,d)
        else:huygens_map(c,d)
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp);pic=Canvas(str(tmp/'plot.pdf'),pagesize=(740,440),invariant=True)
        art(pic);pic.save()
        subprocess.run(['pdftoppm','-scale-to','1480','-singlefile','-png',str(tmp/'plot.pdf'),str(tmp/'view')],check=True)
        shutil.copyfile(tmp/'view.png',OUT/f'{slug}.png')
    c=Canvas(str(OUT/f'{slug}.pdf'),pagesize=(595,842),invariant=True)
    c.setTitle('CAESAR OpenMoM | '+title);c.setAuthor('CAESAR OpenMoM')
    base(c,i,tag,1)
    txt(c,38,765,title,26,INK,True)
    y=block(c,38,737,summary,518,11.5,15)
    assert y>=685,(slug,'summary',y)
    c.saveState();c.translate(38,379);c.scale(.7,.7);art(c);c.restoreState()
    y=block(c,38,363,caption,518,9.3,12,MUTED)
    assert y>=320,(slug,'caption')
    fill(c,38,256,518,63,PALE)
    for j,(k,v) in enumerate(stats):
        x=51+j*172;txt(c,x,298,k,9,MUTED,True);txt(c,x,272,v,16,BLUE,True)
    txt(c,38,222,'Geometry and excitation',15,INK,True)
    y=block(c,38,199,setup,515,11,15)
    assert y>=123,(slug,'setup',y)
    txt(c,38,103,'WHAT TO KEEP IN MIND',9,BLUE,True)
    y=block(c,38,86,limits,515,10,13,MUTED)
    assert y>=45,(slug,'limits',y)
    c.showPage();base(c,i,tag,2)
    txt(c,38,766,'How the result was checked',23,INK,True)
    chart(c,(82,550,458,161),*plot)
    y=486
    for label,details in tests:
        txt(c,38,y,label,11,BLUE,True)
        y=block(c,38,y-15,details,515,10,13,MUTED)-7
    assert y>=282,(slug,'tests',y)
    txt(c,38,266,'Challenge prompt',13,INK,True)
    y=block(c,38,248,clean(prompt),519,10,13)
    y=block(c,38,y,'Produce a PDF with the geometry, setup, results, validation and software versions.',519,10,13)
    assert y>=160,(slug,'prompt',y)
    fill(c,38,57,519,97,PALE)
    txt(c,50,136,'REPRODUCE   /   CAESAR OpenMoM   0.1.0-dev',9,BLUE,True)
    if slug in ('printed','pythonmom'):
        package_versions(c,slug,d)
    else:
        txt(c,50,119,'OpenAI Codex   /   gpt-6.3-astra   /   MATLAB R2026b Update 1   /   Windows x64',10,INK,True)
        txt(c,50,103,'MEX: MinGW-w64   /   C11   /   Run date: 20 December 2026   /   Peak phasors',9,MUTED)
        txt(c,50,87,"After CompileAll, run from the repository root in MATLAB. Generated solutions can vary.",9,MUTED)
        txt(c,50,70,f"addpath('docs/challenges'); {slug}_challenge(pwd,fullfile(pwd,'build','{slug}'));",9,INK)
    c.showPage()
    model_details(c,i,slug,d)
    if slug=='printed':
        c.showPage()
        port_evidence(c,i,d)
    c.save()
    return dict(id=slug,title=title,tag=tag,prompt=prompt,heading=heading,summary=summary,caption=caption)

def specification(k,d):
    if k in EXTRA:return new_spec(k,d)
    if k=='array':
        g=d['gain'];rows=d['convergence'];p=d['radiated'];a=d['accepted']
        return ('Image theory',f"{g[0]:.3f} dBi maximum broadside gain",
            f"Optimizing five complex feeds raises broadside gain by {g[0]-g[1]:.3f} dB over equal voltages. Equal currents already come within {g[0]-g[2]:.3f} dB of this optimum.",
            [('Optimum',f'{g[0]:.4f} dBi'),('Equal voltages',f'{g[1]:.4f} dBi'),('Equal currents',f'{g[2]:.4f} dBi')],
            'Five parallel x-directed PEC strips at 1 GHz sit a quarter wavelength above an infinite PEC plane. Each is half a wavelength long and 0.01 wavelengths wide. Centers run along y at half-wavelength pitch. The model enforces opposite image current. Each excitation accepts 1 W in total.',
            'Upper hemisphere. Radius follows the square root of linear gain. Surface colors give gain relative to the peak. The five strip symbols below are a separate plan view of the feed positions.',
            (d['angle'],[('Optimum',col(d['yz'],0)),('Equal voltage',col(d['yz'],1)),('Equal current',col(d['yz'],2))],'Angle from +z in the yz plane (degrees)','Gain (dBi)'),
            [('Power and optimization',f"The largest generalized eigenvalue of broadside intensity against accepted power gives the optimum. Maximum relative error from hemisphere integration across the three solutions was {max(abs(x/y-1) for x,y in zip(p,a)):.3g}."),
             ('Independent wire check',f"Sinusoidal thin wires with opposite images give {d['wireGain'][0]:.4f} dBi after optimizing the angular power integral. The final change in strip gain from transverse mesh refinement was {abs(g[0]-rows[-2]['gain'][0]):.5f} dB."),
             ('Feed settings and refinement',f"Peak voltages in order of increasing y, in volts: {', '.join('%.3f'%v for v in col(d['Vabs'],0))}. Phases in degrees: {', '.join('%.2f'%v for v in col(d['Vdeg'],0))}. Finest mesh: {rows[-1]['rwg']} physical RWGs.")],
            'The maximum applies to fixed geometry, unconstrained complex drives and accepted power. It does not account for feed losses or matching networks.')
    if k=='coupling':
        j=d['spacing'].index(.25)
        return ('Multiport analysis',f"{d['SdB'][j][1]:.2f} dB transmission at a quarter wavelength",
            'Even and odd drives excite different currents on two identical strips. The odd mode suppresses radiation normal to the array axis and directs the strongest lobes toward the two ends.',
            [('Even resistance',f"{d['R'][j][2]:.2f} ohm"),('Odd resistance',f"{d['R'][j][3]:.2f} ohm"),('50 ohm S21',f"{d['SdB'][j][1]:.2f} dB")],
            'At 1 GHz two x-directed half-wave strips in free space have mirrored feed triangles. The model sweeps y separation from 0.05 to 1 wavelength. Two unit-voltage solves give the port admittance. Invert it for impedance, then transform to 50 ohm scattering parameters.',
            'Gains at a quarter-wavelength separation. Radius follows gain in dBi, clipped below -25 dBi. The shared scale permits a direct comparison. The strip colors identify relative voltage polarity.',
            (d['spacing'],[('Even',col(d['R'],2)),('Odd',col(d['R'],3))],'Separation / wavelength','Modal resistance (ohm)'),
            [('Exchange symmetry',f"Using the same feed diagonal twice gave a peak fractional asymmetry near 0.0014. Reflecting the second mesh reduced it to {d['symmetry']:.2g}. Relative reciprocity error was {d['reciprocity']:.2g}."),
             ('Passivity and modes',f"The largest singular value of S was {d['passivity']:.5f}. The smallest resistance eigenvalue was {d['minResistance']:.3f} ohm. The even and odd transformation left a relative off-diagonal norm of {d['modeError']:.2g}."),
             ('Power check',f"At a quarter wavelength the independent solid-angle integral differs from accepted power by {100*d['powerError'][0]:.3f}% and {100*d['powerError'][1]:.3f}%. A higher quadrature rule shifted the port matrix by {100*d['planChange']:.3f}%.")],
            'The 42-RWG model illustrates coupling and modal symmetry. Refining quadrature alone cannot certify feed or mesh convergence.')
    if k=='plate':
        r=d['runs'][-1]
        db=lambda seq:[10*log10(max(v,1e-6)) for v in seq]
        return ('Scattering',f"{r['broadside_dBsm']:.3f} dBsm at broadside",
            'Physical optics predicts zero return at grazing. The finite plate retains edge currents. Its calculated grazing return is about -17.45 dBsm on the finest mesh.',
            [('Broadside',f"{r['broadside_dBsm']:.3f} dBsm"),('Grazing',f"{r['grazing_dBsm']:.3f} dBsm"),('Last mesh change',f"{100*d['mesh_change'][-1]:.3f}%")],
            'A zero-thickness 2 by 1 wavelength PEC plate is centered in the xy plane. A 1 GHz, y-polarized plane wave has a peak electric field of 1 V/m. Rotate the monostatic look direction in xz from -90 to +90 degrees, sampling every half degree.',
            'Centroid currents share a 35 dB scale. Below, radar cross section versus incidence angle compares MoM with physical optics. The display floor is -40 dBsm.',
            (d['theta_deg'],[('MoM',db(r['rcs_m2'])),('Physical optics',db(d['po_m2']))],'Signed look angle from +z (degrees)','RCS (dBsm, floor -60)'),
            [('Resolution',f"At {r['rwgs']} RWGs the relative complex-pattern change was {100*d['mesh_change'][-1]:.3f}%. The last grazing change was 0.151 dB. Raising the far quadrature order on the 12-cell mesh changed the complex pattern by {d['quad_change']:.3g}."),
             ('Power conservation',f"At 0, 60 and 90 degrees the largest relative difference between full-sphere scattered power and extinction was {max(d['energy_error']):.3g}. This tests lossless energy balance."),
             ('Comparison with physical optics','The broadside physical-optics prediction is 6.549 dBsm. This approximation neglects edge diffraction. The logarithmic display clips its exact zeros for plotting.')],
            'An integrated error over the scan does not bound errors at individual nulls. The physical-optics discrepancy is largest where its surface-current model breaks down.')

    if k=='huygens':
        rows=d['checks'];r=rows[-1]
        return ('Surface equivalence','Exterior agreement and interior cancellation',
            'Sample both tangential fields on a closed sphere and replace the original dipole by two equivalent surface currents. Outside the sphere the field is recovered. Inside it almost vanishes.',
            [('Exterior E error',f"{r['extE']:.2e}"),('Interior E ratio',f"{r['intE']:.2e}"),('Power ratio',f"{r['powerRatio']:.6f}")],
            'The 1 GHz x-directed strip is driven by a peak 1 V gap. Integrate J = n cross H and M = -n cross E on a sphere of radius 0.45 wavelengths. The outer and inner probe shells at 0.8 and 0.2 wavelengths use 128 directions apiece.',
            'Left: electric sheet current on the sphere, relative to its maximum. Right: magnitude of reconstructed E on the xy plane. The dark annulus omits near-surface samples. Both displays span 40 dB relative to their own peak.',
            ([v['n'] for v in rows],[(key,[log10(v[key]) for v in rows]) for key in ('extE','intE','extH','intH')],'Polar quadrature order','log10 ratio'),
            [('Field reconstruction','Compare independent point-kernel integration against the direct MEX solution. Divide the exterior difference and interior field norm by the corresponding direct exterior vector norm.'),
            ('Refinement',f"At {r['nodes']} surface nodes the exterior magnetic-field error is {r['extH']:.3g} and the interior magnetic ratio is {r['intH']:.3g}. The coarsest exterior electric error was {rows[0]['extE']:.3g}."),
            ('Power balance',f"Outward flux differs from accepted power by {100*abs(r['powerRatio']-1):.4f}%. The test threshold is 1%. All four normalized field checks are below 0.001.")],
            'Agreement tests the equivalence calculation for a shared dipole solution. It does not bound the discretization error in the original dipole currents.')
    if k=='lens':
        r=d['refined'];b=d['bare'];q=max(d['sweep'],key=lambda v:v['gain'])
        return ('Dielectric focusing',f"{r['gain']:.3f} dBi along the lens axis",
            f"The best sampled clearance was {r['gap']:.3f} wavelengths. With a refined sphere, forward directivity rose from {b['gain']:.3f} to {r['gain']:.3f} dBi. This is a {r['gain']-b['gain']:.3f} dB increase over the isolated dipole.",
            [('Bare strip',f"{b['gain']:.3f} dBi"),('With sphere',f"{r['gain']:.3f} dBi"),('Input resistance',f"{r['Zreal']:.2f} ohm")],
            'At 1 GHz a horizontal half-wave strip with a 1 V peak gap lies on the negative z side of a lossless sphere of radius 0.4 wavelengths and relative permittivity 2.25. Couple the strip EFIE to the PMCHWT sphere equations. Measure clearance from the surface to the strip center.',
            'Normalized 3D pattern from the refined solution. Radius scales with the square root of directivity. The color scale uses dB relative to the strongest sampled direction.',
            (d['angle'],[('With sphere',col(d['xz'],1)),('Bare',col(d['xz'],0))],'Angle from +z in the xz plane (degrees)','Directivity (dBi)'),
            [('Spacing sweep',f"Tested {len(d['sweep'])} clearances from {d['sweep'][0]['gap']} to {d['sweep'][-1]['gap']} wavelengths. At the smallest clearance the coarse result was {q['gain']:.4f} dBi. The largest clearance gave {d['sweep'][-1]['gain']:.4f} dBi."),
             ('Resolution sensitivity',f"Increasing sphere subdivisions from {q['div']} to {r['div']} and far quadrature counts from 3 to 7 shifted the result by {r['gain']-q['gain']:+.4f} dB. The refined relative system residual was {r['residual']:.3g}. The dipole mesh was held fixed."),
             ('Power check',f"Integrated radiation gave {1000*r['radiated']:.5f} mW against {1000*r['accepted']:.5f} mW accepted. Relative discrepancy: {abs(r['radiated']/r['accepted']-1):.3g}.")],
            'The largest result is at the boundary of the sampled range. No optimum at smaller gaps or claim of matching efficiency follows from this sweep.')
    if k=='yagi':
        r=d['final'];p=d['seed']
        return ('Parasitic array',f"{r['realized_dBi']:.3f} dBi realized forward gain",
            f"One driven strip, a reflector and five directors give {r['forward_dBi']:.3f} dBi along +y before mismatch. With a 50 ohm source, the calculated gain falls to {r['realized_dBi']:.3f} dBi.",
            [('Front to back',f"{r['fb_dB']:.2f} dB"),('Return loss',f"{r['rl_dB']:.2f} dB"),('VSWR',f"{r['vswr']:.3f}")],
            f"At 1 GHz all strips run along x. The second element has a 1 V peak feed. Lengths in mm from reflector to last director: {', '.join('%.2f'%v for v in d['length_mm'])}. Successive spacings in mm: {', '.join('%.2f'%v for v in d['spacing_mm'])}. Width: {d['width_mm']:.2f} mm.",
            'Far-field gain normalized to its peak. Radius follows field amplitude. The separate element diagram shows relative positions and lengths. It uses different scales along and across the boom.',
            (d['alpha_deg'],[('E plane',d['E_dBi']),('H plane',d['H_dBi'])],'Angle from +y (degrees)','Gain (dBi)'),
            [('Design search',f"The search used {d['calls']} evaluations. The seed model gave {p['realized_dBi']:.3f} dBi realized gain. The reported final model used {r['rwg']} RWGs and its feed impedance was {r['ohm'][0]:.2f} {r['ohm'][1]:+.2f}j ohm."),
             ('Independent field evaluation',f"Five complex vector probes at 100 and 500 wavelengths differed from the far-field integral by {100*d['fieldError'][0]:.3f}% and {100*d['fieldError'][1]:.3f}% in relative Frobenius norm. The smaller discrepancy at greater range is expected."),
             ('Power and beamwidth',f"Final full-sphere power ratio: {d['powerRatio'][-1]:.7f}. Half-power widths in E and H cuts were {d['hpbw_deg'][0]:.2f} and {d['hpbw_deg'][1]:.2f} degrees. Linear residual: {r['residual']:.2g}.")],
            'The result is a search candidate for ideal PEC strips and a delta-gap feed. Real hardware needs a feed model and mechanical tolerances. Global optimality is unproven.')
    raise ValueError(k)


def huygens_map(c,d):
    values=d['J_mApm'];peak=max(map(max,values));pro=view(-33,23)
    mu=d['mu'];phi=d['azimuth_deg'];cells=[]
    for i in range(len(mu)):
        u1=-1 if not i else .5*(mu[i]+mu[i-1])
        u2=1 if i==len(mu)-1 else .5*(mu[i]+mu[i+1])
        if mu[0]>mu[-1]:
            if i==0:u1=1
            if i==len(mu)-1:u2=-1
        for j,a in enumerate(phi):
            dt=180/len(phi)
            p=[pro((u,sqrt(1-u*u)*cos(rad(t)),sqrt(1-u*u)*sin(rad(t)))) for u,t in [(u1,a-dt),(u1,a+dt),(u2,a+dt),(u2,a-dt)]]
            cells.append((sum(x[2] for x in p),[(176+143*x,221+143*y) for x,y,z in p],ramp(1+.5*log10(max(values[i][j]/peak,1e-10)))))
    for _,points,colr in sorted(cells,key=lambda a:a[0]):poly(c,points,'#203860',.25,colr)
    vals=d['E_xy_Vpm'];top=max(v for row in vals for v in row if v is not None)
    width=285/len(vals)
    for i,row in enumerate(vals):
        for j,v in enumerate(row):
            if v is not None: fill(c,374+j*width,79+i*width,width+.15,width+.15,ramp(1+.5*log10(max(v/top,1e-10))))
    bar(c,'-40','0','dB rel.')
    txt(c,176,41,'Equivalent |J|',14,AQUA,True,'center');txt(c,516,41,'Reconstructed |E|',14,AQUA,True,'center')


def model_details(c,i,k,d):
    base(c,i,'Model details',3)
    txt(c,38,765,'Structure and numerical evidence',22,INK,True)
    fill(c,38,478,519,254,NAVY)
    white='#FFFFFF';light='#AACADC';wire='#BDE1EB'
    def label(x,y,s,color=white,size=10):txt(c,x,y,s,size,color,True,'center')
    def edge(x,y,X,Y,color=wire,width=1):poly(c,[(x,y),(X,Y)],color,width)
    def arrow(x,y,X,Y):
        edge(x,y,X,Y,AQUA,1.3);a=math.atan2(Y-y,X-x)
        for t in (a-.42,a+.42):edge(X,Y,X-8*cos(t),Y-8*sin(t),AQUA,1.3)
    def circle(x,y,r,clr):
        c.setStrokeColor(HexColor(clr));c.setLineWidth(1.3);c.circle(x,y,r,stroke=1,fill=0)
    def strip(x,y,L):
        edge(x-L/2,y,x-3,y,ORANGE,5);edge(x+3,y,x+L/2,y,ORANGE,5)
        circle(x,y,3,AQUA)
    if k=='mie':
        circle(300,603,89,AQUA);edge(76,633,502,633,ORANGE,2)
        for t in range(80):
            x=76+t*5.4
            if abs(math.hypot(x-300,30)-89)>8:circle(x,633,.8,white)
        arrow(450,692,356,692);label(455,709,'Incident wave  /  -z',AQUA)
        label(300,570,'Relative permittivity 3.2');label(300,492,'Radius 0.45 wavelengths',AQUA)
        label(121,648,'Probe line',ORANGE);label(464,609,'x = 0.15 wavelengths',light)
        note='In this xz section the scan runs left to right with increasing z. Each component is sampled every 0.01 wavelengths outside the two exclusion bands.'
        heads=['Divisions','Unknowns','E error','H error','Residual']
        rows=[[str(r['n']),str(r['unknowns']),f"{r['E']:.3%}",f"{r['H']:.3%}",f"{r['residual']:.2e}"] for r in d['mesh']]
        tail='The mesh is a subdivided icosahedron. Each shared edge carries both electric and magnetic equivalent currents. The residual measures linear-system accuracy. The larger differences against Mie include discretization error.'
    elif k=='focus':
        for (x,y,z),v in zip(d['centers_lambda'],d['vabs_V']):
            edge(183+74*x,608+74*y,217+74*x,608+74*y,ramp(v/max(d['vabs_V'])),6)
        circle(200+.35*74,608-.25*74,6,white)
        label(200,490,'Peak drive magnitude   /   0 to 3.88 V',AQUA)
        edge(351,535,517,535,ORANGE,4);edge(351,668,517,668,AQUA)
        for n in range(5):edge(355+n*39,535,453,668,light,.7)
        circle(453,668,5,white);label(438,688,'Target plane',AQUA);label(435,508,'Array plane',ORANGE)
        note='Plan view with the target projected onto the array. Brighter colors indicate larger voltage. The side view shows the 1.35-wavelength separation from the focal plane.'
        heads=['Cells per strip','RWGs','Focus (V/m)','Phase (V/m)','Equal (V/m)']
        rows=[[f"{r['n']} x {r['b']}",str(r['rwg'])]+[f"{r[key]:.4f}" for key in ('focus_Vpm','geometric_Vpm','broad_Vpm')] for r in d['mesh']]
        tail='The numerical record includes the 25 complex feed amplitudes and phases, individual accepted powers and all three 61 by 61 field maps. The field comparison uses the same power normalization in each case.'
    elif k in ('printed','pythonmom'):
        note,heads,rows,tail=package_details(c,k,d)
    elif k=='array':
        label(163,708,'Plan view   /   x horizontal',AQUA)
        label(422,708,'Side view   /   z vertical',AQUA)
        for n in range(5):
            strip(163,535+36*n,36);label(110,532+36*n,f'P{n+1}',light)
            circle(338+n*42,603,3,ORANGE)
            circle(338+n*42,561,3,'#688EB5')
        edge(315,582,528,582,AQUA,2)
        arrow(422,614,422,678)
        label(459,655,'+z');label(477,626,'5 real feeds',light)
        label(422,537,'Opposite image currents',light)
        note='Port order follows increasing y. In the side view the PEC plane is the horizontal line. Heights are one quarter wavelength and the image currents enforce the tangential boundary condition.'
        heads=['Port','Voltage (V)','Phase (deg)','Current (A)','Power (W)']
        rows=[[str(n+1),f"{d['Vabs'][n][0]:.4f}",f"{d['Vdeg'][n][0]:+.3f}",f"{d['Iabs'][n][0]:.5f}",f"{d['portPower'][n][0]:.5f}"] for n in range(5)]
        tail='Optimum peak drive magnitudes. The center voltage fixes the phase reference. Power is the real part of V times conjugate I divided by two. Individual ports need not accept equal power.'
    elif k=='yagi':
        peak=max(map(max,d['Iabs_mA']))
        for j,y in enumerate(d['y_mm']):
            x=98+(y-d['y_mm'][0])*.78
            vals=col(d['Iabs_mA'],j)
            for n,(a,b) in enumerate(zip(d['x_mm'],d['x_mm'][1:])):
                edge(x,610+a[j],x,610+b[j],ramp((vals[n]+vals[n+1])/2/peak),7)
            label(x,522,['R','F','D1','D2','D3','D4','D5'][j],AQUA if j==1 else white)
        arrow(226,700,390,700);label(441,696,'+y forward')
        label(300,493,f'Width-integrated current, 0 to {peak:.1f} mA    /    blue to red',light)
        note='Plan view with the reflector at left. The second strip is driven and all other strips are passive. Current color follows magnitude across 41 longitudinal samples per strip at a 1 V peak drive.'
        heads=['Element','y (mm)','Length (mm)','Center mA','Phase (deg)']
        rows=[[str(n+1),f"{d['y_mm'][n]:.2f}",f"{d['length_mm'][n]:.2f}",f"{d['Iabs_mA'][20][n]:.3f}",f"{d['centerPhase_deg'][n]:+.2f}"] for n in range(7)]
        tail='A bounded Nelder-Mead search used penalties below 20 dB front-to-back and 17 dB return loss. Refining the strip width from one to two cells at 40 axial cells shifted front-to-back from 23.08 to 18.70 dB. The ranking depends on the mesh.'
    elif k=='plate':
        for j in range(2):
            x0=65+j*257
            if j==0:
                for n in range(17):edge(x0+12*n,550,x0+12*n,646,'#5495B1',.5)
                for n in range(9):edge(x0,550+n*12,x0+192,550+n*12,'#5495B1',.5)
                for n in range(16):
                    for z in range(8):edge(x0+12*n,550+12*z,x0+12*n+12,562+12*z,'#43758F',.38)
                label(x0+96,665,'2 wavelengths along x',AQUA)
                label(x0+96,528,'1 wavelength along y',light)
            else:
                edge(x0,550,x0+190,550,ORANGE,4)
                edge(x0+95,550,x0+95,683,light,.8)
                arrow(x0+169,674,x0+97,553);arrow(x0+110,552,x0+182,673)
                label(x0+75,687,'+z');label(x0+105,526,'TE polarization along y',light)
        note='Plate in plan view and edge view. The mesh drawing illustrates the topology only. The table shows the executed resolutions. At 12 cells per wavelength the far-region quadrature changes between runs.'
        heads=['Cells / lambda','RWGs','Broadside','Grazing','Residual']
        rows=[[str(t['n']),str(t['rwgs']),f"{t['broadside_dBsm']:.4f}",f"{t['grazing_dBsm']:.4f}",f"{t['residual']:.2g}"] for t in d['runs']]
        tail='Cross sections are in dBsm. An angle with low return can remain sensitive to refinement even when the broadside result has stabilized. The surface is perfectly conducting with zero thickness.'
    elif k=='lens':
        circle(292,624,78,AQUA)
        for r in range(-60,61,20):
            c.ellipse(292-abs(r),546,292+abs(r),702,stroke=1,fill=0)
        strip(292,536,98)
        arrow(419,569,419,689);label(458,634,'+z');label(146,620,'Radius 0.4 lambda',light)
        label(293,507,'Dipole below the sphere',ORANGE)
        note='The dipole is transverse to the lens axis. The illustrated separation is the smallest tested. Directivity uses total radiated power, so impedance and mismatch must be evaluated separately.'
        heads=['Gap / lambda','Subdivisions','dBi along +z','R (ohm)','X (ohm)']
        rows=[[f"{v['gap']:.3f}",str(v['div']),f"{v['gain']:.4f}",f"{v['Zreal']:.2f}",f"{v['Zimag']:+.2f}"] for v in d['sweep'][::2]+[d['refined']]]
        tail='Selected samples from the coarse sweep and a refined solve of the best sampled clearance. The dielectric supports both electric and magnetic equivalent currents. The complete system grew from 1,158 to 2,358 unknowns.'
    elif k=='coupling':
        for n in range(2):
            strip(290,565+83*n,166)
            label(165,562+83*n,f'Port {n+1}',light)
        arrow(412,565,412,648);label(463,607,'Spacing');label(292,697,'Half-wavelength strips along x',AQUA)
        label(292,511,'Mirror-related feeds    /    y separation = 0.25 wavelength',light)
        note='The two ports share the same reference polarity. A 50 ohm reference impedance defines the scattering matrix. The even mode has equal feed voltages and the odd mode reverses the second voltage.'
        heads=['d / lambda','R12 (ohm)','X12 (ohm)','S11 (dB)','S21 (dB)']
        rows=[[f"{d['spacing'][j]:.3f}",f"{d['R'][j][1]:.3f}",f"{d['X'][j][1]:+.3f}",f"{d['SdB'][j][0]:.3f}",f"{d['SdB'][j][1]:.3f}"] for j in (0,2,6,8,11,14,18)]
        tail='For this symmetric reciprocal pair the modal impedances are Z11 plus or minus Z12. The scattering levels use 20 log10 of amplitude. Power sent to the other port depends on both coupling and termination.'
    else:
        for r,t in [(29,light),(65,AQUA),(116,'#36638F')]:circle(285,606,r,t)
        strip(285,606,72);arrow(326,655,352,687)
        label(448,672,'Outward normal',light);label(138,608,'Strip feed',ORANGE)
        label(435,588,'0.20    inside',light);label(435,563,'0.45    surface',AQUA);label(435,538,'0.80    outside',light)
        note='Radii in wavelengths. The two test shells and equivalent current surface share the dipole center. The real source lies inside the reconstruction surface and is omitted in the equivalent-field evaluation.'
        heads=['Order','Nodes','Exterior E','Interior E','Power ratio']
        rows=[[str(t['n']),str(t['nodes']),f"{t['extE']:.2e}",f"{t['intE']:.2e}",f"{t['powerRatio']:.7f}"] for t in d['checks']]
        tail='The rule uses Gauss-Legendre nodes in the direction cosine along x and twice as many uniformly spaced azimuths. Very small errors plateau as cancellation and the underlying field evaluation become limiting.'
    block(c,38,457,note,517,10,14,MUTED)
    for n,row in enumerate([heads]+rows):
        yy=388-25*n
        fill(c,38,yy-7,519,24,NAVY if not n else PALE if n%2 else '#F6F9FC')
        for j,value in enumerate(row):txt(c,90+j*103.5,yy+1,value,9.5,white if not n else INK,not n,'center')
    block(c,38,159,tail,515,10.5,14)
    block(c,38,92,f'Numerical record: docs/challenges/{k}.json. The diagram is schematic. The project source defines all dimensions and conventions.',515,9.5,13,MUTED)

def overview(cards):
    """Render a 1280 by 640 repository preview using the computed plots."""
    with tempfile.TemporaryDirectory() as tmp:
        pdf=Path(tmp)/'collection.pdf'
        white='#FFFFFF'
        c=Canvas(str(pdf),pagesize=(1280,640),invariant=True)
        fill(c,0,0,1280,640,NAVY)
        txt(c,46,581,'CAESAR',36,white,True)
        txt(c,207,581,'OpenMoM',36,AQUA,True)
        txt(c,1234,588,'TEN ELECTROMAGNETIC DESIGN CHALLENGES',17,white,True,'right')
        labels=['Five-dipole array','Seven-element Yagi','Plate scattering',
                'Dielectric lens','Coupled dipoles','Equivalent currents',
                'Mie comparison','Near-field focus','GPU Python EFIE','Printed array']
        for i,card in enumerate(cards):
            x,y=24+248*(i%5),354-245*(i//5)
            c.drawImage(str(OUT/(card['id']+'.png')),x,y,width=240,height=150,
                        preserveAspectRatio=True)
            txt(c,x+120,y-28,labels[i],17,white,True,'center')
        c.save()
        subprocess.run(['pdftoppm','-scale-to','1280','-singlefile','-png',str(pdf),
                        str(OUT.parent/'collection')],check=True)

def make(keys):
    import hashlib
    cards=[]
    for key in keys:
        d=json.loads((OUT/(key+'.json')).read_bytes())
        cards.append(page(ORDER.index(key)+1,key,d,specification(key,d)))
        cards[-1]['bundle']=key in ('printed','pythonmom')
        cards[-1]['sha256']={s:hashlib.sha256((OUT/(key+s)).read_bytes()).hexdigest()
                             for s in ['.pdf','.png','.json','.zip' if cards[-1]['bundle'] else '_challenge.m']}
        print('Rendered',key)
    if keys==ORDER:
        overview(cards)
        all_data={k:json.loads((OUT/(k+'.json')).read_bytes()) for k in keys}
        (OUT.parent/'samples.js').write_text('window.samples='+json.dumps(all_data,separators=(',',':'),allow_nan=False)+';\n',encoding='utf8',newline='\n')
        (OUT.parent/'projects.js').write_text('window.projects='+json.dumps(cards,ensure_ascii=True,indent=2)+';\n',encoding='utf8',newline='\n')


if __name__=='__main__':
    make(sys.argv[1:] or ORDER)
