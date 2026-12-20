# Built-in AEDT IronPython. Run from a fresh directory.
import os, traceback
root = os.path.dirname(os.path.abspath(__file__))
def file_at(name):
    return os.path.join(root,name)
def log(s):
    with open(file_at('hfss.log'),'a') as f:
        f.write(str(s)+'\n')
def mm(x):
    return str(x)+'mm'
def xyz(x,y,z):
    return [mm(x),mm(y),mm(z)]
def attr(name,mat):
    return ["NAME:Attributes","Name:=",name,"PartCoordinateSystem:=","Global",
            "MaterialValue:=",'"'+mat+'"',"SolveInside:=",True,
            "Transparency:=",1.0 if name=="Air" else 0.1]
def box(name,x,y,z,dx,dy,dz,mat):
    ed.CreateBox(["NAME:BoxParameters","XPosition:=",mm(x),"YPosition:=",mm(y),
        "ZPosition:=",mm(z),"XSize:=",mm(dx),"YSize:=",mm(dy),"ZSize:=",mm(dz)],attr(name,mat))
def sheet(name,x,y,w):
    ed.CreateRectangle(["NAME:RectangleParameters","IsCovered:=",True,
        "XStart:=",mm(x),"YStart:=",mm(y-4),"ZStart:=","0mm",
        "Width:=",mm(w),"Height:=","8mm","WhichAxis:=","Z"],attr(name,"vacuum"))
try:
    log(oDesktop.GetVersion())
    if os.path.exists(file_at("Printed.aedt")): raise Exception("Use a fresh folder")
    pr=oDesktop.NewProject()
    pr.InsertDesign("HFSS","Pair","DrivenModal","")
    de=pr.GetActiveDesign()
    ed=de.SetActiveEditor("3D Modeler")
    ed.SetModelUnits(["NAME:Units Parameter","Units:=","mm","Rescale:=",False])
    pr.GetDefinitionManager().AddMaterial(["NAME:Printed22","CoordinateSystemType:=","Cartesian",
        "BulkOrSurfaceType:=",1,["NAME:PhysicsTypes","set:=" ,["Electromagnetic"]],
        "permittivity:=","2.2","dielectric_loss_tangent:=","0"])
    box("Air",-174,-158,-108,348,316,210,"vacuum")
    box("Board",-72,-56,-6,144,112,6,"Printed22")
    bc=de.GetModule("BoundarySetup")
    for p,y in [("1",-36),("2",36)]:
        sheet("Left"+p,-60,y,58)
        sheet("Right"+p,2,y,58)
        sheet("Gap"+p,-2,y,4)
        bc.AssignPerfectE(["NAME:PEC"+p,"Objects:=",["Left"+p,"Right"+p],"InfGroundPlane:=",False])
        bc.AssignLumpedPort(["NAME:"+p,"Objects:=",["Gap"+p],"RenormalizeAllTerminals:=",True,
            "DoDeembed:=",False,["NAME:Modes",["NAME:Mode1","ModeNum:=",1,"UseIntLine:=",True,
            ["NAME:IntLine","Start:=",xyz(-2,y,0),"End:=",xyz(2,y,0)],
            "AlignmentGroup:=",0,"CharImp:=","Zpi","RenormImp:=","50ohm"]],"Impedance:=","50ohm"])
    bc.AssignRadiation(["NAME:Open","Objects:=",["Air"]])
    de.GetModule("MeshSetup").AssignLengthOp(["NAME:FeedMesh","RefineInside:=",False,"Enabled:=",True,
        "Objects:=",["Gap1","Gap2"],"RestrictElem:=",False,"NumMaxElem:=","1000","RestrictLength:=",True,"MaxLength:=","1mm"])
    sim=de.GetModule("AnalysisSetup")
    sim.InsertSetup("HfssDriven",["NAME:Setup1","Frequency:=","1GHz","MaxDeltaS:=",0.006,
        "MaximumPasses:=",14,"MinimumPasses:=",4,"MinimumConvergedPasses:=",2,
        "PercentRefinement:=",25,"BasisOrder:=",1,"SaveRadFieldsOnly:=",False,"SaveAnyFields:=",True])
    sim.InsertFrequencySweep("Setup1",["NAME:Sweep","IsEnabled:=",True,
        "RangeType:=","LinearStep","RangeStart:=","0.85GHz","RangeEnd:=","1.15GHz",
        "RangeStep:=","0.025GHz","Type:=","Interpolating","SaveFields:=",False,
        "SaveRadFields:=",False,"InterpTolerance:=",0.002,"InterpMaxSolns:=",24,
        "InterpMinSolns:=",4,"InterpMinSubranges:=",1,"InterpUseS:=",True])
    pr.SaveAs(file_at("Printed.aedt"),False)
    log(de.ValidateDesign(file_at("validation.log")))
    log("Solving")
    de.AnalyzeAll()
    pr.Save()
    log("Solved")
    try:
        de.ExportConvergence("Setup1","",file_at("convergence.txt"))
    except:
        log(traceback.format_exc())
    rp=de.GetModule("ReportSetup")
    for sol in ["LastAdaptive","Sweep"]:
        traces=[op+"(S("+ij+"))" for ij in ["1,1","2,1","1,2","2,2"] for op in ["re","im"]]
        rp.CreateReport(sol,"Modal Solution Data","Rectangular Plot","Setup1 : "+sol,
            ["Domain:=","Sweep"],["Freq:=",["All"]],["X Component:=","Freq","Y Component:=",traces])
        rp.ExportToFile(sol,file_at(sol+".csv"),False)
    pr.Save()
except:
    log(traceback.format_exc())
finally:
    log(list(oDesktop.GetMessages("","",0))[-12:])
