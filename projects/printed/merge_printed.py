"""Run with Python 3 in a folder containing the three solver outputs."""
import csv
import cmath
import json
import math
import re
from pathlib import Path
import sys


def hfss_results(folder):
    logpath=folder/"printed_hfss.log"
    log=logpath.read_text(errors="replace") if logpath.exists() else ""
    version=re.findall(r"Desktop Version ([\d.]+)",log)
    hf={"version":version[-1] if version else "unrecorded","status":"no data"}
    if "license count of hfss_gui" in log:
        hf["status"]="hfss_gui license unavailable"
    keys=["11","21","12","22"]
    def read_rows(name):
        with (folder/name).open(encoding="utf-8-sig") as file:
            header,*rows=csv.reader(file)
        assert "GHz" in header[0] and len(header)==9
        columns=[op+"(S("+ij[0]+","+ij[1]+"))" for ij in keys for op in ["re","im"]]
        idx=[next(i for i,s in enumerate(header) if s.replace(" ","").startswith(col)) for col in columns]
        data={"GHz":[float(row[0]) for row in rows]}
        for i,k in enumerate(keys):
            data["S"+k]=[[float(row[j]) for j in idx[2*i:2*i+2]] for row in rows]
        return data
    if (folder/"LastAdaptive.csv").exists():
        direct=read_rows("LastAdaptive.csv")
        assert direct["GHz"]==[1]
        for k in keys:
            hf["S"+k]=direct["S"+k][0]
        hf["status"]="LastAdaptive at 1 GHz"
        hf["reciprocity"]=abs(complex(*hf["S21"])-complex(*hf["S12"]))
        hf["symmetry"]=abs(complex(*hf["S11"])-complex(*hf["S22"]))
        if (folder/"Sweep.csv").exists():
            sw=read_rows("Sweep.csv")
            assert len(sw["GHz"])==13 and max(abs(v-(.85+i*.025)) for i,v in enumerate(sw["GHz"]))<1e-8
            hf["sweep"]=sw
            hf["sweepDelta"]=max(abs(complex(*hf["S"+k])-complex(*sw["S"+k][6])) for k in keys)
            hf["status"]="1 GHz adaptive + interpolating sweep"
        if (folder/"convergence.txt").exists():
            text=(folder/"convergence.txt").read_text()
            hf["converged"]=bool(re.search(r"Converged\s*:\s*Yes",text))
            matches=re.findall(r"(?m)^\s*(\d+)\|\s*(\d+)\|\s*([0-9.eE+\-]+)\|",text)
            i,n,delta=matches[-1]
            hf.update(passes=int(i),elements=int(n),deltaS=float(delta))
    return hf


def load(path):
    return json.loads(Path(path).read_text())


def verify_probes(fd):
    # All four waveforms have equal sampling intervals. The common dt cancels.
    prefix=Path("grid"+str(fd["mm"]))
    traces=[]
    for filename in ["port_ut1","port_ut2","port_it1","port_it2"]:
        data=(prefix/filename).read_text().splitlines()
        traces.append([tuple(map(float,line.split())) for line in data if line.strip() and not line.startswith("%")])
    steps=[p[1][0]-p[0][0] for p in traces]
    assert max(steps)/min(steps)<1.000001
    error=0
    passive=0
    for idx,f in enumerate(fd["GHz"]):
        u,v,i,j=[sum(x*cmath.exp(-2j*math.pi*f*1e9*t) for t,x in p) for p in traces]
        error=max(error,abs((u-50*i)/(u+50*i)-complex(*fd["S11"][idx])),
                  abs((v-50*j)/(u+50*i)-complex(*fd["S21"][idx])))
        passive=max(passive,abs((v+50*j)/(u+50*i)))
    assert error<1e-6 and abs(passive-fd["passiveIncident"])<1e-6
    fd["probeError"]=error


def export():
    caesar = load("caesar.json")
    fd = {"coarse": load("grid2/port.json"), "fine": load("grid1/port.json")}
    for grid in fd.values():
        verify_probes(grid)
    version = re.search(r"openEMS (v[\d.]+)",Path("grid1/port_ut1").read_text().splitlines()[0])
    fd["version"] = version.group(1)
    hf=hfss_results(Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd())
    records=caesar["records"]
    if isinstance(records,dict):
        records=[records]
        caesar["records"]=records
    checks=[]
    for r in records:
        q={"GHz":r["GHz"]}
        for key in ["S11","S21"]:
            cc=complex(*r[key])
            def match(grid):
                data=fd[grid]
                j=min(range(len(data["GHz"])),key=lambda i:abs(data["GHz"][i]-r["GHz"]))
                assert abs(data["GHz"][j]-r["GHz"])<1e-8
                return complex(*data[key][j])
            fine=match("fine")
            q[key+"Error"]=abs(cc-fine)
            q[key+"GridShift"]=abs(fine-match("coarse"))
            q[key+"dB"]=20*math.log10(abs(cc))
            q[key+"FDTDdB"]=20*math.log10(abs(fine))
            if key in hf and (r["GHz"]==1 or "sweep" in hf):
                j=round((r["GHz"]-.85)/.025)
                h=complex(*(hf[key] if r["GHz"]==1 else hf["sweep"][key][j]))
                q[key+"HFSSerror"]=abs(cc-h)
                q[key+"HFSSdB"]=20*math.log10(abs(h))
                q[key+"FDTDvsHFSS"]=abs(fine-h)
        q["powerDefect"]=abs(1-r["eff"])
        assert abs(r["accepted"]-.01*(1-sum(abs(complex(*r[k]))**2 for k in ("S11","S21"))))<1e-10
        checks.append(q)
    result={"caesar":caesar,"openEMS":fd,"hfss":hf,"checks":checks}
    if Path("modes.json").exists():
        result["modes"]=load("modes.json")
    Path("printed.json").write_text(json.dumps(result,allow_nan=False,separators=(",",":")))
    print(hf)
    for check in checks:
        print(check)


if __name__=="__main__":
    export()
