"""Portable, label-free contracts. A block is one statistically independent source."""
from dataclasses import dataclass
from pathlib import Path
import json
import numpy as np

def need(condition, message):
    if not condition:
        raise ValueError(message)

def config(path):
    with open(path, encoding="utf-8") as f:
        p=json.load(f)
    need(p["version"]==2 and p["family"]==sum(p["slots"].values())==128 and p["alpha"]==.05, "protocol version or family")
    need(p["panels"]==dict(fit=512,selection=512,confirmation=16384,transfer=16384,triples=4096,replacement=4096),"unregistered panels")
    need((p["per_stratum"],p["strata"],p["replacement_cells"])==(4096,16,8),"unregistered strata")
    a=p["analysis"]
    need((a["noninferiority"],a["min_gain"],a["code_gain"])==(.05,.05,64),"version 2 thresholds")
    need(len(a["distance_scales"])==3 and a["geometry_scale"]==2*p["physics"]["h"],"feature count and physical scale")
    need(a["code_bits"]==32 and a["leaf"]==32 and a["scale_quota"]>0 and a["per_scale_attempts"]>0,"observer version")
    need(0<a["stable"]<=1 and 0<a["match_rms"]<1 and a["min_sites"]>=2, "analysis limits")
    need(a["sigma"]>0 and a["ridge"]>0 and min(a["distance_scales"])>0, "scales")
    return p

def save(path,obj):
    with open(path,"x",encoding="utf-8") as f:
        json.dump(obj,f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")

def arrays(path,keys):
    with np.load(path, allow_pickle=False) as a:
        need(set(a.files)==set(keys),f"{path}: expected only {keys}")
        out=[a[k] for k in keys]
    for x in out:
        need(x.dtype.kind in "fiu" and np.isfinite(x).all(), "finite numeric arrays required")
    return out

@dataclass(frozen=True)
class Body:
    x: np.ndarray
    c: np.ndarray
    @classmethod
    def read(cls,path,a):
        x,c=arrays(path,("xyz","properties"))
        n=len(x)
        need(2<=n<=a["max_points"] and x.shape==(n,3) and c.shape==(n,4), "invalid body size or analysis ceiling")
        need(len(np.unique(x,axis=0))==n,"coincident sites")
        need(np.all(c>=[0,0,.25,.5]) and np.all(c<=[1,1,4,2]),"material bounds")
        return cls(x.astype(float),c.astype(float))

@dataclass(frozen=True)
class Panel:
    ids: np.ndarray
    context: np.ndarray
    pose: np.ndarray
    f: np.ndarray
    y: np.ndarray
    @classmethod
    def read(cls,path,n):
        ids,ctx,x,f,y=arrays(path,("source","context","pose","drive","response"))
        m=len(ids)
        need(m>=2 and ids.shape==ctx.shape==(m,) and ids.dtype.kind in "iu" and ctx.dtype.kind in "iu","source/context contract")
        need(len(set(ids.tolist()))==m,"one row per source; group repeats upstream")
        need(x.shape==(m,n,3) and f.shape==y.shape==(m,n),"probe dimensions")
        need(np.max(np.abs(y))<=1 and np.max(np.abs(f))<=1,"normalize using registered scales")
        return cls(ids,ctx,x.astype(float),f.astype(float),y.astype(float))

def disjoint(*panels):
    for field in ("ids","context"):
        seen=set()
        for p in panels:
            vals=set(getattr(p,field).tolist())
            need(not seen.intersection(vals), "source/context leakage across splits")
            seen |= vals

def ledger(panel):
    return {"source":panel.ids.tolist(),"context":sorted(set(panel.context.tolist()))}

def check_new(panel,record):
    for k in ("fit","select"):
        for key,field in [("source","ids"),("context","context")]:
            need(not set(record[k][key]).intersection(getattr(panel,field).tolist()),"confirmation leakage")
