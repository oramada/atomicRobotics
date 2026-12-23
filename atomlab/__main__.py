"""An offline observer, a diagnostic kernel and a read-only readiness check."""
import argparse, sys, json
from pathlib import Path
from .io import config,save
from . import observer,probes,inference,checks,blind,design

def preflight(p,args):
    n=p["strata"]*p["per_stratum"]
    print(json.dumps(dict(reference="observer and diagnostic material kernel",
        inputs=["body.npz","fit.npz","selection.npz","confirmation.npz"],
        per_matched_set=dict(main_sources=n,versions=6,tier8_extra=4096,
                              solver_grid_executions=n*6*4+4096*3*4),
        slots=p["slots"],family=p["family"],panels=p["panels"],arms=p["arms"],substrates=p["substrates"],
        official_mission_runner=False,required_external_components=p["required_adapters"],
        launches=0),indent=2))

def main(argv=None):
    root=argparse.ArgumentParser(prog="python -m atomlab")
    root.add_argument("--config",default="protocol.json")
    sub=root.add_subparsers(required=True)
    for name,func,fields in [
        ("preflight",preflight,""),
        ("plan",design.plan,"out"),
        ("catalog",design.catalog,"spec arm tier out"),
        ("blind-select",blind.nominate,"kind fit selection out"),
        ("blind-confirm",blind.confirm,"lock fit confirmation transfer edits out"),
        ("blind-edits",blind.edit_schedule,"lock body out"),
        ("replacement",inference.replacement,"results missions mode out"),
        ("origin",inference.origin,"results out"),
        ("select",observer.select,"body fit selection out"),
        ("confirm",observer.confirm,"body fit lock confirmation out"),
        ("negative-controls",observer.nulls,"body fit selection seed out"),
        ("replace",observer.substitute,"body fit lock out"),
        ("sham",observer.sham,"body fit lock seed out"),
        ("compose",observer.layout,"body fit lock poses tier out"),
        ("transfer",observer.transfer,"body fit lock layout original confirmation out"),
        ("acquire-diagnostic",probes.acquire,"body schedule dt steps out"),
        ("audit",checks.review,"body fit selection lock confirmation out"),
        ("triples",checks.triples,"results out"),
        ("missions",lambda p,a:save(a.out,inference.missions(a.results,p,a.mode)),"results mode out")
    ]:
        cmd=sub.add_parser(name)
        cmd.set_defaults(run=func)
        for key in fields.split():
            opts={"required":True}
            if key in ("steps","tier","seed"):opts["type"]=int
            if key=="tier":opts["choices"]=[8,16,32,64]
            if key=="dt":opts["type"]=float
            if key=="mode":opts["choices"]=["EPHCUF","EPH","EPHC","E"] if name=="replacement" else ["full","base","original","intact"]
            if key=="kind":opts["choices"]=["H2","H3"]
            if key=="arm":opts["choices"]=["P","H"]
            cmd.add_argument("--"+key,**opts)
    a=root.parse_args(argv)
    a.run(config(a.config),a)
if __name__=="__main__":
    try:main()
    except (ValueError,OSError,KeyError,TypeError) as e:
        print("Input or contract error:",str(e),file=sys.stderr);sys.exit(2)
