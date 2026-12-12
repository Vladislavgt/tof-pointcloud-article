"""Recompute clean-mask SOR using frozen inputs. Does not update or fit the main experiment."""
import argparse, hashlib, importlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from PIL import Image
from scipy.spatial import cKDTree

def run(args):
    sys.path.insert(0,str(args.pipeline.resolve()))
    core=importlib.import_module("protocol_core")
    cfg=json.loads(args.sor_config.read_text(encoding="utf-8"))["sor"]
    assert cfg["iterations"]==1 and cfg["variance_ddof"]==1
    k,alpha=cfg["k"],cfg["std_multiplier"]
    assert (k,alpha)==(20,1.0)
    raw_path=args.results/"raw.csv"
    raw_digest=hashlib.sha256(raw_path.read_bytes()).hexdigest()
    assert raw_digest==json.loads((args.results/"verification.json").read_text())["raw_sha256"]
    hist=pd.read_csv(raw_path)
    hist=hist[(hist.condition=="clean")&(hist.extent=="full")].set_index(["observation_id","axes"])
    rows=[]
    for e in pd.read_csv(args.results/"observations.csv").to_dict("records"):
        key="__".join(e[j] for j in ("object","scene","frame"))
        rec=json.loads((args.results/"annotation_snapshot"/f"{key}.json").read_text(encoding="utf-8"))
        scene,table,w,valid=core.inputs(args.data,e)
        b,yx,*_=core.prepare(rec,w,valid)
        mask=np.asarray(Image.open(args.results/"masks"/f"{key}.png"))>0
        assert mask.sum()==len(b) and mask[tuple(yx.T)].all()
        ref=core.reference(args.data,e,scene,table)
        mean=cKDTree(b).query(b,k=k+1,workers=1)[0][:,1:].mean(axis=1)
        threshold=mean.mean()+alpha*mean.std(ddof=1)
        keep=mean<=threshold
        base_axes=core.bases(b,core.C["pcaRadialKeepQuantile"])
        s=b[keep]
        for ax,basis in core.bases(s,core.C["pcaRadialKeepQuantile"]).items():
            d=core.estimate(s,basis,"full",(0,1)); e0=hist.loc[(key,ax)]
            np.testing.assert_allclose(core.estimate(b,base_axes[ax],"full",(0,1)),e0[["L","W","H"]].to_numpy(dtype=float),rtol=0,atol=1e-8)
            np.testing.assert_allclose(ref,e0[["ref_L","ref_W","ref_H"]].to_numpy(dtype=float),rtol=0,atol=1e-8)
            err=d-ref
            row={"object":e["object"],"observation_id":key,"axes":ax,"points_base":len(b),
                 "removed_base":int((~keep).sum()),"removed_fraction":float((~keep).mean()),"threshold_mm":threshold,
                 "M3":abs(err).max(),"M2":abs(err[:2]).max(),"delta_M3_vs_full":abs(err).max()-float(e0.max_abs_mm)}
            for j,n in enumerate("LWH"):
                row.update({n:d[j],"ref_"+n:ref[j],"d"+n:err[j],"abs_"+n:abs(err[j]),"rel_"+n+"_pct":100*err[j]/ref[j]})
            rows.append(row)
    r=pd.DataFrame(rows)
    assert len(r)==200 and r.observation_id.nunique()==100
    metrics=[c for c in r if c not in ("object","observation_id","axes")]
    ob=r.groupby(["axes","object"])[metrics].median().reset_index()
    strict=ob[ob.object!="F315"]
    s=strict.melt(id_vars=["axes","object"],var_name="metric")
    summary=s.groupby(["axes","metric"]).value.agg(n_objects="size",minimum="min",q25=lambda z:z.quantile(.25),
         median="median",q75=lambda z:z.quantile(.75),maximum="max").reset_index()
    out=args.out
    for name,df in [("sor_clean_observations",r),("sor_clean_objects",ob),("sor_clean_strict_summary",summary)]:
        df.to_csv(out/(name+".csv"),index=False)
    m=summary[summary.metric=="M3"]
    print(m.to_string(index=False),flush=True)
    expected={"hull":"15.78","pca":"15.85"}
    by_axes={r.axes:format(r.median,".2f") for r in m.itertuples()}
    print("Match independent check:",by_axes==expected,by_axes,flush=True)
    (out/"sor_clean_verification.json").write_text(json.dumps({"expected_rounding":expected,"observed_rounding":by_axes,
      "matches_independent_check":by_axes==expected,"baseline_rows_verified":len(r),"raw_sha256":raw_digest},indent=2)+"\n",encoding="utf-8")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("results","pipeline","data","sor-config","out"):p.add_argument("--"+n,type=Path,required=True)
    sys.dont_write_bytecode=True
    run(p.parse_args())
