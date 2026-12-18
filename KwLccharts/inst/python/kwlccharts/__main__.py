"""Command line revision experiments; smoke settings are never publication evidence."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from .charts import rank_design
from .studies import (MODELS,METHODS,comparison,weibull_comparison,guarantee_row,
                      guarantee_summary,gradual,tax_diagnostics,write_rows,rank_audit,summarize_estimated)
from .core import rvs

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study",choices=["known","estimated","guarantee","weibull","drift","tax","rank","all"])
    parser.add_argument("--profile",choices=["smoke","research"],default="smoke")
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--seed",type=int,default=18584)
    parser.add_argument("--B",type=int)
    parser.add_argument("--k",type=int)
    parser.add_argument("--M",type=int)
    parser.add_argument("--R",type=int)
    parser.add_argument("--reps",type=int)
    parser.add_argument("--methods",nargs="+",choices=METHODS)
    parser.add_argument("--tax-csv",type=Path,help="CSV with chronological revenue column")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if any(args.out.iterdir()): parser.error("choose a fresh output directory")
    smoke=args.profile=="smoke"
    alpha=.1 if smoke else .0027
    d=rank_design(alpha,args.k or (5 if smoke else 27),args.B)
    M=args.M or (300 if smoke else 100000); R=args.R or (3 if smoke else 100)
    reps=args.reps or (2 if smoke else 1000)
    if min(M,R,reps)<1: parser.error("simulation counts must be positive")
    methods=args.methods or (("SA","Lindley","Weibull","SA-Weibull","Xbar") if smoke else METHODS)
    models=MODELS[:1] if smoke else MODELS
    ns=(5,) if smoke else (5,10)
    sizes=(125,) if smoke else (125,250,500,1000)
    plan=["known","estimated","guarantee","weibull","drift","rank"] if args.study=="all" else [args.study]
    manifest=dict(profile=args.profile,publication_ready=False,seed=args.seed,B=d.B,k=d.k,
                  nominal_alpha=alpha,rank_probability=d.achieved,M=M,R=R,reps=reps,
                  methods=list(methods),studies=plan,settings_warning="Research profile is a proposal; validate MC error and calibration before publication.")
    (args.out/"manifest.json").write_text(json.dumps(manifest,indent=2))
    for study_index,study in enumerate(plan):
        rng=np.random.default_rng(np.random.SeedSequence([args.seed,["known","estimated","guarantee","weibull","drift","tax","rank"].index(study)]))
        print(f"Starting {study} ({args.profile})",flush=True); rows=[]
        if study=="tax":
            if not args.tax_csv: parser.error("tax requires --tax-csv")
            with args.tax_csv.open() as f: values=[float(row["revenue"]) for row in csv.DictReader(f)]
            (args.out/"tax.json").write_text(json.dumps(tax_diagnostics(values,rng,R,design=d),indent=2))
            continue
        if study=="rank":
            for n in (4,6):
                for method in (m for m in methods if m in ("SA","FR")):
                    rows+=rank_audit(models[0],n,d,M,rng,3 if smoke else 20,method)
                    write_rows(args.out/"rank.csv",rows)
            continue
        if study=="weibull":
            for shape in (1.5,.8):
                rows+=weibull_comparison(shape,5,d,M,rng,methods=methods)
                write_rows(args.out/"weibull.csv",rows)
            continue
        if study=="drift":
            for p in models:
                for rate in (.005,.01):
                    rows+=gradual(p,5,d,M,rng,rate,10 if smoke else 200,methods)
                    write_rows(args.out/"drift.csv",rows)
            continue
        total=len(models)*len(ns)*(1 if study=="known" else len(sizes)*reps); count=0
        for p in models:
            for n in ns:
                if study=="known":
                    rows+=comparison(p,n,d,M,rng,methods=methods); count+=1
                    print(f"{study}: {count}/{total}",flush=True)
                    write_rows(args.out/"known.csv",rows)
                else:
                    for N in sizes:
                        for i in range(reps):
                            if study=="estimated":
                                history=rvs(N,*p,rng=rng)
                                batch=comparison(p,n,d,M,rng,history=history,methods=methods)
                            else:
                                batch=[guarantee_row(p,n,N,d,R,M,rng,mode) for mode in ("median","guaranteed")]
                            for row in batch: row["replicate"]=i
                            rows+=batch; count+=1
                            print(f"{study}: {count}/{total}",flush=True)
                            write_rows(args.out/(study+".csv"),rows)
                            if study=="estimated":
                                write_rows(args.out/"estimated_summary.csv",summarize_estimated(rows))
                            if study=="guarantee":
                                write_rows(args.out/"guarantee_summary.csv",guarantee_summary(rows))
    manifest["completed"]=True
    (args.out/"manifest.json").write_text(json.dumps(manifest,indent=2))
    print("Completed. Review raw counts and manifest; no claim of publication validity.")

if __name__=="__main__": main()
