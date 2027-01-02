import argparse,json
from pathlib import Path
from .catalogue import catalogue
from .assessment import Engine
from .geometry import validate
from .identifiability import local_rank
from .symbolic import benchmark_proofs
from .application import fit_lifetime,SOURCE

def main(argv=None):
    p=argparse.ArgumentParser(description='DeepShape research prototype')
    sub=p.add_subparsers(dest='command',required=True)
    sub.add_parser('list'); sub.add_parser('proofs'); sub.add_parser('application')
    a=sub.add_parser('assess'); a.add_argument('candidate'); a.add_argument('--refs',nargs='+',required=True); a.add_argument('--metric',choices=['shape','full'],default='shape'); a.add_argument('--n',type=int,default=12); a.add_argument('--bank',type=int,default=32); a.add_argument('--k',type=int,default=199); a.add_argument('--delta',type=float,default=.05); a.add_argument('--no-refine',action='store_true'); a.add_argument('--out',type=Path)
    a=sub.add_parser('rank'); a.add_argument('family'); a.add_argument('theta',type=float,nargs='*')
    a=sub.add_parser('validate'); a.add_argument('family'); a.add_argument('theta',type=float,nargs='*')
    a=sub.add_parser('neural-demo'); a.add_argument('--epochs',type=int,default=10); a.add_argument('--out',type=Path)
    args=p.parse_args(argv); cat=catalogue()
    if args.command=='list': r=[{'name':f.name,'bounds':dict(zip(f.names,f.bounds)),'source':f.source,'group':f.group} for f in cat.values()]
    elif args.command=='proofs': r=benchmark_proofs()
    elif args.command=='application': r={**fit_lifetime(),'source':SOURCE}
    elif args.command=='rank': r=local_rank(cat[args.family],args.theta)
    elif args.command=='validate': r=validate(cat[args.family].distribution(args.theta))
    elif args.command=='assess': r=Engine([cat[n] for n in args.refs],args.k,args.bank).assess(cat[args.candidate],args.n,args.delta,args.metric,not args.no_refine)
    elif args.command=='neural-demo':
        import torch
        from .neural import train,evaluate
        torch.set_num_threads(2); held=['beta','kumaraswamy']; e=Engine([cat[n] for n in ['gamma','weibull','normal','logistic','lognormal','student_t','beta','kumaraswamy','burr12']],bank_size=96); m,h=train(e,held,epochs=args.epochs); r={**h,**evaluate(m,e,held)}
    text=json.dumps(r,indent=2,allow_nan=False); out=getattr(args,'out',None)
    if out: out.parent.mkdir(parents=True,exist_ok=True); out.write_text(text,encoding='utf-8'); print(f'Wrote {out}')
    else: print(text)
if __name__=='__main__': main()
