"""One-command reproducible experimental pipeline (small or publication-scale settings)."""
import argparse,json
from pathlib import Path
from .catalogue import catalogue
from .expanded import expanded_catalogue,catalogue_records
from .assessment import Engine
from .experiments import monte_carlo,predictive_cv,composite_exponential_test
from .symbolic import discover_mapping,nested_power_identity
from .certify import global_min_bounds,ks_bounds
from .atlas import atlas
from .reporting import export_report
from .discovery import scan_cran,literature_search,extract_formula_candidates

def run(output,reps=100,epochs=10,seed=42,neural=False):
    p=Path(output); p.mkdir(parents=True,exist_ok=True)
    def save(name,data): (p/(name+'.json')).write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf8')
    exclusions=[]; cat=expanded_catalogue(audit=exclusions); save('catalogue',catalogue_records(cat)); save('catalogue_exclusions',exclusions); c=catalogue(); e=Engine([c[n] for n in ('cegp_exp','gamma','weibull','normal','logistic','lognormal','student_t','beta','kumaraswamy','burr12')],k=199,bank_size=32,seed=seed)
    core=Engine([c['cegp_exp'],c['gamma'],c['weibull']],bank_size=24,seed=seed)
    r=core.assess(c['zubair_exp'],n=5,delta=.05,metric='shape'); export_report(r,p/'assessment')
    save('monte_carlo',monte_carlo(repetitions=reps,seed=seed)); save('predictive',predictive_cv(seed=seed))
    import sympy as s
    x,a,b,l=s.symbols('x alpha beta rate',positive=True)
    save('symbolic_discovery',discover_mapping(1-s.exp(-a*b*x),1-s.exp(-l*x),x,[a,b],[l]))
    save('nested_power_identity',nested_power_identity([a,b,l]))
    from .application import AIRCONDIT,AIRCONDIT7,SOURCE,SOURCE7,fit_lifetime
    save('real_applications',{'aircondit':{'source':SOURCE,'fits':fit_lifetime(AIRCONDIT),'cv':predictive_cv(AIRCONDIT,seed=seed)},'aircondit7':{'source':SOURCE7,'fits':fit_lifetime(AIRCONDIT7),'cv':predictive_cv(AIRCONDIT7,seed=seed)}})
    save('composite_exponential_demo',composite_exponential_test(AIRCONDIT,rate_bounds=(.001,.1),tol=.01,max_nodes=1000))
    # f(t) = |t-0.3| is 1-Lipschitz by reverse triangle inequality.
    save('certificate_demo',global_min_bounds(lambda t:abs(t[0]-.3),[(0.,1.)],1.,tol=1e-4))
    model=None
    if neural:
        import torch
        from .neural import train,evaluate,benchmark_retrieval
        torch.set_num_threads(2); held=['beta','kumaraswamy']; model,h=train(e,held,epochs=epochs,seed=seed); save('neural',{**h,**evaluate(model,e,held,k=3)}); torch.save({'state_dict':model.state_dict(),'k':e.k,'latent':model.latent},p/'encoder.pt')
        # Use the trained model in a complete-bank numerical assessment.
        hybrid=Engine(core.refs,k=e.k,bank_size=24,seed=seed,model=model,top_k=2)
        save('hybrid_assessment',hybrid.assess(c['zubair_exp'],n=5,delta=.05,metric='shape'))
        save('retrieval_benchmark',benchmark_retrieval(model,e,held,k=3))
    atlas(e,model).write_html(p/'atlas.html',include_plotlyjs=True)
    from .reporting import article_assets
    article_assets(p)
    for language in ('ar','fa'):
        localized=export_report(r,p/'assessment'/language,lang=language)
        if 'pdf_error' in localized: (p/'assessment'/language/'pdf_error.txt').write_text(localized['pdf_error'],encoding='utf8')
    save('manifest',{'version':'0.3.0','catalogue_records':len(cat),'monte_carlo_repetitions_per_cell':reps,'seed':seed,'neural':neural,'scope':'research run; CRAN and literature network mining require separate commands; no global originality claim'})
    return {'output':str(p),'catalogue_records':len(cat),'neural':neural}

def main(argv=None):
    a=argparse.ArgumentParser(description='DeepShape extended research tools'); sub=a.add_subparsers(dest='command',required=True)
    p=sub.add_parser('run'); p.add_argument('--out',default='results_v030'); p.add_argument('--reps',type=int,default=100); p.add_argument('--epochs',type=int,default=10); p.add_argument('--seed',type=int,default=42); p.add_argument('--neural',action='store_true')
    p=sub.add_parser('cran'); p.add_argument('--out',default='cran_scan'); p.add_argument('--limit',type=int); p.add_argument('--archives',action='store_true'); p.add_argument('--workers',type=int,default=3)
    p=sub.add_parser('literature'); p.add_argument('query'); p.add_argument('--until'); p.add_argument('--rows',type=int,default=30); p.add_argument('--out',default='literature.json')
    p=sub.add_parser('extract'); p.add_argument('file',type=Path); p.add_argument('--out',default='formula_candidates.json')
    p=sub.add_parser('catalogue'); p.add_argument('--out',default='catalogue.json')
    o=a.parse_args(argv)
    if o.command=='run': print(json.dumps(run(o.out,o.reps,o.epochs,o.seed,o.neural)))
    elif o.command=='cran':
        r=scan_cran(o.out,o.limit,o.workers,archives=o.archives); print(json.dumps({k:v for k,v in r.items() if k!='records'}))
    else:
        if o.command=='literature': r=literature_search(o.query,o.rows,o.until)
        elif o.command=='extract': r=extract_formula_candidates(o.file.read_text(encoding='utf8'))
        else: r=catalogue_records(expanded_catalogue())
        Path(o.out).write_text(json.dumps(r,indent=2,allow_nan=False),encoding='utf8'); print(f'Wrote {o.out}: {len(r)} records')
if __name__=='__main__': main()
