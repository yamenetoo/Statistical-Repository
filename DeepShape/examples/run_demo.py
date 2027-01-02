from pathlib import Path
import json
from deepshape import catalogue,Engine,benchmark_proofs,local_rank
from deepshape.application import fit_lifetime,SOURCE
out=Path('results'); out.mkdir(exist_ok=True)
c=catalogue()
def save(name,obj): (out/name).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')
save('symbolic_proofs.json',benchmark_proofs())
save('redundancy.json',local_rank(c['redundant_exp'],[1.2,1.3]))
save('aircondit_fit.json',{**fit_lifetime(),'source':SOURCE})
for metric in ('shape','full'):
    save('zubair_'+metric+'.json',Engine([c['cegp_exp'],c['gamma'],c['weibull']],k=199,bank_size=24).assess(c['zubair_exp'],n=5,delta=.001,metric=metric))
