import json, io, tarfile
import numpy as np
import pytest
from scipy import stats
from deepshape import (Engine,catalogue,validate,novelty_bounds,composite_exponential_test,
                       bootstrap_design,nested_power_identity,rank_profile)

class InconsistentPDF:
    def __init__(self,multiplier): self.multiplier=multiplier
    def pdf(self,x): return self.multiplier*stats.norm.pdf(x)
    def cdf(self,x): return stats.norm.cdf(x)
    def ppf(self,u): return stats.norm.ppf(u)

@pytest.mark.parametrize('factor',[0.,2.])
def test_validator_rejects_bad_pdf(factor):
    assert not validate(InconsistentPDF(factor))['passed_numerical_screen']

def test_validator_full_mass():
    r=validate(stats.norm()); assert r['passed_numerical_screen'] and r['checks']['full_mass']
    assert abs(r['pdf_integral_estimate']-1)<.002

def test_fni_without_proof_has_trivial_upper():
    r=novelty_bounds([[0.,0.]])
    assert r['FNI_upper']==1. and not r['nontrivial_upper_conditional']
    with pytest.raises(ValueError): novelty_bounds([[-.1,.2]])

def test_hybrid_complete_and_shortlist(monkeypatch):
    pytest.importorskip('torch')
    from deepshape import neural
    class Model: k=49
    monkeypatch.setattr(neural,'retrieve',lambda *a,**kw:[{'family':'normal'}])
    c=catalogue(); refs=[c['normal'],c['exponential']]
    full=Engine(refs,k=49,model=Model(),top_k=1)
    assert full.nearest(stats.expon(),refine=False)[0]['family']=='exponential'
    short=Engine(refs,k=49,model=Model(),top_k=1,shortlist_only=True)
    assert len(short.nearest(stats.expon(),refine=False))==1
    assert len(short.nearest(stats.expon(),metric='full',refine=False))==2
    r=short.assess(c['exp_rate'],n=1,refine=False)
    assert r['search_mode']=='neural_shortlist_approximation' and 'may miss' in r['warnings'][0]

def test_composite_continuum():
    x=stats.expon(scale=.5).ppf((np.arange(80)+.5)/80)
    r=composite_exponential_test(x,(.5,4.),tol=.01,max_nodes=1000)
    assert r['interval'][0]<=1/160<=r['interval'][1] and r['reject'] is None
    assert composite_exponential_test(x,(.5,4.),evaluation_error=1e-6,tol=.01,max_nodes=1000)['reject'] is False

def test_bootstrap_iid_only():
    with pytest.raises(ValueError): bootstrap_design([.1,.2])
    r=bootstrap_design([.1,.1,.1],iid_design=True,repetitions=10)
    assert np.allclose(r['ANI_ci95'],[.1,.1]) and r['NCI_ci95']==[1.,1.]

def test_nested_and_rank_profile():
    import sympy as s
    a,b,c=s.symbols('a b c',positive=True)
    assert nested_power_identity([a,b,c])['identity_verified']
    assert rank_profile(catalogue()['redundant_exp'],n=4)['max_observed_rank']==1

def test_corrupt_cran_cache_recovers(tmp_path,monkeypatch):
    from deepshape import discovery as d
    archive=io.BytesIO()
    with tarfile.open(fileobj=archive,mode='w:gz') as t:
        data=b'Package: demo\nVersion: 1.0\n'; m=tarfile.TarInfo('demo/DESCRIPTION'); m.size=len(data); t.addfile(m,io.BytesIO(data))
    def fetch(url,*a,**kw): return b'Package: demo\nVersion: 1.0\n\n' if url.endswith('PACKAGES.gz') else archive.getvalue()
    monkeypatch.setattr(d,'fetch',fetch)
    (tmp_path/'archives').mkdir(); (tmp_path/'archives'/'demo_1.0.tar.gz').write_bytes(b'broken')
    (tmp_path/'demo_1.0.tar.gz.json').write_text('broken')
    r=d.scan_cran(tmp_path,limit=1,workers=1)
    assert any('cache_warning' in row for row in r['records'])
    assert any(row.get('package')=='demo' and 'candidates' in row for row in r['records'])
    assert json.loads((tmp_path/'demo_1.0.tar.gz.json').read_text())['package']=='demo'

def test_pca_neural_same_split():
    torch=pytest.importorskip('torch'); torch.set_num_threads(2)
    from deepshape.neural import train,benchmark_retrieval
    c=catalogue(); e=Engine([c['gamma'],c['weibull'],c['beta']],k=49,bank_size=8)
    m,_=train(e,['beta'],epochs=1,latent=4)
    r=benchmark_retrieval(m,e,['beta'],k=1)
    assert r['models'][0]['family_recall_at_k']==1 and r['models'][0]['pairwise_rmse']==0
    assert all(0<=a['family_recall_at_k']<=1 for a in r['models'])

def test_localized_report_and_pdf_failure(tmp_path,monkeypatch):
    from deepshape.reporting import export_report
    from deepshape.localization import ui_text
    import deepshape.reporting as reporting
    r={'candidate':'a_b','metric':'shape','FNI_estimate':.01,'status':'numerical approximation; no novelty certificate'}
    monkeypatch.setattr(reporting.shutil,'which',lambda _:None)
    for lang in ('ar','fa'):
        result=export_report(r,tmp_path/lang,lang=lang)
        assert 'pdf_error' in result and 'pdf' not in result
        assert 'dir="rtl"' in (tmp_path/lang/'report.html').read_text()
        assert r'\textenglish{a\_b}' in (tmp_path/lang/'report.tex').read_text()
        assert ui_text('Run analysis',lang)!='Run analysis'

def test_censored_exponential():
    from deepshape.application import exponential_censored_fit
    assert exponential_censored_fit([1,2,3],[1,0,1])['rate_mle']==pytest.approx(1/3)
    assert exponential_censored_fit([1,2],[0,0])['rate_mle'] is None

def test_invalid_candidate_rejected():
    from deepshape import Family
    f=Family('bad_pdf',(),(),lambda:InconsistentPDF(0.))
    with pytest.raises(ValueError,match='validity screen'): Engine([catalogue()['normal']],k=49).assess(f,refine=False)

def test_second_real_dataset():
    from deepshape.application import AIRCONDIT7,fit_lifetime
    assert len(AIRCONDIT7)==24 and AIRCONDIT7.sum()==1539
    assert fit_lifetime(AIRCONDIT7)['n']==24
