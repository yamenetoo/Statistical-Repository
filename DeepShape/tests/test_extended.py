import numpy as np
import pytest
from scipy import stats
from deepshape import *
from deepshape.expanded import catalogue_records
from deepshape.discovery import index_records,extract_formula_candidates,verify_candidate
from deepshape.experiments import fixed_bank_test

def test_expanded_catalogue():
    c=expanded_catalogue(); assert len(c)>=250
    assert len(catalogue_records(c))==len(c)
    f=c['beta_g__normal']; assert validate(f.distribution([1.3,1.5]))['passed_numerical_screen']

def test_discover_mapping():
    import sympy as s
    x,a,b,l=s.symbols('x alpha beta rate',positive=True)
    r=discover_mapping(1-s.exp(-a*b*x),1-s.exp(-l*x),x,[a,b],[l]); assert r['identity_verified'] and r['positive_domain_proved']

def test_discovery_static():
    assert index_records(b'Package: abc\nVersion: 1.0\n\n')[0]['Package']=='abc'
    assert extract_formula_candidates('The CDF is given by $$F(x)=x^2$$')
    assert verify_candidate(stats.gamma,[[1.],[2.]])['passed']

def test_global_min_bounds():
    r=global_min_bounds(lambda t:abs(t[0]-.3),[(0.,1.)],1.,tol=1e-4); assert r['lower']<=0<=r['upper'] and r['gap']<=1e-4
    a=novelty_bounds([[.1,.2],[.3,.4]],.1); assert a['FNI_lower']==.3 and a['FNI_upper']==.5

def test_ks_bounds():
    lo,hi=ks_bounds(stats.norm(),stats.norm(loc=1)); exact=2*stats.norm.cdf(.5)-1; assert lo<=exact<=hi

def test_monte_carlo():
    r=monte_carlo(sizes=(30,50),repetitions=5); assert len(r['rows'])==8
    assert fixed_bank_test([.1,.2,.3],[stats.expon()])['reject'] is False

def test_cv():
    r=predictive_cv(); assert len(r['models'])==4 and all(x['test_observations']==12 for x in r['models'])

def test_report(tmp_path):
    pytest.importorskip('reportlab'); from deepshape.reporting import export_report
    r=export_report({'candidate':'a_b','metric':'shape','FNI_estimate':.01,'warnings':['Not a proof.']},tmp_path)
    assert (tmp_path/'report.pdf').read_bytes().startswith(b'%PDF'); assert r'\_' in (tmp_path/'report.tex').read_text()

def test_atlas():
    pytest.importorskip('plotly'); from deepshape.atlas import atlas
    c=catalogue(); fig=atlas(Engine([c['gamma'],c['weibull']],k=49,bank_size=4)); assert len(fig.data)==2

def test_neural_objectives():
    torch=pytest.importorskip('torch'); torch.set_num_threads(2); from deepshape.neural import train
    c=catalogue(); m,r=train(Engine([c['gamma'],c['weibull']],49,8),epochs=1,latent=4)
    assert len(r['loss_components'][0])==5 and np.isfinite(r['loss_components']).all()

def test_exponential_certificate():
    from deepshape.certify import certified_exponential_distance
    r=certified_exponential_distance(stats.expon(scale=.5),(.5,3.),k=199,tol=.02,max_nodes=1000)
    assert r['lower']<=0 and r['upper']<.02
