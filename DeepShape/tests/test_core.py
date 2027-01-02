import numpy as np
from scipy import stats
from deepshape import *
from deepshape.geometry import robust_distance,cdf_grid_distance
from deepshape.application import fit_lifetime

def test_catalogue():
    c=catalogue(); assert len(c)==34
    for f in c.values():
        t=[(a+b)/2 for a,b in f.bounds]; assert validate(f.distribution(t))['passed_numerical_screen'],f.name

def test_affine_invariance():
    u=grid(); assert robust_distance(shape(stats.norm(),u),shape(stats.norm(loc=6,scale=3),u))<1e-12
    assert cdf_grid_distance(stats.norm(),stats.norm(loc=6,scale=3))>.1

def test_heavy_tails(): assert np.isfinite(shape(stats.cauchy(),grid())).all()
def test_proofs(): assert all(p['identity_verified'] for p in benchmark_proofs().values())
def test_coverage():
    c=catalogue(); r=Engine([c['cegp_exp']],bank_size=8).assess(c['zubair_exp'],n=3,delta=.001)
    assert r['FNI_estimate']<1e-5; assert r['NCI_estimate']==0; assert r['RI_estimate']==1

def test_rank(): assert local_rank(catalogue()['redundant_exp'],[1.2,1.3])['rank']==1

def test_dkw():
    assert dkw_test(500)['reject'] is None
    assert dkw_test(500,certified_lower=.5)['reject'] is True
    assert sufficient_n(.05)>0

def test_application():
    r=fit_lifetime(); assert r['n']==12 and len(r['fits'])==4
    assert all(np.isfinite(f['AIC']) for f in r['fits'])

def test_self_reference():
    import pytest
    c=catalogue(); e=Engine([c['normal']]);
    with pytest.raises(ValueError): e.assess(c['normal'])

def test_full_known_containment():
    c=catalogue(); r=Engine([c['cegp_exp']],bank_size=8).assess(c['zubair_exp'],n=3,delta=.001,metric='full')
    assert r['FNI_estimate']<1e-5

def test_scanner(tmp_path):
    import importlib.util,tarfile,io
    from pathlib import Path
    spec=importlib.util.spec_from_file_location('scanner',Path(__file__).parents[1]/'tools'/'scan_cran.py'); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    path=tmp_path/'sample.tar.gz'
    with tarfile.open(path,'w:gz') as t:
        data=b'export(dfoo,pfoo,qfoo,rfoo)'; info=tarfile.TarInfo('pkg/NAMESPACE'); info.size=len(data); t.addfile(info,io.BytesIO(data))
    assert m.scan(path)['candidates'][0]['suffix']=='foo'

def test_neural_smoke():
    import pytest
    torch=pytest.importorskip('torch'); torch.set_num_threads(2)
    from deepshape.neural import train,evaluate,retrieve
    c=catalogue(); e=Engine([c['gamma'],c['weibull'],c['beta']],k=49,bank_size=8)
    model,h=train(e,['beta'],epochs=1,latent=4)
    assert np.isfinite(h['loss']).all()
    r=evaluate(model,e,['beta'],k=1); assert 0<=r['family_recall_at_k']<=1
    assert len(retrieve(model,e,shape(c['gamma'].distribution([1]),e.u),k=2))==2
