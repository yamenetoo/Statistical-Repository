"""Optional PyTorch metric autoencoder; retrieval is not a certificate."""
import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

class ShapeEncoder(nn.Module):
    def __init__(self,k=199,latent=16):
        super().__init__(); self.k=k; self.latent=latent
        self.encoder=nn.Sequential(nn.Linear(k,128),nn.GELU(),nn.Linear(128,64),nn.GELU(),nn.Linear(64,latent))
        self.decoder=nn.Sequential(nn.Linear(latent,64),nn.GELU(),nn.Linear(64,128),nn.GELU(),nn.Linear(128,k))
    def encode(self,x): return F.normalize(self.encoder(x),dim=-1,eps=1e-8)
    def forward(self,x):
        z=self.encode(x); increments=F.softplus(self.decoder(z)); y=torch.cumsum(increments,dim=-1)/(1+increments.sum(dim=-1,keepdim=True))-.5
        return z,y

def bank_arrays(engine):
    names=[]; qs=[]
    for name,(_,q) in engine.banks.items():
        names.extend([name]*len(q)); qs.extend(q)
    return np.asarray(names),np.asarray(qs,dtype=np.float32)

def train(engine,held_out=(),epochs=20,latent=16,seed=42,device='cpu',weights=(1.,4.,1.,.5,.5)):
    if epochs<1 or latent<2: raise ValueError('invalid training settings')
    torch.manual_seed(seed); rng=np.random.default_rng(seed); names,q=bank_arrays(engine)
    mask=~np.isin(names,list(held_out)); a=q[mask]
    if len(a)<2: raise ValueError('insufficient training points')
    model=ShapeEncoder(engine.k,latent).to(device); opt=torch.optim.AdamW(model.parameters(),lr=.002)
    x=torch.tensor(a,device=device); history=[]; components=[]
    u=(torch.arange(engine.k,device=device)+.5)/engine.k; tail=(u*(1-u))**(-.5); tail=tail/tail.mean()
    for _ in range(epochs):
        losses=[]; metrics=[]; model.train()
        for ix in np.array_split(rng.permutation(len(a)),max(1,int(np.ceil(len(a)/128)))):
            iy=rng.integers(0,len(a),size=len(ix)); az,ar=model(x[ix]); bz,br=model(x[iy]); true=((x[ix]-x[iy])**2).mean(-1).sqrt(); pred=(az-bz).norm(dim=-1)/2
            rec=((ar-x[ix])**2).mean()+((br-x[iy])**2).mean()
            metric=((pred-true)**2).mean()
            iz=rng.integers(0,len(a),size=len(ix)); cz=model.encode(x[iz]); true2=((x[ix]-x[iz])**2).mean(-1).sqrt(); pred2=(az-cz).norm(dim=-1)/2
            sign=torch.sign(true2-true); margin=torch.minimum((true2-true).abs(),torch.full_like(true,.02)); rank=F.relu(margin-sign*(pred2-pred)).mean()
            # Probability-grid resampling approximates empirical quantile noise; not exact affine augmentation.
            noise=torch.randn_like(x[ix])*.002; pert=torch.sort(torch.clamp(x[ix]+noise,-.4999,.4999),dim=-1).values
            inv=((az-model.encode(pert))**2).mean(); tails=(((ar-x[ix])**2)*tail).mean()+(((br-x[iy])**2)*tail).mean()
            terms=[rec,metric,rank,inv,tails]; loss=sum(w*t for w,t in zip(weights,terms)); opt.zero_grad(); loss.backward(); opt.step(); losses.append(float(loss.detach().cpu())); metrics.append([float(t.detach().cpu()) for t in terms])
        history.append(float(np.mean(losses))); components.append(np.mean(metrics,axis=0).tolist())
    model.eval(); return model,{'epochs':epochs,'loss':history,'training_points':len(a),'held_out_families':list(held_out),'seed':seed,'loss_components':components,'component_names':['reconstruction','metric','ranking','noise_invariance','tail'],'weights':list(weights),'warning':'noise invariance uses bounded monotone perturbations; true location/scale invariance is supplied by the robust representation; validate empirical sampling separately'}

@torch.no_grad()
def embed(model,q):
    x=torch.as_tensor(q,dtype=torch.float32,device=next(model.parameters()).device); return model.encode(x).cpu().numpy()

def retrieve(model,engine,query,k=5):
    names,q=bank_arrays(engine); z=embed(model,q); a=embed(model,np.asarray(query)[None,:])[0]; d=np.linalg.norm(z-a,axis=1)/2
    rows=[]
    for name in sorted(set(names)):
        rows.append({'family':str(name),'latent_distance':float(d[names==name].min())})
    return sorted(rows,key=lambda x:x['latent_distance'])[:k]

def evaluate(model,engine,held_out,k=5):
    names,q=bank_arrays(engine); held=np.isin(names,list(held_out)); ref=~held
    if not held.any() or not ref.any(): raise ValueError('nonempty holdout and reference required')
    qref=q[ref]; nref=names[ref]; zref=embed(model,qref); ztest=embed(model,q[held]); errors=[]; recalls=[]
    for qi,zi in zip(q[held],ztest):
        truth=np.sqrt(np.mean((qref-qi)**2,axis=1)); approx=np.linalg.norm(zref-zi,axis=1)/2
        target=nref[np.argmin(truth)]; ranked=list(dict.fromkeys(nref[np.argsort(approx)])); recalls.append(target in ranked[:k]); errors.extend((truth-approx)**2)
    return {'held_out_points':int(held.sum()),'family_recall_at_k':float(np.mean(recalls)),'k':k,'pairwise_rmse':float(np.sqrt(np.mean(errors))),'scope':'held-out query families vs training-family bank; family-generator leakage not yet audited'}

def benchmark_retrieval(model,engine,held_out,k=3):
    """Compare direct quantiles, unwhitened PCA and neural retrieval on the same split."""
    names,q=bank_arrays(engine); held=np.isin(names,list(held_out)); ref=~held
    if not held.any() or not ref.any() or k<1: raise ValueError('nonempty holdout and reference required')
    r,t=q[ref].astype(float),q[held].astype(float); labels=names[ref]
    mean=r.mean(0); _,_,basis=np.linalg.svd(r-mean,full_matrices=False)
    basis=basis[:model.latent]; pca_r=(r-mean)@basis.T; pca_t=(t-mean)@basis.T
    neural_r,neural_t=embed(model,r),embed(model,t); scores={n:[] for n in ('direct','pca','neural')}; errors={n:[] for n in scores}
    for i,query in enumerate(t):
        truth=np.linalg.norm(r-query,axis=1)/np.sqrt(engine.k)
        truth_name=labels[np.argmin(truth)]
        approximations={'direct':truth,'pca':np.linalg.norm(pca_r-pca_t[i],axis=1)/np.sqrt(engine.k),'neural':np.linalg.norm(neural_r-neural_t[i],axis=1)/2}
        for name,d in approximations.items():
            ordered=list(dict.fromkeys(labels[np.argsort(d)])); scores[name].append(truth_name in ordered[:k]); errors[name].extend((d-truth)**2)
    return {'models':[{'method':n,'family_recall_at_k':float(np.mean(scores[n])),'pairwise_rmse':float(np.sqrt(np.mean(errors[n])))} for n in scores],'k':k,'held_out_points':int(held.sum()),'pca_components':len(basis),'scope':'same held-out queries and bank; PCA fitted on reference bank only; direct is exact for this finite grid, not a global family solution; generator leakage not audited'}
