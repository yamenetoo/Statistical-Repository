"""Interactive 3D PCA or neural atlas. Visual proximity is not proof of equivalence."""
import numpy as np

def atlas(engine,model=None):
    import plotly.graph_objects as go
    names=[]; qs=[]; params=[]
    for f in engine.refs:
        t,q=engine.banks[f.name]; names.extend([f.name]*len(q)); qs.extend(q); params.extend([str(dict(zip(f.names,map(float,row)))) for row in t])
    a=np.asarray(qs)
    if model is not None:
        from .neural import embed
        a=embed(model,a)
    a=a-a.mean(0); _,_,v=np.linalg.svd(a,full_matrices=False); y=a@v[:3].T
    y=np.pad(y,((0,0),(0,max(0,3-y.shape[1])))); names=np.asarray(names); params=np.asarray(params); fig=go.Figure()
    for n in sorted(set(names)):
        m=names==n; fig.add_scatter3d(x=y[m,0],y=y[m,1],z=y[m,2],mode='markers',name=n,text=params[m],marker={'size':3})
    fig.update_layout(title='DeepShape 3D atlas (PCA projection; approximate visualization)',scene={'xaxis_title':'PC1','yaxis_title':'PC2','zaxis_title':'PC3'}); return fig
