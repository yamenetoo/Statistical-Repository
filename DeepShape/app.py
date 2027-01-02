import json
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
from deepshape import catalogue,Engine,benchmark_proofs,local_rank
from deepshape.application import fit_lifetime,SOURCE
st.set_page_config(page_title='DeepShape Research',layout='wide')
st.title('DeepShape | Probability Distribution Assessment')
st.caption('v0.2.0 — bounded-domain numerical prototype, not a proof of global novelty')
cat=catalogue(); tabs=st.tabs(['Novelty analysis','Symbolic benchmark','Real data','Catalogue'])
with tabs[0]:
    candidate=st.sidebar.selectbox('Candidate',list(cat),index=list(cat).index('zubair_exp'))
    options=[n for n in cat if n!=candidate]; defaults=[n for n in ['cegp_exp','gamma','weibull','exponential'] if n in options]
    refs=st.sidebar.multiselect('Reference families',options,default=defaults); metric=st.sidebar.selectbox('Metric',['shape','full']); delta=st.sidebar.slider('Threshold',0.,.25,.05,.005); n=st.sidebar.slider('Candidate points',4,40,8); refine=st.sidebar.checkbox('Local numerical refinement',True)
    if st.sidebar.button('Run analysis'):
        if not refs: st.error('Select at least one reference.')
        else:
            with st.spinner('Comparing finite parameter domains...'):
                e=Engine([cat[r] for r in refs],bank_size=24); st.session_state['report']=e.assess(cat[candidate],n,delta,metric,refine)
    r=st.session_state.get('report')
    if r:
        st.subheader(r['candidate']+' — '+r['metric']); cols=st.columns(4)
        for c,key in zip(cols,['FNI_estimate','ANI_estimate','NCI_estimate','RI_estimate']): c.metric(key,f'{r[key]:.5f}')
        st.warning(r['status']); st.plotly_chart(px.line(pd.DataFrame(r['coverage_curve']),x='delta',y='coverage',title='Novelty coverage curve'),use_container_width=True)
        i=st.slider('Candidate design point',0,len(r['points'])-1,0) if len(r['points'])>1 else 0; point=r['points'][i]; st.write(point['theta']); st.dataframe(pd.DataFrame(point['ranking']))
        f=cat[r['candidate']]; d=f.distribution([point['theta'][k] for k in f.names]); nr=point['ranking'][0]; g=cat[nr['family']]; gd=g.distribution([nr['parameters'][k] for k in g.names]); x=np.unique(np.r_[d.ppf(np.linspace(.001,.999,300)),gd.ppf(np.linspace(.001,.999,300))]); fig=go.Figure(); fig.add_scatter(x=x,y=d.cdf(x),name=f.name); fig.add_scatter(x=x,y=gd.cdf(x),name=g.name,line=dict(dash='dash')); fig.update_layout(title='CDF comparison (original units)'); st.plotly_chart(fig,use_container_width=True)
        st.json(local_rank(f,[point['theta'][k] for k in f.names])); st.download_button('Export JSON',json.dumps(r,indent=2),'deepshape_report.json','application/json')
with tabs[1]: st.json(benchmark_proofs()); st.caption('Known analytic identities, not discovered by a trained neural model.')
with tabs[2]:
    st.caption('boot::aircondit — sorted failure intervals, descriptive fits'); st.write(SOURCE); st.dataframe(pd.DataFrame(fit_lifetime()['fits']))
with tabs[3]: st.dataframe(pd.DataFrame([{'family':f.name,'group':f.group,'bounds':str(dict(zip(f.names,f.bounds))),'source':f.source} for f in cat.values()]))

st.divider()
st.header('Extended research tools — v0.2.0')
from deepshape.expanded import expanded_catalogue,catalogue_records
from deepshape.experiments import monte_carlo,predictive_cv
from deepshape.atlas import atlas
from deepshape.reporting import export_report
import tempfile
with st.expander('Expanded catalogue'):
    if st.button('Build and numerically screen catalogue'):
        st.session_state['expanded_records']=catalogue_records(expanded_catalogue())
    if 'expanded_records' in st.session_state:
        st.dataframe(pd.DataFrame(st.session_state['expanded_records'])); st.download_button('Download catalogue JSON',json.dumps(st.session_state['expanded_records'],indent=2),'catalogue.json')
with st.expander('Interactive 3D atlas'):
    selected=st.multiselect('Atlas families',list(cat),default=['normal','gamma','weibull','beta','kumaraswamy','cegp_exp']);
    if st.button('Build atlas') and selected:
        st.plotly_chart(atlas(Engine([cat[n] for n in selected],bank_size=48)),use_container_width=True)
with st.expander('Monte Carlo power and predictive utility'):
    reps=st.number_input('Replications per cell',min_value=10,max_value=5000,value=100,step=10)
    if st.button('Run Monte Carlo'):
        mc=monte_carlo(repetitions=int(reps)); st.dataframe(pd.DataFrame(mc['rows'])); st.plotly_chart(px.line(pd.DataFrame(mc['rows']),x='n',y='rate',color='scenario',markers=True),use_container_width=True); st.caption(mc['scope'])
    if st.button('Run descriptive cross-validation'): st.json(predictive_cv())
if st.session_state.get('report') and st.button('Generate PDF and LaTeX'):
    with tempfile.TemporaryDirectory() as td:
        exports=export_report(st.session_state['report'],td)
        for kind in ('pdf','tex','json'):
            with open(exports[kind],'rb') as f: st.download_button('Download '+kind.upper(),f.read(),'report.'+kind,key='export_'+kind)
