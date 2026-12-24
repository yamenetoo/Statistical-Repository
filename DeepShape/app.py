import json
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
from deepshape import catalogue,Engine,benchmark_proofs,local_rank
from deepshape.application import fit_lifetime,SOURCE
st.set_page_config(page_title='DeepShape Research',layout='wide')
from deepshape.localization import ui_text, report_text, translated_warning
lang=st.sidebar.selectbox('Language / اللغة / زبان',['en','ar','fa'],format_func=lambda x:{'en':'English','ar':'العربية','fa':'فارسی'}[x],key='language')
T=lambda key:ui_text(key,lang)
st.title(T('DeepShape | Probability Distribution Assessment'))
st.caption(T('v0.3.0 — bounded-domain numerical prototype, not a proof of global novelty'))
cat=catalogue(); tabs=st.tabs([T('Novelty analysis'),T('Symbolic benchmark'),T('Real data'),T('Catalogue')])
with tabs[0]:
    candidate=st.sidebar.selectbox(T('Candidate'),list(cat),index=list(cat).index('zubair_exp'),key='candidate')
    options=[n for n in cat if n!=candidate]; defaults=[n for n in ['cegp_exp','gamma','weibull','exponential'] if n in options]
    refs=st.sidebar.multiselect(T('Reference families'),options,default=defaults,key='refs_'+candidate); metric=st.sidebar.selectbox(T('Metric'),['shape','full'],key='metric'); delta=st.sidebar.slider(T('Threshold'),0.,.25,.05,.005,key='threshold'); n=st.sidebar.slider(T('Candidate points'),4,40,8,key='candidate_n'); refine=st.sidebar.checkbox(T('Local numerical refinement'),True,key='refine')
    if st.sidebar.button(T('Run analysis')):
        if not refs: st.error(T('Select at least one reference.'))
        else:
            with st.spinner(T('Comparing finite parameter domains...')):
                e=Engine([cat[r] for r in refs],bank_size=24); st.session_state['report']=e.assess(cat[candidate],n,delta,metric,refine)
                st.session_state.pop('report_exports',None)
    r=st.session_state.get('report')
    if r:
        st.subheader(r['candidate']+' — '+r['metric']); cols=st.columns(4)
        for c,key in zip(cols,['FNI_estimate','ANI_estimate','NCI_estimate','RI_estimate']): c.metric(key,f'{r[key]:.5f}')
        st.warning(report_text(lang)['numerical_status']); st.plotly_chart(px.line(pd.DataFrame(r['coverage_curve']),x='delta',y='coverage',title=T('Novelty coverage curve')),use_container_width=True)
        i=st.slider(T('Candidate design point'),0,len(r['points'])-1,0) if len(r['points'])>1 else 0; point=r['points'][i]; st.write(point['theta']); st.dataframe(pd.DataFrame(point['ranking']))
        f=cat[r['candidate']]; d=f.distribution([point['theta'][k] for k in f.names]); nr=point['ranking'][0]; g=cat[nr['family']]; gd=g.distribution([nr['parameters'][k] for k in g.names]); x=np.unique(np.r_[d.ppf(np.linspace(.001,.999,300)),gd.ppf(np.linspace(.001,.999,300))]); fig=go.Figure(); fig.add_scatter(x=x,y=d.cdf(x),name=f.name); fig.add_scatter(x=x,y=gd.cdf(x),name=g.name,line=dict(dash='dash')); fig.update_layout(title=T('CDF comparison (original units)')); st.plotly_chart(fig,use_container_width=True)
        st.json(local_rank(f,[point['theta'][k] for k in f.names])); st.download_button(T('Export JSON'),json.dumps(r,indent=2),'deepshape_report.json','application/json')
with tabs[1]: st.json(benchmark_proofs()); st.caption(T('Known analytic identities, not discovered by a trained neural model.'))
with tabs[2]:
    st.caption(T('boot::aircondit — sorted failure intervals, descriptive fits')); st.write(SOURCE); st.dataframe(pd.DataFrame(fit_lifetime()['fits']))
with tabs[3]: st.dataframe(pd.DataFrame([{'family':f.name,'group':f.group,'bounds':str(dict(zip(f.names,f.bounds))),'source':f.source} for f in cat.values()]))

st.divider()
st.header(T('Extended research tools — v0.3.0'))
from deepshape.expanded import expanded_catalogue,catalogue_records
from deepshape.experiments import monte_carlo,predictive_cv
from deepshape.atlas import atlas
from deepshape.reporting import export_report
import tempfile
with st.expander(T('Expanded catalogue')):
    if st.button(T('Build and numerically screen catalogue')):
        audit=[]; st.session_state['expanded_records']=catalogue_records(expanded_catalogue(audit=audit)); st.session_state['catalogue_exclusions']=audit
    if 'expanded_records' in st.session_state:
        st.dataframe(pd.DataFrame(st.session_state['expanded_records'])); st.download_button(T('Download catalogue JSON'),json.dumps(st.session_state['expanded_records'],indent=2),'catalogue.json')
with st.expander(T('Interactive 3D atlas')):
    selected=st.multiselect(T('Atlas families'),list(cat),default=['normal','gamma','weibull','beta','kumaraswamy','cegp_exp']);
    if st.button(T('Build atlas')) and selected:
        st.plotly_chart(atlas(Engine([cat[n] for n in selected],bank_size=48)),use_container_width=True)
with st.expander(T('Monte Carlo power and predictive utility')):
    reps=st.number_input(T('Replications per cell'),min_value=10,max_value=5000,value=100,step=10)
    if st.button(T('Run Monte Carlo')):
        mc=monte_carlo(repetitions=int(reps)); st.dataframe(pd.DataFrame(mc['rows'])); st.plotly_chart(px.line(pd.DataFrame(mc['rows']),x='n',y='rate',color='scenario',markers=True),use_container_width=True); st.caption(mc['scope'])
    if st.button(T('Run descriptive cross-validation')): st.json(predictive_cv())
if st.session_state.get('report') and st.button(T('Generate reports')):
    with tempfile.TemporaryDirectory() as td:
        exports=export_report(st.session_state['report'],td,lang=lang)
        st.session_state['report_exports']={kind:open(exports[kind],'rb').read() for kind in ('pdf','tex','json','html') if kind in exports}
        st.session_state['report_exports_lang']=lang
        st.session_state['report_pdf_error']=exports.get('pdf_error')
if st.session_state.get('report_exports_lang')==lang:
    if st.session_state.get('report_pdf_error'): st.warning(st.session_state['report_pdf_error'])
    for kind,data in st.session_state.get('report_exports',{}).items():
        st.download_button(T('Download')+' '+kind.upper(),data,'report.'+kind,key='export_'+kind)

