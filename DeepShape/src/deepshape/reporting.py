"""Structured English, Arabic and Persian research reports with explicit scope."""
from pathlib import Path
import html,json,re,shutil,subprocess,tempfile
from .localization import report_text,translated_warning


def summary(report):
    return [(k,str(report[k])) for k in ('candidate','metric','n_evaluated','FNI_estimate','ANI_estimate','NCI_estimate','RI_estimate','delta','search_mode','status') if k in report]


def latex_escape(s):
    table={'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','{':r'\{','}':r'\}','~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
    return ''.join(table.get(c,c) for c in str(s))


def export_report(report,output,*,lang='en',rtl_font='Noto Naskh Arabic'):
    """Export JSON/HTML/LaTeX and PDF. RTL PDF requires XeLaTeX and a local font.

    PDF failure returns pdf_error and no pdf key; HTML/TeX remain usable.
    Machine-readable JSON preserves original keys and data.
    """
    t=report_text(lang); p=Path(output); p.mkdir(parents=True,exist_ok=True)
    rtl=lang!='en'; rows=[(t.get('metric_label' if k=='metric' else k,k),t['numerical_status'] if k=='status' and v=='numerical approximation; no novelty certificate' else v) for k,v in summary(report)]
    warnings=[translated_warning(w,lang) for w in report.get('warnings',[])]
    (p/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf8')
    h=html.escape; direction='rtl' if rtl else 'ltr'
    table=''.join(f'<tr><th>{h(k)}</th><td dir="auto">{h(v)}</td></tr>' for k,v in rows)
    items=''.join(f'<li dir="auto">{h(w)}</li>' for w in warnings)
    markup=f'<!doctype html><html lang="{lang}" dir="{direction}"><meta charset="utf-8"><title>{h(t["title"])}</title><style>body{{font:16px/1.7 system-ui,sans-serif;max-width:900px;margin:3rem auto;padding:0 1.5rem;color:#17263a}}table{{border-collapse:collapse;width:100%}}th,td{{border-bottom:1px solid #d5dfe8;padding:.6rem;text-align:start}}th{{background:#edf3f7}}h1{{font-size:1.6rem}}li{{margin:.4rem 0}}</style><h1>{h(t["title"])}</h1><p>{h(t["subtitle"])}</p><table>{table}</table><h2>{h(t["limitations"])}</h2><ul>{items}</ul></html>'
    (p/'report.html').write_text(markup,encoding='utf8')
    lines=[r'\documentclass[11pt]{article}',r'\usepackage[margin=1in]{geometry}',r'\usepackage{booktabs}',r'\usepackage{array}']
    if rtl:
        if not re.fullmatch(r'[\w .-]{1,100}',rtl_font): raise ValueError('invalid font family name')
        language='arabic' if lang=='ar' else 'farsi'
        lines += [r'\usepackage{fontspec}',r'\usepackage{polyglossia}',r'\setdefaultlanguage{'+language+'}',r'\setotherlanguage{english}',r'\newfontfamily\arabicfont[Script=Arabic]{'+rtl_font+'}',r'\newfontfamily\persianfont[Script=Arabic]{'+rtl_font+'}']
    def tex(s):
        s=str(s)
        if not rtl: return latex_escape(s)
        if s.isascii(): return r'\textenglish{'+latex_escape(s)+'}'
        # Arabic-script fonts may not contain Latin glyphs; mark mixed-direction runs.
        parts=re.split(r'(\([A-Za-z0-9_./ +\-]+\)|[A-Za-z][A-Za-z0-9_.:/+\-]*(?: [A-Za-z][A-Za-z0-9_.:/+\-]*)*|[0-9]+(?:\.[0-9]+)?|—)',s)
        return ''.join(r'\textenglish{'+latex_escape(part)+'}' if i%2 else latex_escape(part) for i,part in enumerate(parts))
    lines += [r'\begin{document}',r'\section*{'+tex(t['title'])+'}',tex(t['subtitle']),r'\par\medskip',r'\begin{tabular}{p{5cm}p{8cm}}',r'\toprule '+tex(t['metric'])+' & '+tex(t['result'])+r' \\',r'\midrule']
    lines += [tex(k)+' & '+tex(v)+r' \\' for k,v in rows]
    lines += [r'\bottomrule',r'\end{tabular}',r'\section*{'+tex(t['limitations'])+'}']
    lines += [tex(w)+r'\par\smallskip' for w in warnings]; lines += [r'\end{document}']
    (p/'report.tex').write_text('\n'.join(lines),encoding='utf8')
    result={k:str(p/('report.'+k)) for k in ('json','html','tex')}
    target=p/'report.pdf'
    if target.exists(): target.unlink()  # Never return a stale PDF from another language/run.
    try:
        if rtl:
            exe=shutil.which('xelatex')
            if not exe: raise RuntimeError('XeLaTeX is required for Arabic/Persian PDF; use report.html or report.tex')
            with tempfile.TemporaryDirectory() as td:
                shutil.copyfile(p/'report.tex',Path(td)/'report.tex')
                run=subprocess.run([exe,'-no-shell-escape','-interaction=nonstopmode','-halt-on-error','report.tex'],cwd=td,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90,check=False)
                pdf=Path(td)/'report.pdf'
                if run.returncode or not pdf.is_file(): raise RuntimeError('XeLaTeX failed: '+run.stdout.decode('utf8','replace')[-1000:])
                shutil.copyfile(pdf,target)
        else:
            from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle
            from reportlab.lib.styles import getSampleStyleSheet
            from reportlab.lib import colors
            styles=getSampleStyleSheet(); content=[Paragraph(h(t['title']),styles['Title']),Paragraph(h(t['subtitle']),styles['BodyText']),Spacer(1,12)]
            data=[[Paragraph(h(k),styles['BodyText']),Paragraph(h(v),styles['BodyText'])] for k,v in [(t['metric'],t['result'])]+rows]
            table=Table(data,colWidths=[155,310]); table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce5ef')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,colors.grey),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f2f5f8')])]))
            content += [table,Spacer(1,12),Paragraph(h(t['limitations']),styles['Heading2'])]+[Paragraph(h(w),styles['BodyText']) for w in warnings]
            SimpleDocTemplate(str(target)).build(content)
        result['pdf']=str(target)
    except (OSError,RuntimeError,ImportError,subprocess.TimeoutExpired) as exc:
        if target.exists(): target.unlink()
        result['pdf_error']=str(exc)
    return result


def article_assets(output):
    """Export reproducible CSV tables and an interactive rejection-rate figure.

    Reads only existing experiment JSON files; no fabricated or interpolated results.
    """
    import csv
    p=Path(output); target=p/'article_assets'; target.mkdir(parents=True,exist_ok=True)
    files=[]
    for source,key in [('monte_carlo','rows'),('predictive','models'),('retrieval_benchmark','models')]:
        path=p/(source+'.json')
        if not path.is_file(): continue
        rows=json.loads(path.read_text(encoding='utf8'))[key]
        if not rows: continue
        fields=list(dict.fromkeys(k for row in rows for k in row))
        out=target/(source+'.csv')
        with out.open('w',newline='',encoding='utf8') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields); writer.writeheader(); writer.writerows(rows)
        files.append(str(out))
    path=p/'monte_carlo.json'
    if path.is_file():
        rows=json.loads(path.read_text(encoding='utf8'))['rows']
        import plotly.graph_objects as go
        fig=go.Figure()
        for name in sorted({r['scenario'] for r in rows}):
            selected=sorted((r for r in rows if r['scenario']==name),key=lambda r:r['n'])
            fig.add_scatter(x=[r['n'] for r in selected],y=[r['rate'] for r in selected],name=name,mode='lines+markers',error_y={'type':'data','symmetric':False,'array':[max(0.,r['ci95'][1]-r['rate']) for r in selected],'arrayminus':[max(0.,r['rate']-r['ci95'][0]) for r in selected]})
        fig.update_layout(title='Monte Carlo rejection rates — finite fixed bank',xaxis_title='Sample size',yaxis_title='Rejection rate',yaxis_range=[0,1])
        figure=target/'monte_carlo.html'; fig.write_html(figure,include_plotlyjs=True); files.append(str(figure))
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
            fig,ax=plt.subplots(figsize=(7,4.2))
            for name in sorted({r['scenario'] for r in rows}):
                selected=sorted((r for r in rows if r['scenario']==name),key=lambda r:r['n'])
                ax.errorbar([r['n'] for r in selected],[r['rate'] for r in selected],yerr=[[max(0.,r['rate']-r['ci95'][0]) for r in selected],[max(0.,r['ci95'][1]-r['rate']) for r in selected]],marker='o',label=name,capsize=2)
            ax.set(xscale='log',xlabel='Sample size',ylabel='Rejection rate',ylim=(-.02,1.02),title='Finite fixed-bank Monte Carlo'); ax.legend(fontsize=8); fig.tight_layout()
            figure=target/'monte_carlo.pdf'; fig.savefig(figure); plt.close(fig); files.append(str(figure))
        except ImportError: pass  # Optional plots extra.
    return files
