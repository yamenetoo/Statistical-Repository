"""Article-ready structured report exports; numeric estimates are explicitly labelled."""
from pathlib import Path
import json

def summary(report):
    return [(k,str(report[k])) for k in ('candidate','metric','n_evaluated','FNI_estimate','ANI_estimate','NCI_estimate','RI_estimate','delta','status') if k in report]

def latex_escape(s):
    table={'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_','{':r'\{','}':r'\}','~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
    return ''.join(table.get(c,c) for c in str(s))

def export_report(report,output):
    from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.lib import colors
    from xml.sax.saxutils import escape
    p=Path(output); p.mkdir(parents=True,exist_ok=True); rows=summary(report); warnings=report.get('warnings',[])
    (p/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf8')
    lines=[r'\documentclass{article}',r'\usepackage[margin=1in]{geometry}',r'\usepackage{booktabs}',r'\begin{document}',r'\section*{DeepShape assessment}',r'\begin{tabular}{lp{8cm}}',r'\toprule Metric & Result \\',r'\midrule']
    lines += [latex_escape(k)+' & '+latex_escape(v)+r' \\' for k,v in rows]
    lines += [r'\bottomrule',r'\end{tabular}',r'\paragraph{Limitations.} '+latex_escape(' '.join(warnings)),r'\end{document}']
    (p/'report.tex').write_text('\n'.join(lines),encoding='utf8')
    styles=getSampleStyleSheet(); content=[Paragraph('DeepShape | Scientific assessment',styles['Title']),Paragraph('Finite-domain research estimates; no global novelty claim.',styles['BodyText']),Spacer(1,12)]
    data=[[Paragraph(escape(k),styles['BodyText']),Paragraph(escape(v),styles['BodyText'])] for k,v in [('Metric','Result')]+rows]
    t=Table(data,colWidths=[155,310]); t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce5ef')),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,colors.grey),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f2f5f8')])]))
    content += [t,Spacer(1,12),Paragraph('Limitations',styles['Heading2'])]+[Paragraph(escape(w),styles['BodyText']) for w in warnings]
    SimpleDocTemplate(str(p/'report.pdf')).build(content); return {k:str(p/('report.'+k)) for k in ('json','tex','pdf')}
