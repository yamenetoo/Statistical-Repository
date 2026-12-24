"""CRAN and literature discovery. Network actions are explicit, bounded and resumable."""
import gzip,json,re,tarfile,time,os,tempfile
from pathlib import Path
from urllib.request import urlopen,Request
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor

CRAN='https://cran.r-project.org'
def fetch(url,limit=40_000_000,timeout=45):
    with urlopen(Request(url,headers={'User-Agent':'DeepShapeResearch/0.2 (academic catalogue)'}),timeout=timeout) as r:
        data=r.read(limit+1)
    if len(data)>limit: raise ValueError('download exceeds size limit')
    return data

def atomic_write(path,data):
    path=Path(path)
    fd,tmp=tempfile.mkstemp(prefix=path.name+'.',suffix='.tmp',dir=path.parent)
    try:
        with os.fdopen(fd,'wb') as stream: stream.write(data)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp): os.unlink(tmp)

def index_records(raw):
    if raw[:2]==b'\x1f\x8b': raw=gzip.decompress(raw)
    return [dict(re.findall(r'(?m)^([A-Za-z][\w-]*):\s*([^\n]+)',b)) for b in raw.decode('utf8','replace').split('\n\n') if re.search(r'(?m)^Package:',b)]

def scan_archive(path):
    exports=set(); functions=set(); docs=set(); metadata={}
    with tarfile.open(path,'r:*') as tar:
        for m in tar:
            if not m.isfile() or m.size>4_000_000: continue
            parts=Path(m.name).parts
            if len(parts)<2: continue
            if m.name.endswith('/DESCRIPTION'):
                metadata=dict(re.findall(r'(?m)^([\w-]+):\s*([^\n]+)',tar.extractfile(m).read().decode('utf8','replace')))
            elif m.name.endswith('/NAMESPACE'):
                s=tar.extractfile(m).read().decode('utf8','replace')
                for block in re.findall(r'export\s*\(([^)]*)\)',s): exports.update(x.strip(' \t\n\r\"\'') for x in block.split(','))
            elif parts[1]=='R' and m.name.lower().endswith('.r'):
                functions.update(re.findall(r'(?m)^\s*([A-Za-z][A-Za-z0-9._]*)\s*(?:<-|=)\s*function\s*\(',tar.extractfile(m).read().decode('utf8','replace')))
            elif parts[1]=='man' and m.name.endswith('.Rd'):
                docs.update(re.findall(r'\\alias\{([^}]+)\}',tar.extractfile(m).read().decode('utf8','replace')))
    groups={}
    for n in exports|functions|docs:
        if len(n)>1 and n[0] in 'dpqr': groups.setdefault(n[1:],set()).add(n[0])
    return {'archive':Path(path).name,'package':metadata.get('Package'),'version':metadata.get('Version'),'candidates':[{'suffix':n,'functions':sorted(c),'exported':sorted(p+n for p in c if p+n in exports),'documented':sorted(p+n for p in c if p+n in docs),'status':'unverified candidate'} for n,c in sorted(groups.items()) if {'d','p'}<=c or len(c)>=3]}

def scan_cran(output,limit=None,workers=3,mirror=CRAN,archives=False):
    """Scan all current index entries when limit=None; optionally archived versions of indexed packages.
    Cache and per-archive error records make the job resumable. No downloaded R code is executed.
    """
    output=Path(output); output.mkdir(parents=True,exist_ok=True); cache=output/'archives'; cache.mkdir(exist_ok=True)
    rows=index_records(fetch(mirror+'/src/contrib/PACKAGES.gz')); index_count=len(rows)
    archive_listing_error=None
    if archives:
        try:
            page=fetch(mirror+'/src/contrib/Archive/',limit=20_000_000).decode()
            known={r['Package'] for r in rows}
            old=set(re.findall(r'href="([A-Za-z][A-Za-z0-9.]*)/"',page))
            rows.extend({'Package':pkg,'Version':None} for pkg in sorted(old-known))
        except Exception as e: archive_listing_error=str(e)
    rows=rows if limit is None else rows[:limit]
    def task(row):
        pkg,version=row['Package'],row['Version']; names=[(f'{pkg}_{version}.tar.gz',mirror+'/src/contrib/')] if version else []; out=[]
        if archives:
            try:
                page=fetch(mirror+'/src/contrib/Archive/'+pkg+'/',limit=5_000_000).decode(); names.extend((n,mirror+'/src/contrib/Archive/'+pkg+'/') for n in sorted(set(re.findall(r'href="('+re.escape(pkg)+r'_[^"/]+\.tar\.gz)"',page))))
            except Exception as e: out.append({'package':pkg,'archive_index_error':str(e)})
        for name,base in names:
            p=cache/name; record=output/(name+'.json')
            if record.exists():
                try:
                    cached=json.loads(record.read_text())
                    if not isinstance(cached,dict) or 'candidates' not in cached: raise ValueError('invalid cache record')
                    out.append(cached); continue
                except (ValueError,OSError) as exc:
                    out.append({'package':pkg,'archive':name,'cache_warning':str(exc)})
            try:
                if not p.exists(): atomic_write(p,fetch(base+name))
                try: r=scan_archive(p)
                except (tarfile.TarError,EOFError,OSError):
                    atomic_write(p,fetch(base+name)); r=scan_archive(p)
                r['source']=base+name
                atomic_write(record,json.dumps(r,indent=2).encode('utf8')); out.append(r)
            except Exception as e: out.append({'package':pkg,'archive':name,'error':str(e)})
        return out
    with ThreadPoolExecutor(max_workers=max(1,min(workers,6))) as pool: result=[x for group in pool.map(task,rows) for x in group]
    report={'index_packages':len(rows),'archive_records':len(result),'current_index_total':index_count,'archive_listing_error':archive_listing_error,'scope':'current CRAN index; archive root and archived versions if requested; inspect error records and archive_listing_error for incomplete coverage','records':result}; atomic_write(output/'scan.json',json.dumps(report,indent=2).encode('utf8')); return report

def verify_candidate(dist,params,k=199):
    """Numerically screen a trusted Python adapter, not downloaded executable R code."""
    from .geometry import validate
    rows=[]
    for t in params:
        try: rows.append(validate(dist(*t),k))
        except Exception as e: rows.append({'passed_numerical_screen':False,'error':str(e)})
    return {'checks':rows,'passed':bool(rows) and all(r['passed_numerical_screen'] for r in rows),'scope':'finite numerical checks; not proof'}

def literature_search(query,rows=30,until=None):
    args={'query.bibliographic':query,'rows':min(max(rows,1),100),'select':'DOI,title,author,published,URL,abstract'}
    if until: args['filter']='until-pub-date:'+until
    data=json.loads(fetch('https://api.crossref.org/works?'+urlencode(args),limit=12_000_000))
    return [{'doi':i.get('DOI'),'title':i.get('title',[''])[0],'published':i.get('published'),'url':i.get('URL'),'abstract':i.get('abstract',''),'status':'bibliographic candidate; full text and priority not verified'} for i in data['message']['items']]

def extract_formula_candidates(text):
    """Extract exact snippets and offsets, not executable expressions or inferred identities."""
    pattern=r'(?is)(?:\\\[.*?\\\]|\$\$.*?\$\$|\\begin\{(?:equation\*?|align\*?)\}.*?\\end\{(?:equation\*?|align\*?)\}|[^\n]*(?:CDF|PDF|quantile function|cumulative distribution function|probability density function)[^\n]*)'
    return [{'start':m.start(),'end':min(m.end(),m.start()+4000),'text':m.group()[:4000],'status':'requires formula transcription and validation'} for m in re.finditer(pattern,text) if m.group().strip()]
