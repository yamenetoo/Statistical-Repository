"""Static source scan; install package first."""
import argparse,json
from pathlib import Path
from deepshape.discovery import scan_archive as scan,scan_cran
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('directory',type=Path); p.add_argument('--out',type=Path,default=Path('cran_discovery.json')); p.add_argument('--online',action='store_true'); p.add_argument('--limit',type=int); p.add_argument('--archives',action='store_true'); a=p.parse_args()
    if a.online: scan_cran(a.directory,limit=a.limit,archives=a.archives)
    else:
        rows=[]
        for path in sorted(a.directory.glob('*.tar.gz')):
            try: rows.append(scan(path))
            except Exception as e: rows.append({'archive':path.name,'error':str(e)})
        a.out.write_text(json.dumps(rows,indent=2)); print(f'{len(rows)} archives scanned; {a.out}')
