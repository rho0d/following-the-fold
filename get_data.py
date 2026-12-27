"""Optional retrieval of checksum-pinned project examples from official open data."""
from pathlib import Path
import hashlib,json,argparse,urllib.request,time
ROOT=Path(__file__).resolve().parent
ORIGIN='https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/'
def main(group,destination):
    manifest=json.loads((ROOT/'examples'/f'{group}.json').read_text())
    target=Path(destination).resolve()
    if sum(r['bytes'] for r in manifest.values())>365_000_000: raise ValueError('Manifest too large')
    for name,entry in manifest.items():
        url=entry['url']
        p=(target/name).resolve()
        if not p.is_relative_to(target) or not url.startswith(ORIGIN) or '..' in url:
            raise ValueError('Unexpected path or host')
        if p.exists():
            if hashlib.sha256(p.read_bytes()).hexdigest()!=entry['sha256']: raise ValueError('Changed file '+name)
            continue
        for i in range(3):
            try:
                with urllib.request.urlopen(url,timeout=25) as r:
                    if not r.url.startswith(ORIGIN): raise ValueError('Unexpected redirect')
                    data=r.read(entry['bytes']+1)
                break
            except OSError:
                if i==2:raise
                time.sleep(1+i)
        if len(data)!=entry['bytes'] or hashlib.sha256(data).hexdigest()!=entry['sha256']:
            raise ValueError('Checksum failure '+name)
        p.parent.mkdir(parents=True,exist_ok=True)
        with p.open('xb') as f: f.write(data)
    print(f'Checked {len(manifest)} files under {target}')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('group',choices=['demo','confirmation','alternate','scans'])
    cli.add_argument('destination')
    a=cli.parse_args()
    main(a.group,a.destination)
