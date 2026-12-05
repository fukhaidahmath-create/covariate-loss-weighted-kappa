"""Restore the frozen source/output tree from the five scientific archives."""
from pathlib import Path
import argparse, zipfile, hashlib, csv
p=argparse.ArgumentParser(); p.add_argument('--out',default='restored_computational_record'); a=p.parse_args()
root=Path(__file__).resolve().parent; out=Path(a.out).resolve()
if out.exists() and any(out.iterdir()): raise SystemExit('Choose a new empty output directory.')
out.mkdir(parents=True,exist_ok=True)
for f in sorted((root/'archives').glob('*.zip')):
    with zipfile.ZipFile(f) as z:
        for n in z.namelist():
            q=(out/n).resolve()
            if not q.is_relative_to(out): raise ValueError(n)
        z.extractall(out)
with (out/'SHA256_MANIFEST.csv').open(encoding='utf-8',newline='') as f: rows=list(csv.DictReader(f))
for r in rows:
    q=out/r['path']; assert q.stat().st_size==int(r['bytes']) and hashlib.sha256(q.read_bytes()).hexdigest()==r['sha256'], r['path']
print(f'PASS: {len(rows)} original files restored and verified in {out}')
