"""Write data/MANIFEST.csv: SHA-256 of every raw, derived and resource file. Run from milestone1/ after run_milestone1.sh."""
import hashlib, os, csv
KIND={"data/raw":"raw (source)","matrices":"derived","resources":"resource","track_b/inputs":"derived (Track B input)"}
rows=[]
for root,kind in KIND.items():
    for dp,dn,fn in os.walk(root):
        dn.sort()
        for f in sorted(fn):
            if f==".DS_Store": continue
            p=os.path.join(dp,f); h=hashlib.sha256()
            with open(p,"rb") as fh:
                for ch in iter(lambda: fh.read(1<<20), b""): h.update(ch)
            rows.append((p,kind,os.path.getsize(p),h.hexdigest()))
with open("data/MANIFEST.csv","w",newline="") as fh:
    w=csv.writer(fh); w.writerow(["path","kind","bytes","sha256"]); w.writerows(rows)
print(len(rows),"files written to data/MANIFEST.csv")
