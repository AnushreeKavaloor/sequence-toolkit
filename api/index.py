from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse
from pathlib import Path
from pydantic import BaseModel
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq
from io import StringIO
from urllib.request import urlopen, Request
from urllib.parse import quote
import os, json, re
import psycopg

app = FastAPI(title="Sequence Toolkit API", version="1.0.1")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["*"], allow_headers=["*"])

FRONTEND = Path(__file__).resolve().parent.parent / "index.html"

@app.get("/", include_in_schema=False)
def homepage():
    if not FRONTEND.exists():
        return {"detail": "Sequence Toolkit frontend file is missing from the deployment."}
    return FileResponse(FRONTEND, media_type="text/html")

@app.get("/index.html", include_in_schema=False)
def index_page():
    return homepage()

def db():
    url = os.environ.get("DATABASE_URL")
    if not url: raise RuntimeError("DATABASE_URL is not configured")
    return psycopg.connect(url, connect_timeout=10)

def init_db():
    with db() as con:
        con.execute("""CREATE TABLE IF NOT EXISTS analyses (
            id BIGSERIAL PRIMARY KEY,
            created_at TIMESTAMPTZ NOT NULL DEFAULT NOW(),
            kind TEXT NOT NULL,
            summary TEXT NOT NULL,
            detail JSONB NOT NULL DEFAULT '{}'::jsonb
        )""")
def save(kind, summary, detail=None):
    init_db()
    with db() as con:
        con.execute("INSERT INTO analyses(kind,summary,detail) VALUES (%s,%s,%s)",(kind,summary,json.dumps(detail or {})))

def clean(s): return ''.join(c for c in s.upper() if not c.isspace() and not c.isdigit())
def parse_fasta(text):
    records=[]
    for r in SeqIO.parse(StringIO(text),"fasta"):
        seq=clean(str(r.seq))
        if not seq: continue
        bad=set(seq)-set("ACGTUNRYSWKMBDHV")
        if bad: raise ValueError("Invalid DNA characters: "+", ".join(sorted(bad)))
        records.append((r.id,seq))
    if not records: raise ValueError("No valid FASTA records found. Headers must begin with >.")
    return records
def orfs(seq):
    found=[]
    for frame in range(3):
        for strand, s in [("+",seq),("-",str(Seq(seq).reverse_complement()))]:
            for i in range(frame,len(s)-2,3):
                if s[i:i+3]=="ATG":
                    for j in range(i+3,len(s)-2,3):
                        if s[j:j+3] in ("TAA","TAG","TGA"):
                            found.append({"strand":strand,"frame":frame+1,"start":i+1,"end":j+3,"length_aa":(j-i)//3})
                            break
    return found[:100]
class FastaIn(BaseModel): fasta:str
class MutationIn(BaseModel): reference:str; variant:str
class NcbiIn(BaseModel): accession:str
@app.get("/api/health")
def health(): return {"status":"ok","service":"Sequence Toolkit"}
@app.post("/api/analyze")
def analyze(data:FastaIn):
    if len(data.fasta)>5_000_000: return {"error":"FASTA input exceeds 5 MB."}
    try: records=parse_fasta(data.fasta)
    except ValueError as e: return {"error":str(e)}
    report=[]; total=0; gc_total=0
    for name,s in records:
        c=Counter(s); n=len(s); gc=round(100*(c["G"]+c["C"])/n,2)
        report.append({"id":name,"length":n,"gc_content":gc,"a":c["A"],"t":c["T"],"g":c["G"],"c":c["C"]})
        total+=n; gc_total+=c["G"]+c["C"]
    first=records[0][1]
    result={"report":report,"total_bases":total,"average_gc":round(100*gc_total/total,2),"orfs":orfs(first),"reverse_complement":str(Seq(first).reverse_complement())[:500],"protein":str(Seq(first).translate(to_stop=False))[:500]}
    save("analyze",f"{len(records)} sequences · {total} bases",{"ids":[x[0] for x in records]})
    return result
@app.post("/api/mutations")
def mutations(data:MutationIn):
    ref,var=clean(data.reference),clean(data.variant)
    allowed=set("ACGTUNRYSWKMBDHV")
    if not ref or not var or set(ref+var)-allowed: return {"error":"Enter valid non-empty DNA sequences."}
    if len(ref)!=len(var):
        return {"error":"Sequence lengths differ. Please use sequences of equal length for SNP comparison."}
    snps=[{"position":i+1,"reference":a,"variant":b,"change":a+">"+b} for i,(a,b) in enumerate(zip(ref,var)) if a!=b]
    save("mutations",f"{len(snps)} sequence differences",{"snps":len(snps)})
    return {"mode":"snp","hamming":len(snps),"snps":snps}
@app.post("/api/fetch_ncbi")
def fetch_ncbi(data:NcbiIn):
    acc=data.accession.strip()
    if not re.fullmatch(r"[A-Za-z0-9_.-]{3,30}",acc): return {"error":"Enter a valid NCBI accession ID."}
    try:
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id="+quote(acc)+"&rettype=fasta&retmode=text"
        req=Request(url,headers={"User-Agent":"SequenceToolkit/1.0 contact: user"})
        fasta=urlopen(req,timeout=15).read().decode("utf-8")
        if not fasta.lstrip().startswith(">"): return {"error":"NCBI did not return a FASTA record for that accession."}
        return {"fasta":fasta}
    except Exception: return {"error":"Could not fetch this accession from NCBI. Check the ID and try again."}
@app.get("/api/history")
def history():
    init_db()
    with db() as con:
        rows=con.execute("SELECT id,created_at,kind,summary FROM analyses ORDER BY id DESC LIMIT 30").fetchall()
    return {"history":[{"id":r[0],"created_at":r[1].isoformat(),"kind":r[2],"summary":r[3]} for r in rows]}
