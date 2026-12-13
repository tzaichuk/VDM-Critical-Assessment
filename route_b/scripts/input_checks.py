from pathlib import Path
import hashlib
from urllib.parse import urlsplit, urlunsplit
RUNS = {"SRR32360557", "SRR32360587", "SRR39135636", "SRR39135632"}
INPUTS = {
 "01_VDM/Source_Code/vdnamic-main.zip": "a416475bf02bac27177f6e0ffc61681bf52e3fa256d03fc24023d6513152ea7a",
 "02_xVDM/Source_Code/xVDM-main.zip": "22a0cf6ca1968c554b22791a9777c39d6c859a1503ca343eeb386e642050d0d3",
 "13_Reference_Genome/GRCz11_Ensembl109/Danio_rerio.GRCz11.109.chr.gtf.gz": "002dee776058985d65ff6d472a3fce36df7e0aef6ae8bfe65d4ac833e55a82da",
}
def verify(path, expected):
    with open(path, "rb") as f:
        actual = hashlib.file_digest(f, "sha256").hexdigest()
    if actual != expected:
        raise ValueError(f"SHA256 mismatch: {path}")
    return actual

def validate_runs(df):
    if len(df) != 4 or set(df["run_accession"]) != RUNS:
        raise ValueError("Expected exactly four distinct pilot runs")

def fastq_urls(raw):
    raw = raw.strip()
    u = urlsplit(raw if "://" in raw else "https://" + raw)
    if u.scheme not in {"ftp", "http", "https"} or not u.hostname or u.username or u.password or not u.path.endswith(".fastq.gz"):
        raise ValueError(f"Invalid FASTQ URL: {raw}")
    return [urlunsplit((scheme,u.netloc,u.path,u.query,"")) for scheme in ("https","http")]
