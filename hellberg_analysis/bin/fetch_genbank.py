#!/usr/bin/env python3
"""Download the GenBank flat files matching an Entrez nuccore query (esearch + efetch, history server).
usage: fetch_genbank.py --term '<query>' --out records.gb"""
import argparse, re, sys, time, urllib.parse, urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--term", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--batch", type=int, default=200)
a = ap.parse_args()


def get(url, data=None, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, data=data, timeout=300) as r:
                return r.read().decode()
        except Exception as e:  # network hiccup or NCBI throttling: back off and retry
            print(f"  retry {i + 1}/{tries}: {e}", file=sys.stderr)
            time.sleep(5 * (i + 1))
    raise SystemExit(f"failed: {url}")


q = urllib.parse.urlencode({"db": "nuccore", "term": a.term, "usehistory": "y", "retmax": 0})
x = get(f"{EUTILS}/esearch.fcgi?{q}")
count = int(re.search(r"<Count>(\d+)</Count>", x).group(1))
webenv = re.search(r"<WebEnv>(\S+?)</WebEnv>", x).group(1)
qkey = re.search(r"<QueryKey>(\d+)</QueryKey>", x).group(1)
print(f"{a.term}: {count} records", file=sys.stderr)
if count == 0:
    raise SystemExit("query matched no records")
n = 0
with open(a.out, "w") as fh:
    for start in range(0, count, a.batch):
        q = urllib.parse.urlencode({"db": "nuccore", "query_key": qkey, "WebEnv": webenv, "rettype": "gb",
                                    "retmode": "text", "retstart": start, "retmax": a.batch})
        txt = get(f"{EUTILS}/efetch.fcgi?{q}")
        n += txt.count("\n//")
        fh.write(txt)
        time.sleep(0.4)  # NCBI: at most 3 requests per second without an API key
if n != count:
    raise SystemExit(f"got {n} of {count} records")
print(f"wrote {n} records to {a.out}", file=sys.stderr)
