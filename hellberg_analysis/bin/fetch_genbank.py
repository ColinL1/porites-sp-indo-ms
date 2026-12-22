#!/usr/bin/env python3
"""GenBank flat files of all records that match an Entrez nuccore query."""
import argparse
import re
import sys
import time
import urllib.parse
import urllib.request

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TRIES = 5
PAUSE = 0.4   # seconds; NCBI allows 3 requests per second without an API key

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--term", required=True, help="Entrez query")
parser.add_argument("--out", required=True, help="output file")
parser.add_argument("--batch", type=int, default=200, help="records per request")
args = parser.parse_args()


def request(tool, **query):
    """Response of an E-utility; a failed request is repeated after a pause."""
    url = f"{EUTILS}/{tool}.fcgi?{urllib.parse.urlencode(query)}"
    for attempt in range(1, TRIES + 1):
        try:
            with urllib.request.urlopen(url, timeout=300) as response:
                return response.read().decode()
        except Exception as error:
            print(f"  retry {attempt}/{TRIES}: {error}", file=sys.stderr)
            time.sleep(5 * attempt)
    raise SystemExit(f"failed: {url}")


# ---- search, results kept on the NCBI history server

search = request("esearch", db="nuccore", term=args.term, usehistory="y", retmax=0)
n_records = int(re.search(r"<Count>(\d+)</Count>", search).group(1))
web_env = re.search(r"<WebEnv>(\S+?)</WebEnv>", search).group(1)
query_key = re.search(r"<QueryKey>(\d+)</QueryKey>", search).group(1)
print(f"{args.term}: {n_records} records", file=sys.stderr)
if n_records == 0:
    raise SystemExit("query matched no records")

# ---- download in batches

n_written = 0
with open(args.out, "w") as out:
    for start in range(0, n_records, args.batch):
        records = request("efetch", db="nuccore", query_key=query_key, WebEnv=web_env, rettype="gb",
                          retmode="text", retstart=start, retmax=args.batch)
        n_written += records.count("\n//")
        out.write(records)
        time.sleep(PAUSE)
if n_written != n_records:
    raise SystemExit(f"got {n_written} of {n_records} records")
print(f"wrote {n_written} records to {args.out}", file=sys.stderr)
