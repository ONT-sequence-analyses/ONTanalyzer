#!/usr/bin/env python3
"""A tiny local stand-in for NCBI E-utilities (taxonomy + nuccore) to test lib/genomise_tools.py ncbi-fetch.
   usage: mock_eutils.py PORT      (prints 'ready' when listening)
   taxonomy:  'Mockus plantus' = taxid 111 (species) < genus Mockus 110 < family 100 < phylum 50 < root 1
   nuccore:   mitochondria of txid 111: NC_M1.1, NC_M2.1 (sequence length 5000)
              plastids: none for 111, one for the genus 110: NC_C1.1 (8000)
   txid 999 has nothing at any rank."""
import random, sys, urllib.parse
from http.server import BaseHTTPRequestHandler, HTTPServer

LIN = {"111": ("Mockus plantus", "species", [("1", "root", "no rank"), ("50", "Mockphyta", "phylum"), ("100", "Mockaceae", "family"), ("110", "Mockus", "genus")]),
       "110": ("Mockus", "genus", [("1", "root", "no rank"), ("50", "Mockphyta", "phylum"), ("100", "Mockaceae", "family")]),
       "999": ("Nothingus", "species", [("1", "root", "no rank"), ("50", "Emptyphyta", "phylum")])}
NAMES = {v[0]: k for k, v in LIN.items()}
MITO = {"111": ["1001", "1002"]}
CHLO = {"110": ["2001"]}
REC = {"1001": ("NC_M1.1", "Mockus plantus mitochondrion, complete genome", 5000), "1002": ("NC_M2.1", "Mockus plantus isolate B mitochondrion, complete genome", 5000),
       "2001": ("NC_C1.1", "Mockus sp. chloroplast, complete genome", 8000)}

class H(BaseHTTPRequestHandler):
    def log_message(self, *a): pass
    def do_GET(self):
        u = urllib.parse.urlparse(self.path); q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        tool = u.path.rsplit("/", 1)[-1].replace(".fcgi", ""); db = q.get("db"); body = ""
        if tool == "esearch" and db == "taxonomy":
            tid = NAMES.get(q.get("term", ""))
            body = "<eSearchResult><IdList>" + (f"<Id>{tid}</Id>" if tid else "") + "</IdList></eSearchResult>"
        elif tool == "efetch" and db == "taxonomy":
            nm, rk, lin = LIN[q["id"]]
            body = f"<TaxaSet><Taxon><TaxId>{q['id']}</TaxId><ScientificName>{nm}</ScientificName><Rank>{rk}</Rank><LineageEx>" + "".join(
                f"<Taxon><TaxId>{a}</TaxId><ScientificName>{b}</ScientificName><Rank>{c}</Rank></Taxon>" for a, b, c in lin) + "</LineageEx></Taxon></TaxaSet>"
        elif tool == "esearch" and db == "nuccore":
            term = q.get("term", ""); import re
            tid = re.search(r"txid(\d+)", term).group(1)
            ids = (MITO if "mitochondrion[Title]" in term else CHLO).get(tid, [])[: int(q.get("retmax", 20))]
            body = "<eSearchResult><IdList>" + "".join(f"<Id>{i}</Id>" for i in ids) + "</IdList></eSearchResult>"
        elif tool == "efetch" and db == "nuccore":
            out = []
            for i in q["id"].split(","):
                acc, title, n = REC[i]; rnd = random.Random(acc)
                out.append(f">{acc} {title}\n" + "".join(rnd.choice("ACGT") for _ in range(n)))
            body = "\n".join(out) + "\n"
        data = body.encode(); self.send_response(200); self.send_header("Content-Length", str(len(data))); self.end_headers(); self.wfile.write(data)

if __name__ == "__main__":
    srv = HTTPServer(("127.0.0.1", int(sys.argv[1])), H); print("ready", flush=True); srv.serve_forever()
