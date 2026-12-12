"""Step 13: resolve every cited DOI on CrossRef and look up its PubMed ID (NCBI E-utilities).
Writes results/references_verified.json. Needs a network connection. No personal details are sent."""
import json, time, urllib.parse, urllib.request
from pathlib import Path
R = Path(__file__).resolve().parent.parent / "results"
DOIS = ["10.1136/bmj.d549", "10.1111/j.1467-985X.2008.00552.x", "10.1136/bmjopen-2015-010247", "10.1016/j.jclinepi.2011.09.012",
        "10.1111/eci.13524", "10.1002/jrsm.1543", "10.1111/jep.70172", "10.1111/jep.70443", "10.1002/sim.7140",
        "10.1177/0962280218773520", "10.1017/rsm.2025.10055", "10.1186/1471-2288-14-25", "10.1002/sim.791", "10.1002/sim.1262",
        "10.1002/sim.2514", "10.18637/jss.v036.i03", "10.1136/ebmed-2017-110713", "10.1016/S0140-6736(07)61602-X", "10.1007/978-3-031-06649-8"]
def get(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "reference-check/1.0"}), timeout=60) as f:
                return json.load(f)
        except Exception:
            if attempt == 3: raise
            time.sleep(3 * (attempt + 1))
out = {}
for d in DOIS:
    m = get("https://api.crossref.org/works/" + urllib.parse.quote(d))["message"]
    time.sleep(0.5)
    e = get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&term=" + urllib.parse.quote(f'"{d}"[AID]'))
    ids = e["esearchresult"].get("idlist", [])
    issued = (m.get("published-print") or m.get("issued"))["date-parts"][0][0]
    out[d] = dict(title=(m.get("title") or [""])[0], journal=(m.get("container-title") or [""])[0], year=issued,
                  volume=m.get("volume"), issue=m.get("issue"), pages=m.get("page") or m.get("article-number"),
                  authors=[a.get("family", a.get("name", "")) for a in m.get("author", [])], type=m.get("type"),
                  pmid=ids[0] if len(ids) == 1 else None)
    time.sleep(0.5)
    print(d, "|", out[d]["authors"][:3], out[d]["year"], out[d]["journal"], out[d]["volume"], out[d]["pages"], "| PMID", out[d]["pmid"], "|", out[d]["title"][:70])
json.dump(out, open(R / "references_verified.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
