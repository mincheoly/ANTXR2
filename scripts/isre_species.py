"""Story A4: is the human +72 ISRE what makes ANTXR2 IFN-inducible only in humans?

The motif (AGTTTCTTTTTCT; chr4:80,125,370-80,125,382, minus strand, GRCh38) sits
+72 bp from the TSS of ENST00000506286, an upstream alternative first exon of
ANTXR2 (Ensembl's canonical transcript starts 52 kb downstream). It lies at
the 3' end of an L1M1 element.

1. Ensembl EPO_EXTENDED multiple alignment of the human window: the aligned
   bases at the motif in every species with an aligned block.
2. Strict ISRE consensus (GAAANNGAAACT / AGTTTCNNTTTC) in +-1 kb of every
   annotated ANTXR2 TSS of the induction-tested species (annotation-dependent:
   a missing upstream exon hides a motif, as for rhesus).
Induction data: Shaw 2017 (type I IFN, fibroblasts, 10 species) and Hagai 2018
(IFN-beta, dermal fibroblasts; human, rhesus, mouse, rat).

    -> /data/antxr2/isre/{alignment.csv, promoter_scan.csv}
Network: Ensembl REST (public).
"""
import json
import re
import time
import urllib.request
from pathlib import Path

import pandas as pd

OUT = Path("/data/antxr2/isre")
OUT.mkdir(parents=True, exist_ok=True)
REST = "https://rest.ensembl.org"
WINDOW = "4:80125330..80125422:-1"
MOTIF = "AGTTTCTTTTTCT"
INDUCED = {   # log2 fold change of ANTXR2 under IFN; source
    "homo_sapiens": (1.13, "Shaw: up, FDR 5e-18; Hagai IFN-beta +0.53"),
    "macaca_mulatta": (-0.11, "Hagai IFN-beta: not induced"),
    "mus_musculus": (-0.19, "Hagai: not induced"), "rattus_norvegicus": (0.10, "Shaw / Hagai: not induced"),
    "bos_taurus": (-0.50, "Shaw: down"), "ovis_aries": (0.02, "Shaw: not induced"),
    "sus_scrofa": (0.11, "Shaw: not induced"), "equus_caballus": (-0.33, "Shaw: not induced"),
    "canis_lupus_familiaris": (0.04, "Shaw: not induced"), "pteropus_vampyrus": (-0.30, "Shaw: not induced"),
    "myotis_lucifugus": (-0.04, "Shaw: not induced"), "gallus_gallus": (0.02, "Shaw: not induced")}
ISRE = re.compile(r"(?=(GAAA..GAAACT|AGTTTC..TTTC))")


def get(path):
    for i in range(4):
        try:
            req = urllib.request.Request(REST + path, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode()
        except Exception as e:   # noqa: BLE001
            err = e
            time.sleep(2 * (i + 1))
    raise err


def alignment():
    d = json.loads(get(f"/alignment/region/homo_sapiens/{WINDOW}?method=EPO_EXTENDED;species_set_group=mammals"))
    rows = []
    for blk in d:
        al = [a for a in blk["alignments"] if "Ancestor" not in a["seq_region"]]
        hum = next(a["seq"] for a in al if a["species"] == "homo_sapiens")
        i = hum.replace("-", "@").find(MOTIF)        # alignment columns of the human motif
        cols = []
        k = 0
        for j, ch in enumerate(hum):
            if ch != "-":
                if i <= k < i + len(MOTIF):
                    cols.append(j)
                k += 1
        for a in al:
            seg = "".join(a["seq"][j] for j in cols)
            rows.append(dict(species=a["species"], region=f"{a['seq_region']}:{a['start']}-{a['end']}",
                             motif_columns=seg, identical=seg == MOTIF,
                             mismatches=sum(x != y for x, y in zip(seg, MOTIF))))
    return pd.DataFrame(rows)


def scan():
    hom = json.loads(get("/homology/id/human/ENSG00000163297?type=orthologues;format=condensed"))
    ids = {h["species"]: h["id"] for h in hom["data"][0]["homologies"]}
    ids["homo_sapiens"] = "ENSG00000163297"
    rows = []
    for sp in INDUCED:
        gid = ids.get(sp)
        if gid is None:
            rows.append(dict(species=sp, note="no Ensembl ortholog"))
            continue
        try:
            d = json.loads(get(f"/lookup/id/{gid}?expand=1"))
        except Exception as e:   # noqa: BLE001
            rows.append(dict(species=sp, gene=gid, note=f"lookup failed: {e}"))
            continue
        st = d["strand"]
        tss = sorted({t["start"] if st == 1 else t["end"] for t in d.get("Transcript", [])})
        hits = set()
        for t in tss:
            s = get(f"/sequence/region/{sp}/{d['seq_region_name']}:{t - 1000}..{t + 1000}:{st}?content-type=text/plain")
            s = s.strip().upper()
            for m in ISRE.finditer(s):
                hits.add((d["seq_region_name"], t + (m.start() - 1000) * st, m.group(1)))
        rows.append(dict(species=sp, gene=gid, assembly=d.get("assembly_name"), n_tss=len(tss), n_isre=len(hits),
                         isre=";".join(f"{c}:{p} {q}" for c, p, q in sorted(hits))))
    return pd.DataFrame(rows)


def main():
    a = alignment()
    a["ifn_lfc"] = a.species.map(lambda s: INDUCED.get(s, (None, ""))[0])
    a.to_csv(OUT / "alignment.csv", index=False)
    print(a.to_string(index=False))
    s = scan()
    s["ifn_lfc"] = s.species.map(lambda x: INDUCED[x][0])
    s["induction"] = s.species.map(lambda x: INDUCED[x][1])
    s.to_csv(OUT / "promoter_scan.csv", index=False)
    print(s.drop(columns=[c for c in ("isre",) if c in s]).to_string(index=False))


if __name__ == "__main__":
    main()
