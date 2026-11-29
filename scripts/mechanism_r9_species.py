"""Does the +56 kb STAT element (r9, chr4:80,017,397-805) also explain the
species pattern? (human-only IFN induction of ANTXR2 in fibroblasts: Shaw 2017,
Hagai 2018). Ensembl EPO_EXTENDED mammalian alignment of the element +-200 bp:

1. Per species: identity to human over the ChIP-bound core, and counts of
   STAT-type motifs in its own (ungapped) sequence -- GAS (TTCNNNGAA), ISRE
   (GAAANNGAAA / TTTCNNTTTC core) consensus and JASPAR STAT1 / STAT1::STAT2 /
   STAT2 PWM hits (relative score >= 0.85).
2. Per human STAT1 / STAT1::STAT2 / STAT2 PWM site in the core: the aligned
   bases in each species and whether that species keeps a hit there.
Species with induction data (log2 fold under type I IFN) are flagged.

    -> /data/antxr2/mechanism/{r9_species.csv, r9_sites.csv}
"""
import json
import re
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

import mechanism_enhancers as ME

D = Path("/data/antxr2/mechanism")
A, B = 80017197, 80018005               # alignment window (+-200 bp around the ChIP region)
CORE = (80017397, 80017805)
INDUCED = {"homo_sapiens": 1.13, "macaca_mulatta": -0.11, "mus_musculus": -0.19, "rattus_norvegicus": 0.10,
           "bos_taurus": -0.50, "ovis_aries": 0.02, "sus_scrofa": 0.11, "equus_caballus": -0.33,
           "canis_lupus_familiaris": 0.04, "myotis_lucifugus": -0.04}
GAS = re.compile(r"(?=(TTC...GAA))")
ISRE = re.compile(r"(?=(GAAA..GAAA|TTTC..TTTC))")
KEEP = ["STAT1", "STAT1::STAT2", "STAT2"]


def main():
    url = (f"https://rest.ensembl.org/alignment/region/homo_sapiens/4:{A}..{B}:1?method=EPO_EXTENDED;"
           "species_set_group=mammals;content-type=application/json")
    blocks = json.loads(urllib.request.urlopen(url, timeout=120).read())
    al = [a for blk in blocks for a in blk["alignments"] if "Ancestor" not in a["seq_region"]]
    hum = next(a for a in al if a["species"] == "homo_sapiens")
    # alignment column -> human genomic coordinate (+ strand)
    pos, cols = hum["start"], {}
    for j, ch in enumerate(hum["seq"]):
        if ch != "-":
            cols[pos] = j
            pos += 1
    c0, c1 = cols[CORE[0]], cols[CORE[1]]
    pw = {k: v for k, v in ME.jaspar().items() if k.split(None, 1)[1].upper() in KEEP}
    hs = hum["seq"].upper()
    rows, site_rows = [], []
    # human PWM sites in the core
    hsites = [h for h in ME.scan(hs.replace("-", ""), pw)]
    hsites = [dict(h, g=hum["start"] + h["pos"]) for h in hsites if CORE[0] <= hum["start"] + h["pos"] <= CORE[1]]
    for a in al:
        s = a["seq"].upper()
        core = s[c0:c1 + 1]
        hc = hs[c0:c1 + 1]
        both = [(x, y) for x, y in zip(core, hc) if x != "-" and y != "-"]
        ident = np.mean([x == y for x, y in both]) if both else np.nan
        ung = core.replace("-", "")
        sp_hits = ME.scan(ung, pw)
        rows.append(dict(species=a["species"], ifn_lfc=INDUCED.get(a["species"]), core_aligned_bp=len(ung),
                         identity_to_human=ident, gas=len(GAS.findall(ung)), isre=len(ISRE.findall(ung)),
                         stat_pwm_hits=len(sp_hits)))
        for h in hsites:
            j = cols[h["g"]]
            w = len(pw[h["motif"]][0][0])
            seg = s[j:j + w]
            seg_ung = seg.replace("-", "")
            kept = any(x["motif"] == h["motif"] for x in ME.scan(s[max(j - 3, 0):j + w + 3].replace("-", ""), pw))
            site_rows.append(dict(species=a["species"], ifn_lfc=INDUCED.get(a["species"]), site=h["g"],
                                  motif=h["motif"].split(None, 1)[1], human=hs[j:j + w], aligned=seg,
                                  kept=kept if len(seg_ung) >= w - 2 else False))
    t = pd.DataFrame(rows).sort_values("identity_to_human", ascending=False)
    t.to_csv(D / "r9_species.csv", index=False)
    sites = pd.DataFrame(site_rows)
    sites.to_csv(D / "r9_sites.csv", index=False)
    pd.set_option("display.width", 220)
    pd.set_option("display.max_rows", 200)
    print(t[t.ifn_lfc.notna() | t.species.str.contains("pan_|gorilla|pongo")].round(3).to_string(index=False))
    tested = sites[sites.ifn_lfc.notna()]
    print(tested.pivot_table(index=["site", "motif", "human"], columns="species", values="kept", aggfunc="first")
          .to_string())
    print(f"human STAT PWM sites in the core: {sites.drop_duplicates(['site', 'motif']).shape[0]}; "
          f"species aligned: {len(al)}")


if __name__ == "__main__":
    main()
