"""Manifest of raw reads for every public GCA library that holds in-scope
landscape cells (epithelium + fibroblasts; libraries_inscope.csv).

ArrayExpress studies (Elmentaite 2021: E-MTAB-8901/9536/9543; Holloway 2021:
E-MTAB-9489; Yu 2021: E-MTAB-10187; Dominguez 2022: E-MTAB-11536): submitted
FASTQs from the SDRF, MD5 and size from ENA's submitted_* fields. GEO studies
(Martin 2019, Wang 2020, He 2020): ENA runs by GSM sample alias; when ENA has
split _1/_2 FASTQs they are used, otherwise the run is dumped from SRA.
Dropped: Jaeger 2021 (41 cells), Li 2019 (2 cells); Kong 2023 and the two
unpublished sets have no public reads.

    -> /data/antxr2/realign/manifest.csv   (one row per file)
"""
import re
from pathlib import Path

import pandas as pd
import requests

R = Path("/data/antxr2/realign")
ENA = "https://www.ebi.ac.uk/ena/portal/api"
SDRF_STUDIES = {"Elmentaite2021": ["E-MTAB-8901", "E-MTAB-9536", "E-MTAB-9543"],
                "Holloway2021": ["E-MTAB-9489"], "Yu2021": ["E-MTAB-10187"], "Dominguez2022": ["E-MTAB-11536"]}
GEO_STUDIES = ["Martin2019", "Wang2020", "He2020GenomeBio"]
DROP = ["Jaeger2021", "Li2019"]


def ena(run, fields):
    r = requests.get(f"{ENA}/filereport", params=dict(accession=run, result="read_run", fields=fields), timeout=60)
    lines = r.text.strip().split("\n")
    return dict(zip(lines[0].split("\t"), lines[1].split("\t"))) if len(lines) > 1 else {}


def role(name):
    m = re.search(r"_(R1|R2|I1|I2)_\d+\.f", name) or re.search(r"_(R1|R2|I1|I2)\.f", name)
    return m.group(1) if m else None


def sdrf_rows(lib):
    out = []
    for study, accs in SDRF_STUDIES.items():
        sub = lib[lib.study == study]
        for acc in accs:
            d = pd.read_csv(R / "sdrf" / f"{acc}.sdrf.txt", sep="\t", dtype=str)
            txt = d.astype(str).agg("|".join, axis=1)
            for s in sub.sampleID:
                hit = d[txt.str.contains(s, regex=False)]
                uri_cols = [c for c in d.columns if c.startswith("Comment[FASTQ_URI]")]
                for _, h in hit.iterrows():
                    for c in uri_cols:
                        uri = h.get(c)
                        if not isinstance(uri, str) or not uri.strip():
                            continue
                        out.append(dict(study=study, sampleID=s, run=h.get("Comment[ENA_RUN]"), url=uri,
                                        file=uri.split("/")[-1], role=role(uri.split("/")[-1]), source=acc))
    m = pd.DataFrame(out).drop_duplicates("url")
    info = {}
    for run in m.run.unique():
        e = ena(run, "submitted_ftp,submitted_md5,submitted_bytes")
        for f, md5, b in zip(e.get("submitted_ftp", "").split(";"), e.get("submitted_md5", "").split(";"),
                             e.get("submitted_bytes", "").split(";")):
            info[f.split("/")[-1]] = (md5, int(b) if b else None)
    m["md5"] = m.file.map(lambda f: info.get(f, (None, None))[0])
    m["bytes"] = m.file.map(lambda f: info.get(f, (None, None))[1])
    # ArrayExpress-hosted FASTQs (ENA holds a BAM for those runs): size by HEAD, no MD5
    # (integrity is then checked with gzip -t after download)
    need = m.bytes.isna()
    m.loc[need, "bytes"] = [head_size(u) for u in m.url[need]]
    return m


def head_size(url):
    r = requests.head(url.replace("ftp://", "https://"), timeout=60, allow_redirects=True)
    return int(r.headers["Content-Length"]) if r.ok and "Content-Length" in r.headers else None


def geo_rows(lib):
    out = []
    for _, l in lib[lib.study.isin(GEO_STUDIES)].iterrows():
        r = requests.get(f"{ENA}/search", params=dict(result="read_run", query=f'sample_alias="{l.sampleID}"',
                         fields="run_accession,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes"), timeout=60)
        for line in r.text.strip().split("\n")[1:]:
            run, rc, bc, ftp, md5, nb = (line.split("\t") + [""] * 6)[:6]
            files = ftp.split(";") if ftp else []
            if len(files) == 2:   # split pair: role decided later from read length
                for f, m5, b in zip(files, md5.split(";"), nb.split(";")):
                    out.append(dict(study=l.study, sampleID=l.sampleID, run=run, url="https://" + f,
                                    file=f.split("/")[-1], role="_" + f.split("_")[-1].split(".")[0],
                                    md5=m5, bytes=int(b), source="ena_fastq"))
            else:                 # single file: barcode read missing on ENA, dump from SRA
                # bytes: ~0.45 byte per base for gzipped FASTQ (estimate; SRA gives bases only)
                out.append(dict(study=l.study, sampleID=l.sampleID, run=run, url=f"sra:{run}", file=run,
                                role="SRA", md5=None, bytes=int(int(bc) * 0.45) if bc else None, source="sra"))
    return pd.DataFrame(out)


if __name__ == "__main__":
    lib = pd.read_csv(R / "libraries_inscope.csv")
    lib = lib[~lib.study.isin(DROP)]
    m = pd.concat([sdrf_rows(lib), geo_rows(lib)], ignore_index=True)
    m["url"] = m.url.str.replace("^ftp://", "https://", regex=True)
    m = m.merge(lib[["sampleID", "assay", "cells"]], on="sampleID", how="left")
    m.to_csv(R / "manifest.csv", index=False)
    per = m[m.role.isin(["R1", "R2", "_1", "_2", "SRA"])].groupby(["study", "sampleID"]).agg(
        files=("file", "size"), gb=("bytes", lambda b: b.sum() / 1e9), cells=("cells", "first"))
    missing = sorted(set(lib.sampleID) - set(m.sampleID))
    print(per.groupby("study").agg(libs=("files", "size"), gb=("gb", "sum"), max_gb=("gb", "max"),
                                   cells=("cells", "sum")).round(1).to_string())
    print(f"total {per.gb.sum():.0f} GB over {len(per)} libraries; no reads found for {len(missing)}: {missing[:10]}")
    print("files without MD5:", int(m.md5.isna().sum()), "| roles:", m.role.value_counts(dropna=False).to_dict())
