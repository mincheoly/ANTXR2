"""Re-align every public GCA library behind the in-scope landscape cells with
STARsolo, keeping exon-only (Gene) and intron-inclusive (GeneFull_Ex50pAS,
GeneFull) counts for the GCA-annotated epithelial + fibroblast cells.

Per library (manifest.csv from gca_realign_manifest.py):
  1. stream each FASTQ pair through an ordered parallel range download (MD5
     checked on the fly when ENA gives one; gzip integrity otherwise), or dump
     SRA runs with fasterq-dump;
  2. keep only reads whose 16-bp barcode is within one mismatch of an annotated
     small-intestine epithelial / fibroblast cell of that library. Counts of the
     kept cells are unchanged (UMI collapsing and gene assignment are per cell);
     this is what makes 3.8 TB / ~38 G reads fit the disk and the week;
  3. STARsolo (Cell Ranger-matching settings, gca_realign.sh recipe) with the
     chemistry's whitelist / UMI length; strand chosen once per (study, assay)
     by a 2M-read test;
  4. save the annotated cells' three count matrices to libs/<sampleID>.npz and
     delete the filtered reads and STAR output.

Concurrency (rewritten 2026-11-23 after the serial version wedged):
  WORKERS libraries run at once, each a separate PROCESS doing download ->
  filter -> STAR -> save. The barcode filter is a pure-Python per-read loop
  (~90k pairs/s), so one worker left 15 of 16 cores idle and ran at ~17 GB/h --
  and threads do not help, the GIL pinned 6 of them to 0.8 of a core (measured).
  STAR is the memory hog (~20 GB peak), so a multiprocessing semaphore caps
  concurrent alignments at STAR_SLOTS. Cross-process state (log, status CSV,
  strand decisions) is shared through flock-ed files, so the strand test also
  survives a restart instead of being redone.
Two hang fixes, both seen in the first run:
  * OrderedStream always closes its pipe write-end. Previously an exception
    before the fdopen (e.g. a failed HEAD request) left it open, so zcat waited
    for EOF forever and the whole queue deadlocked behind it.
  * a per-lane watchdog aborts the lane if the filter sees no new reads for
    STALL_MIN minutes, so a hung connection fails that library instead of the run.
Re-running the script resumes: libraries with an npz are skipped, failures retried.

    python gca_realign_queue.py [--only SAMPLE ...] [--limit N] [--max-gb G]
                                [--workers N] [--star-slots N]
    (REALIGN_WORK=<dir> moves the temporary reads + STAR output to a scratch volume)
    -> /data/antxr2/realign/{libs/*.npz, queue_status.csv, queue.log}
"""
import argparse
import fcntl
import gzip
import hashlib
import io
import json
import multiprocessing as mp
import os
import re
import subprocess
import sys
import threading
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

R = Path("/data/antxr2/realign")
WORK = Path(os.environ.get("REALIGN_WORK", R / "work"))  # put on a scratch volume for big libraries
LIBS = R / "libs"
STAR = R / "tools/STAR_2.7.11b/Linux_x86_64_static/STAR"
SRA = R / "tools/sratoolkit.3.1.1-ubuntu64/bin"
# AWS Open Data mirror of SRA. Added 2026-11-25: EBI's FASTQ served ~17 MB/s across
# 16 connections and corrupted ~1 transfer in 4 (every MD5 mismatch was confirmed by
# zcat rejecting the stream, and the corrupt file differed between attempts of the
# same run), so large libraries burned 8 h and died. The mirror serves 65 MB/s on a
# SINGLE connection, holds ~60% of the bytes (.sra vs gzipped FASTQ) and carries
# internal checksums that vdb-validate verifies.
ODP_URL = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
IDX = R / "ref/star_2.7.11b_sa2"
GCA = Path("/data/antxr2/raw/gut_cell_atlas/extended_plus.h5ad")
CHEM = {  # assay -> whitelist, UMI length
    "10x 3' v2": ("737K-august-2016.txt", 10), "10x 3' v3": ("3M-february-2018.txt", 12),
    "10x 5' v1": ("737K-august-2016.txt", 10), "10x 5' v2": ("737K-august-2016.txt", 10),
    "10x 5' transcription profiling": ("737K-august-2016.txt", 10)}
FEATURES = ["Gene", "GeneFull_Ex50pAS", "GeneFull"]
CHUNK = 32 << 20
CONN = 6             # parallel connections per stream, capped globally by NET_SLOTS
NET_SLOTS = 16       # in-flight range requests across ALL workers: EBI refuses past ~24,
                     # and 6 workers x 2 streams x CONN would ask for far more
THREADS = 5          # STAR threads per alignment (2 slots + 6 filters ~ 16 cores)
DUMP_THREADS = 4     # fasterq-dump threads per library on the ODP path
STALL_MIN = 20       # abort a lane after this long with no new reads
FREE_GB = 80         # keep this much free on the work volume before starting a library
LOG = R / "queue.log"
BCDIR = R / "barcodes"       # one file per library, so a worker loads only its own
STRAND_P = R / "strand.json"  # survives restarts; guarded by STRAND_P.lock
for d in (WORK, LIBS):
    d.mkdir(parents=True, exist_ok=True)

star_sem = None      # multiprocessing.Semaphore, inherited by the worker processes
net_sem = None       # ditto, total in-flight HTTP range requests
MAN = None           # manifest, inherited through fork
USE_ODP = False      # --odp: fetch .sra from the AWS mirror instead of EBI FASTQ
ODP_OK = frozenset()  # sampleIDs whose .sra actually carries the cell barcode; see load_coverage


class flocked:
    """Open `path` for append and hold an exclusive flock on it (cross-process)."""

    def __init__(self, path):
        self.path = Path(path)

    def __enter__(self):
        self.f = open(self.path, "a+")
        fcntl.flock(self.f, fcntl.LOCK_EX)
        return self.f

    def __exit__(self, *exc):
        fcntl.flock(self.f, fcntl.LOCK_UN)
        self.f.close()


def log(msg):
    line = f"{time.strftime('%m-%d %H:%M:%S')} {msg}"
    print(line, flush=True)
    with flocked(LOG) as f:
        f.write(line + "\n")


# ---------------------------------------------------------------- download
class OrderedStream(threading.Thread):
    """Fetch a URL with parallel range requests and write it in order to fd."""

    def __init__(self, url, fd, md5=None):
        super().__init__(daemon=True)
        self.url, self.fd, self.md5, self.error = url, fd, md5, None

    def fetch(self, start, end):
        last = None
        for attempt in range(12):
            try:
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={start}-{end}"})
                with net_sem:          # global cap: EBI refuses connections past ~24
                    with urllib.request.urlopen(req, timeout=300) as r:
                        cr = r.headers.get("Content-Range", "")
                        if r.status != 206 or not cr.startswith(f"bytes {start}-{end}/"):
                            raise IOError(f"bad range {r.status} {cr}")
                        data = r.read()
                if len(data) != end - start + 1:
                    raise IOError("short read")
                return data
            except Exception as e:  # noqa: BLE001
                last = e
                time.sleep(min(2 ** attempt, 180))
        raise RuntimeError(f"range {start}-{end} failed ({last}): {self.url}")

    def run(self):
        h = hashlib.md5()
        out = None
        try:
            with net_sem:
                size = int(urllib.request.urlopen(urllib.request.Request(self.url, method="HEAD"), timeout=120)
                           .headers["Content-Length"])
            out = os.fdopen(self.fd, "wb", buffering=0)
            with ThreadPoolExecutor(CONN) as ex:
                pending = {}
                nxt = 0
                starts = list(range(0, size, CHUNK))
                for i, s in enumerate(starts):
                    pending[i] = ex.submit(self.fetch, s, min(s + CHUNK, size) - 1)
                    while len(pending) >= 3 * CONN or (i == len(starts) - 1 and pending):
                        data = pending.pop(nxt).result()
                        h.update(data)
                        out.write(data)
                        nxt += 1
            if self.md5 and h.hexdigest() != self.md5:
                raise IOError(f"MD5 mismatch {self.url}")
        except Exception as e:  # noqa: BLE001 - surfaced to the consumer
            self.error = e
        finally:
            # ALWAYS close the write end: an exception before fdopen used to leave it
            # open, and the zcat reading the pipe then waited for EOF forever.
            try:
                out.close() if out is not None else os.close(self.fd)
            except OSError:
                pass


def open_stream(url, md5):
    rfd, wfd = os.pipe()
    t = OrderedStream(url, wfd, md5)
    t.start()
    z = subprocess.Popen(["zcat"], stdin=rfd, stdout=subprocess.PIPE, bufsize=1 << 20)
    os.close(rfd)
    return t, z


def fetch_odp(run, dest):
    """Download one run's .sra from the AWS mirror and verify it.

    No published MD5 exists for the mirror's objects, so integrity rests on the
    .sra internal checksums (vdb-validate). That is what the EBI path lacked: a
    corrupt transfer there was only caught after the whole file had been pulled.
    curl resumes a partial file, so a dropped connection costs the remainder only.
    """
    url = ODP_URL.format(run=run)
    dest.parent.mkdir(parents=True, exist_ok=True)
    want = None
    with net_sem:
        try:
            want = int(urllib.request.urlopen(
                urllib.request.Request(url, method="HEAD"), timeout=120).headers["Content-Length"])
        except Exception as e:  # noqa: BLE001 - size check is advisory
            log(f"{run}: HEAD failed ({e}), continuing without a size check")
    for attempt in range(4):
        with net_sem:
            subprocess.run(["curl", "-sS", "--fail", "-L", "-C", "-", "--retry", "10",
                            "--retry-delay", "15", "--retry-connrefused", "-A", "curl",
                            "-o", str(dest), url], check=False)
        have = dest.stat().st_size if dest.exists() else 0
        if want and have != want:
            log(f"{run}: got {have} of {want} bytes, resuming (attempt {attempt + 1})")
            continue
        v = subprocess.run([str(SRA / "vdb-validate"), str(dest)], capture_output=True, text=True)
        if v.returncode == 0:
            return dest
        log(f"{run}: vdb-validate failed (attempt {attempt + 1}): {v.stderr.strip()[:200]}")
        dest.unlink(missing_ok=True)   # a corrupt archive must not be resumed
    raise RuntimeError(f"{run}: could not fetch a valid .sra from {url}")


def dump_stream(sra, threads=4):   # threads: accepted for symmetry, fastq-dump is serial
    """fastq-dump -> stdout, all reads of a spot consecutive.

    Writing the dump to disk first is not an option: fasterq-dump --split-files
    turned a 5.9 GB .sra into 88 GB of FASTQ plus 20 GB of temp (measured), because
    an 8 bp index read costs ~100 bytes of defline per record. The largest .sra here
    is ~62 GB, so the dumped form would not fit the volume.

    It is fastq-dump, not fasterq-dump, despite being the older and serial tool:
    fasterq-dump -Z does NOT stream. It builds its temp files first and emitted
    nothing for 90 s on this library, so it needs the same disk as the file-based
    dump. fastq-dump writes records as it reads them, so peak disk is the .sra plus
    the filtered output. --defline-seq '@$si' keeps the pipe small, and the spot id
    is what filter_spots groups on.
    """
    return subprocess.Popen(
        [str(SRA / "fastq-dump"), "-Z", "--split-spot", "--defline-seq", "@$si",
         "--defline-qual", "+", str(sra)],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, bufsize=1 << 22)


def probe_spot(sra):
    """Read lengths of the first spot's reads, in order. -> [len, ...]"""
    p = dump_stream(sra, threads=1)
    lens, first = [], None
    try:
        while True:
            h = p.stdout.readline()
            if not h:
                break
            seq = p.stdout.readline()
            p.stdout.readline(), p.stdout.readline()
            if first is None:
                first = h
            elif h != first:
                break
            lens.append(len(seq.strip()))
    finally:
        p.kill()
        p.wait()
    if not lens:
        raise RuntimeError(f"{sra}: no reads")
    return lens


def filter_spots(stream, nread, ibc, icd, allowed, out1, out2, prog=None):
    """Like filter_pair, but over one interleaved stream of `nread` reads per spot."""
    n = k = 0
    while True:
        recs = []
        for _ in range(nread):
            h = stream.readline()
            if not h:
                break
            recs.append((h, stream.readline(), stream.readline(), stream.readline()))
        if len(recs) < nread:
            if recs:
                raise RuntimeError(f"truncated spot: {len(recs)} of {nread} reads")
            return n, k
        if len({r[0] for r in recs}) != 1:
            # the spot boundary moved: fail loudly rather than emit shifted pairs
            raise RuntimeError(f"spot boundary mismatch at read {n}")
        n += 1
        if recs[ibc][1][:16].decode() in allowed:
            out1.write(b"".join(recs[ibc]))
            out2.write(b"".join(recs[icd]))
            k += 1
        if prog is not None and not n & 0xFFFFF:
            prog[0] = n


def pick_reads(lens):
    """{path: read length} -> (barcode read, cDNA read).

    Three layouts occur in this manifest, so the rule is explicit rather than a
    single length test: (a) 8/28/91 and 8/26/98 -- the 26/28 bp read is barcode+UMI;
    (b) 8/151/151 (FCA_gut 5' v2) and (c) 150/150 (Wang2020) -- no short barcode
    read, and the cell barcode is the first 16 bp of the lower-numbered biological
    read, exactly as the EBI path treats R1. Index reads (< 20 bp) are dropped.
    """
    bio = {p: L for p, L in lens.items() if L >= 20}
    if not bio:
        raise RuntimeError(f"no biological read among {lens}")
    short = [p for p, L in bio.items() if L in (26, 28)]
    if len(short) == 1:
        bc = short[0]
        rest = {p: L for p, L in bio.items() if p != bc}
        if not rest:
            raise RuntimeError(f"barcode read but no cDNA read among {lens}")
        return bc, max(rest, key=rest.get)
    if len(bio) == 2:
        a, b = sorted(bio)          # _1 before _2: barcode read first
        return a, b
    raise RuntimeError(f"cannot identify barcode read among {lens}")


# ---------------------------------------------------------------- barcodes
def library_barcodes():
    """sampleID -> set of 16-bp barcodes of annotated SI epithelial/fibroblast cells."""
    with h5py.File(GCA, "r") as f:
        g = f["obs"]

        def col(k):
            c = g[k]
            cats = np.array([x.decode() for x in c["categories"][:]])
            return cats[c["codes"][:]]
        keep = (col("organ_groups") == "Small_intestine") & (
            (col("level_1_annot") == "Epithelial") | (col("level_2_annot") == "Fibroblast"))
        sid = col("sampleID")[keep]
        idx = np.array([x.decode() for x in g[g.attrs["_index"]][:]])[keep]
    bc = pd.Series([i.split("-")[0] for i in idx])
    return bc.groupby(sid).agg(set).to_dict()


def write_barcode_files():
    """One file of barcodes per library, so each worker process loads only its own."""
    BCDIR.mkdir(parents=True, exist_ok=True)
    have = {p.stem for p in BCDIR.glob("*.txt")}
    bcs = library_barcodes()
    for lib, s in bcs.items():
        if lib not in have:
            (BCDIR / f"{lib}.txt").write_text("\n".join(sorted(s)))
    return set(bcs)


def load_barcodes(lib):
    return set((BCDIR / f"{lib}.txt").read_text().split())


def one_mismatch(barcodes):
    out = set()
    for b in barcodes:
        out.add(b)
        for i in range(len(b)):
            for c in "ACGTN":
                if c != b[i]:
                    out.add(b[:i] + c + b[i + 1:])
    return out


# ---------------------------------------------------------------- filtering
def filter_pair(r1_lines, r2_lines, allowed, out1, out2, prog=None):
    n = k = 0
    while True:
        a = [r1_lines.readline() for _ in range(4)]
        if not a[0]:
            break
        b = [r2_lines.readline() for _ in range(4)]
        n += 1
        if a[1][:16].decode() in allowed:
            out1.write(b"".join(a))
            out2.write(b"".join(b))
            k += 1
        if prog is not None and not n & 0xFFFFF:
            prog[0] = n
    return n, k


def gz_writer(path):
    return gzip.open(path, "wb", compresslevel=1)


def stall_watchdog(tag, prog, procs, stop):
    """Kill the readers if the filter sees no new reads for STALL_MIN minutes."""
    last, since = 0, time.time()
    while not stop.wait(60):
        if prog[0] != last:
            last, since = prog[0], time.time()
        elif time.time() - since > STALL_MIN * 60:
            log(f"{tag}: no reads for {STALL_MIN} min, aborting lane")
            for p in procs:
                try:
                    p.kill()
                except Exception:  # noqa: BLE001
                    pass
            return


def load_coverage():
    """sampleIDs whose .sra carries the cell barcode, from aws_coverage.csv.

    Added 2026-11-25. --odp alone is not enough: 66 of 102 runs in this manifest were
    submitted to ENA as CellRanger BAMs, and bam-load discards the CB/UB tags, so the
    .sra holds a single 96-98 bp biological read and no barcode at all (verified with
    vdb-dump: one BIOLOGICAL read per spot, SPOT_GROUP is only the 8 bp sample index).
    Those libraries have to come from EBI FASTQ, which does serve a 26 bp R1. A library
    counts as covered only if every one of its runs is. Missing from the table => not
    covered, so a library we never surveyed takes the proven EBI path rather than
    burning a 20 GB download to fail on the probe.
    """
    path = R / "aws_coverage.csv"
    if not path.exists():
        log(f"no {path.name}: --odp would be unsafe, every library takes the EBI path")
        return frozenset()
    cov = pd.read_csv(path)
    ok = cov.groupby("sampleID").covered.all()
    return frozenset(ok[ok].index)


def fetch_and_filter(lib, files, allowed, outdir):
    """files: rows of the manifest for this library. Returns (r2_paths, r1_paths, n, kept)."""
    outdir.mkdir(parents=True, exist_ok=True)
    r1s, r2s, ntot, ktot = [], [], 0, 0
    src = files.source.iloc[0]
    if src == "sra" or (USE_ODP and lib in ODP_OK):
        # one run at a time: fetch, then STREAM the dump through the filter. Peak disk
        # is the .sra plus the filtered output; see dump_stream for why the dump is
        # never written out.
        for i, run in enumerate(files.run.unique()):
            d = outdir / f"sra_{run}"
            d.mkdir(parents=True, exist_ok=True)
            arg = str(fetch_odp(run, d / f"{run}.sra")) if USE_ODP else run
            lens = probe_spot(arg)
            ibc, icd = pick_reads(dict(enumerate(lens)))
            o1, o2 = outdir / f"L{i}_R1.fastq.gz", outdir / f"L{i}_R2.fastq.gz"
            p = dump_stream(arg, DUMP_THREADS)
            prog, stop = [0], threading.Event()
            threading.Thread(target=stall_watchdog, args=(f"{lib} run {run}", prog, (p,), stop),
                             daemon=True).start()
            try:
                with gz_writer(o1) as w1, gz_writer(o2) as w2:
                    n, k = filter_spots(io.BufferedReader(p.stdout, 1 << 22), len(lens),
                                        ibc, icd, allowed, w1, w2, prog)
            finally:
                stop.set()
            p.wait()
            if p.returncode:
                raise RuntimeError(f"{run}: fasterq-dump exit {p.returncode}")
            subprocess.run(["rm", "-rf", str(d)], check=True)
            r1s.append(o1); r2s.append(o2); ntot += n; ktot += k
        return r2s, r1s, ntot, ktot
    roles = {"R1": "R1", "_1": "R1", "R2": "R2", "_2": "R2"}
    f = files[files.role.isin(roles)].assign(r=lambda d: d.role.map(roles))
    f["lane"] = f.file.str.replace(r"_(R1|R2)_", "_RX_", regex=True).str.replace(r"_(1|2)\.fastq", "_X.fastq",
                                                                                  regex=True)
    for i, (lane, g) in enumerate(f.groupby("lane")):
        g = g.set_index("r")
        if not {"R1", "R2"} <= set(g.index):
            raise RuntimeError(f"{lib}: lane {lane} lacks R1/R2")
        md5 = lambda r: g.md5[r] if isinstance(g.md5[r], str) else None  # noqa: E731
        t1, z1 = open_stream(g.url["R1"], md5("R1"))
        t2, z2 = open_stream(g.url["R2"], md5("R2"))
        o1, o2 = outdir / f"L{i}_R1.fastq.gz", outdir / f"L{i}_R2.fastq.gz"
        prog, stop = [0], threading.Event()
        threading.Thread(target=stall_watchdog, args=(f"{lib} lane {lane}", prog, (z1, z2), stop),
                         daemon=True).start()
        try:
            with gz_writer(o1) as w1, gz_writer(o2) as w2:
                n, k = filter_pair(io.BufferedReader(z1.stdout, 1 << 22), io.BufferedReader(z2.stdout, 1 << 22),
                                   allowed, w1, w2, prog)
        finally:
            stop.set()
        for z in (z1, z2):
            z.wait()
        t1.join(); t2.join()
        bad = [t.error for t in (t1, t2) if t.error] + [f"zcat exit {z.returncode}" for z in (z1, z2) if z.returncode]
        if bad:
            raise RuntimeError(f"{lib} lane {lane}: {bad}")
        r1s.append(o1); r2s.append(o2); ntot += n; ktot += k
    # R1 (or ENA _1) is the barcode read; its first 16 bp are the cell barcode even
    # when it is sequenced to 150 bp (paired-end 3'/5' runs).
    return r2s, r1s, ntot, ktot


# ---------------------------------------------------------------- STARsolo
def star_cmd(r2s, r1s, assay, strand, out, extra=()):
    wl, umilen = CHEM[assay]
    return [str(STAR), "--runThreadN", str(THREADS), "--genomeDir", str(IDX),
            "--readFilesIn", ",".join(map(str, r2s)), ",".join(map(str, r1s)), "--readFilesCommand", "zcat",
            "--outSAMtype", "None", "--outFileNamePrefix", f"{out}/",
            "--soloType", "CB_UMI_Simple", "--soloCBwhitelist", str(R / "whitelist" / wl),
            "--soloCBstart", "1", "--soloCBlen", "16", "--soloUMIstart", "17", "--soloUMIlen", str(umilen),
            "--soloBarcodeReadLength", "0", "--soloStrand", strand,
            "--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts", "--soloUMIdedup", "1MM_CR",
            "--soloUMIfiltering", "MultiGeneUMI_CR", "--clipAdapterType", "CellRanger4",
            "--outFilterScoreMin", "30", "--soloCellFilter", "None", *extra]


def strand_cached(key):
    try:
        return json.loads(STRAND_P.read_text() or "{}").get("|".join(key))
    except FileNotFoundError:
        return None


def choose_strand(key, r2s, r1s, assay, work):
    hit = strand_cached(key)
    if hit:
        return hit
    tag = re.sub(r"\W+", "_", "|".join(key))
    with flocked(R / f".strand_{tag}.lock"):   # one test per (study, assay)
        hit = strand_cached(key)
        if hit:
            return hit
        frac = {}
        for st in ("Forward", "Reverse"):
            o = work / f"strand_{st}"
            o.mkdir(parents=True, exist_ok=True)
            with star_sem:
                subprocess.run(star_cmd(r2s, r1s, assay, st, o,
                                        ["--readMapNumber", "2000000", "--soloFeatures", "Gene"]),
                               check=True, capture_output=True)
            s = pd.read_csv(o / "Solo.out/Gene/Summary.csv", header=None, index_col=0)[1]
            frac[st] = float(s["Reads Mapped to Gene: Unique Gene"])
            subprocess.run(["rm", "-rf", str(o)], check=True)
        best = max(frac, key=frac.get)
        with flocked(STRAND_P.with_suffix(".json.lock")):
            d = json.loads(STRAND_P.read_text() or "{}") if STRAND_P.exists() else {}
            d["|".join(key)] = best
            STRAND_P.write_text(json.dumps(d, indent=1))
        log(f"strand {key}: {frac} -> {best}")
        return best


def save_library(lib, out, barcodes):
    res = {}
    for feat in FEATURES:
        d = out / "Solo.out" / feat / "raw"
        X = sp.csr_matrix(scipy.io.mmread(d / "matrix.mtx").T)
        bc = pd.read_csv(d / "barcodes.tsv", header=None)[0].values
        pos = pd.Series(np.arange(len(bc)), index=bc)
        keep = sorted(b for b in barcodes if b in pos.index)
        res[feat] = X[pos[keep].values]
        genes = pd.read_csv(d / "features.tsv", header=None, sep="\t")[0].values
    summ = pd.read_csv(out / "Solo.out/Gene/Summary.csv", header=None, index_col=0)[1].to_dict()
    np.savez_compressed(LIBS / f"{lib}.npz", barcodes=np.array(keep), genes=genes,
                        **{f"{k}_{p}": getattr(v, p) for k, v in res.items() for p in ("data", "indices", "indptr")},
                        shape=np.array(res["Gene"].shape), summary=np.array(list(summ.items()), dtype=object))
    return len(keep)


# ---------------------------------------------------------------- queue
def wait_for_space():
    while True:
        st = os.statvfs(WORK)
        if st.f_bavail * st.f_frsize / 1e9 > FREE_GB:
            return
        log(f"waiting for space on {WORK} (< {FREE_GB} GB free)")
        time.sleep(300)


def run_library(task):
    lib, study, assay = task
    L = pd.Series(dict(sampleID=lib, study=study, assay=assay))
    status_p = R / "queue_status.csv"
    barcodes = load_barcodes(lib)
    work = WORK / lib
    t0 = time.time()
    try:
        wait_for_space()
        allowed = one_mismatch(barcodes)
        r2s, r1s, n, k = fetch_and_filter(lib, MAN[MAN.sampleID == lib], allowed, work / "fastq")
        log(f"{lib}: filtered {n / 1e6:.0f}M reads -> {k / 1e6:.1f}M ({(time.time() - t0) / 60:.0f} min)")
        strand = choose_strand((L.study, L.assay), r2s, r1s, L.assay, work)
        out = work / "star"
        out.mkdir(parents=True, exist_ok=True)
        with star_sem:
            p = subprocess.Popen(star_cmd(r2s, r1s, L.assay, strand, out, ["--soloFeatures", *FEATURES]),
                                 stdout=subprocess.DEVNULL, stderr=open(work / "star.err", "w"))
            rc = p.wait()
        if rc != 0:
            raise RuntimeError(f"STAR failed ({rc}); see {out}/Log.out")
        cells = save_library(lib, out, barcodes)
    except Exception as e:  # noqa: BLE001 - one library must not take the queue down
        log(f"{lib}: FAILED: {e}")
        subprocess.run(["rm", "-rf", str(work)], check=False)
        return
    subprocess.run(["rm", "-rf", str(work)], check=False)
    row = dict(sampleID=lib, study=study, assay=assay, reads=n, kept=k, cells=cells,
               minutes=round((time.time() - t0) / 60, 1))
    with flocked(status_p) as f:
        pd.DataFrame([row]).to_csv(f, mode="a", header=f.tell() == 0, index=False)
    log(f"{lib}: done, {cells} cells, kept {k / max(n, 1):.1%} of {n / 1e6:.0f}M reads")


def main():
    global star_sem, net_sem, MAN, USE_ODP, ODP_OK
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--odp", action="store_true",
                    help="fetch .sra from the AWS Open Data mirror instead of streaming EBI FASTQ")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--max-gb", type=float, help="only libraries up to this raw size (disk budget)")
    ap.add_argument("--workers", type=int, default=int(os.environ.get("REALIGN_WORKERS", 6)))
    ap.add_argument("--star-slots", type=int, default=int(os.environ.get("REALIGN_STAR_SLOTS", 2)))
    ap.add_argument("--net-slots", type=int, default=int(os.environ.get("REALIGN_NET_SLOTS", NET_SLOTS)))
    a = ap.parse_args()
    USE_ODP = a.odp                         # read by the forked workers
    ODP_OK = load_coverage() if a.odp else frozenset()
    star_sem = mp.Semaphore(a.star_slots)   # inherited by the forked workers
    net_sem = mp.Semaphore(a.net_slots)
    MAN = pd.read_csv(R / "manifest.csv")
    MAN = MAN[MAN.assay.isin(CHEM)]
    libs = MAN.groupby("sampleID").agg(study=("study", "first"), assay=("assay", "first"),
                                       gb=("bytes", "sum")).reset_index()
    if a.only:
        libs = libs[libs.sampleID.isin(a.only)]
    libs = libs[[not (LIBS / f"{s}.npz").exists() for s in libs.sampleID]]
    if a.max_gb:
        libs = libs[libs.gb <= a.max_gb * 1e9]
    libs = libs.sort_values("gb", ascending=False)   # longest first: shorter makespan
    if a.limit:
        libs = libs.head(a.limit)
    log(f"queue: {len(libs)} libraries, {libs.gb.sum() / 1e9:.0f} GB raw, "
        f"{a.workers} workers, {a.star_slots} STAR slots x {THREADS} threads, "
        f"{a.net_slots} connections, source="
        + (f"{sum(s in ODP_OK for s in libs.sampleID)} ODP .sra + "
           f"{sum(s not in ODP_OK for s in libs.sampleID)} EBI FASTQ" if USE_ODP else "EBI FASTQ"))
    annotated = write_barcode_files()
    todo = [(L.sampleID, L.study, L.assay) for _, L in libs.iterrows() if L.sampleID in annotated]
    for L in (L for _, L in libs.iterrows() if L.sampleID not in annotated):
        log(f"{L.sampleID}: no annotated cells, skipped")
    with ProcessPoolExecutor(a.workers, mp_context=mp.get_context("fork")) as ex:
        list(ex.map(run_library, todo))
    log("queue finished")


if __name__ == "__main__":
    sys.exit(main())
