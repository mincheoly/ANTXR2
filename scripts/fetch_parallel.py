"""Download a large file with N parallel HTTP range requests (EBI's FTP mirror
serves each connection at ~1 MB/s), verified against an MD5.

    python fetch_parallel.py URL OUT MD5 [N]            download, then verify
    python fetch_parallel.py URL OUT MD5 [N] --repair   refetch every chunk, rewrite
                                                        the ones that differ, verify
A parallel download once came back the right size with a bad CRC (one range
returned wrong bytes), hence the mandatory MD5 and the repair mode.
"""
import hashlib
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

args = [a for a in sys.argv[1:] if not a.startswith("--")]
repair = "--repair" in sys.argv
url, out, md5 = args[0], args[1], args[2]
n = int(args[3]) if len(args) > 3 else 16
size = int(urllib.request.urlopen(urllib.request.Request(url, method="HEAD")).headers["Content-Length"])
CHUNK = 64 << 20
target = out if repair else out + ".part"
if not repair:
    with open(target, "wb") as f:
        f.truncate(size)


def fetch(start, end):
    for attempt in range(8):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=300) as r:
                if r.status != 206 or r.headers.get("Content-Range", "").split("/")[0] != f"bytes {start}-{end}":
                    raise IOError(f"bad range response {r.status} {r.headers.get('Content-Range')}")
                data = r.read()
            if len(data) != end - start + 1:
                raise IOError("short read")
            return data
        except Exception:
            time.sleep(2 ** attempt)
    raise RuntimeError(f"failed range {start}-{end}")


def get(start):
    end = min(start + CHUNK, size) - 1
    data = fetch(start, end)
    with open(target, "r+b") as f:
        f.seek(start)
        if repair:
            if f.read(len(data)) == data:
                return 0
            f.seek(start)
        f.write(data)
    return 1


def file_md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


t0 = time.time()
with ThreadPoolExecutor(n) as ex:
    written = sum(ex.map(get, range(0, size, CHUNK)))
got = file_md5(target)
if got != md5:
    sys.exit(f"{out}: MD5 mismatch ({got} != {md5}); rerun with --repair")
if not repair:
    os.replace(target, out)
what = f"{written} chunk(s) repaired" if repair else f"{size / 1e9:.1f} GB"
print(f"{out}: {what} in {(time.time() - t0) / 60:.1f} min, MD5 OK", flush=True)
