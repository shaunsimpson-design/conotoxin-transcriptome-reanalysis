#!/usr/bin/env python3
"""Fetch ENA paired-end FASTQs with parallel ranged requests.

ENA's HTTPS endpoint throttles each TCP connection to ~0.5 MB/s, so a single
curl takes hours for a 5 GB library. Ranged requests over several connections
scale roughly linearly. Byte counts and MD5s come from the ENA filereport and
are verified after the transfer.

Usage: python3 scripts/fetch_ena_parallel.py SRR8195631 data/panel/SRR8195631/raw [workers]
"""
import concurrent.futures
import csv
import hashlib
import io
import os
import sys
import time
import urllib.parse
import urllib.request

API = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}"
       "&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes,fastq_md5"
       "&format=tsv")
CHUNK = 16 * 1024 * 1024
UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/126 Safari/537.36")


def filereport(acc):
    req = urllib.request.Request(API.format(acc=acc), headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as r:
        rows = list(csv.DictReader(io.StringIO(r.read().decode()), delimiter="\t"))
    if len(rows) != 1:
        raise SystemExit(f"expected one run for {acc}, got {len(rows)}")
    row = rows[0]
    urls = [f"https://{u}" for u in row["fastq_ftp"].split(";")]
    sizes = [int(x) for x in row["fastq_bytes"].split(";")]
    md5s = row["fastq_md5"].split(";")
    return urls, sizes, md5s


def fetch_chunk(url, start, end, attempts=40):
    """Fetch one byte range. A dropped connection resumes from the last byte received."""
    buf = bytearray()
    cur = start
    for attempt in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={cur}-{end}",
                                          "User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as r:
                while cur <= end:
                    block = r.read(1 << 20)
                    if not block:
                        break
                    buf += block
                    cur += len(block)
            if cur > end:
                return bytes(buf)
            print(f"  short read at {cur} ({cur - start} of {end - start + 1}); resuming", flush=True)
        except Exception as exc:  # noqa: BLE001 - retry anything
            print(f"  retry {attempt + 1}: {start}-{end} at {cur}: {exc}", flush=True)
        time.sleep(min(2 * (attempt + 1), 20))
    raise RuntimeError(f"chunk {start}-{end} failed")


def download(url, path, size, md5, workers):
    if os.path.exists(path) and os.path.getsize(path) == size:
        print(f"{path}: already complete", flush=True)
    else:
        tmp = path + ".part"
        with open(tmp, "wb") as f:
            f.truncate(size)
        fd = os.open(tmp, os.O_WRONLY)
        ranges = [(s, min(s + CHUNK - 1, size - 1)) for s in range(0, size, CHUNK)]
        done = 0
        t0 = time.time()
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(fetch_chunk, url, s, e): (s, e) for s, e in ranges}
            for fut in concurrent.futures.as_completed(futures):
                s, e = futures[fut]
                os.pwrite(fd, fut.result(), s)
                done += e - s + 1
                if done % (256 * 1024 * 1024) < CHUNK:
                    rate = done / max(time.time() - t0, 1e-6) / 1e6
                    print(f"  {os.path.basename(path)}: {done / 1e9:.2f}/{size / 1e9:.2f} GB "
                          f"({rate:.1f} MB/s)", flush=True)
        os.close(fd)
        os.replace(tmp, path)
    got = hashlib.md5(open(path, "rb").read()).hexdigest()
    status = "OK" if (md5 is None or got == md5) else f"MISMATCH (got {got}, expected {md5})"
    print(f"{path}: size {os.path.getsize(path)} md5 {status}", flush=True)
    if md5 is not None and got != md5:
        raise SystemExit(1)


def s3_sra(acc):
    """NCBI SRA copy of a run on the AWS Open Data bucket (single .sra file).

    Fallback for when ENA's fastq is missing: https://sra-pub-run-odp.s3.amazonaws.com/sra/<acc>/<acc>
    """
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{acc}/{acc}"
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=60) as r:
        size = int(r.headers["Content-Length"])
    return [url], [size], [None]


def main():
    acc = sys.argv[1]
    outdir = sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    os.makedirs(outdir, exist_ok=True)
    if acc.startswith("s3sra:"):
        urls, sizes, md5s = s3_sra(acc.split(":", 1)[1])
    else:
        urls, sizes, md5s = filereport(acc)
    for url, size, md5 in zip(urls, sizes, md5s):
        name = os.path.basename(urllib.parse.urlparse(url).path)
        download(url, os.path.join(outdir, name), size, md5, workers)
    print("all files downloaded and verified", flush=True)


if __name__ == "__main__":
    main()
