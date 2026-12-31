"""Stream AlphaMissense_hg38.tsv.gz from Zenodo 10813168 and extract SCN5A (chr3).

Uses Python's gzip.GzipFile (supports multi-member/BGZF gzip streams, unlike raw
zlib.decompressobj which stops after the first member). Stops immediately after
chr3:38,700,000 so we never save the full 613 MB genome-wide file.
"""

from __future__ import annotations

import gzip
import io
import time
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_TSV = REPO_ROOT / "data" / "processed" / "alphamissense_scn5a_hg38.tsv"

URL = "https://zenodo.org/records/10813168/files/AlphaMissense_hg38.tsv.gz?download=1"
CHR3_START = 38_540_000
CHR3_END = 38_660_000
CHR3_STOP = 38_700_000
USER_AGENT = "scn5a-error-atlas/0.1 (educational research project)"


class CountingStream(io.RawIOBase):
    """Wraps an HTTP response stream so we can log compressed MB downloaded."""

    def __init__(self, raw):
        self.raw = raw
        self.bytes_read = 0
        self.last_report = 0

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        chunk = self.raw.read(len(b))
        if not chunk:
            return 0
        n = len(chunk)
        b[:n] = chunk
        self.bytes_read += n
        if self.bytes_read - self.last_report >= 20 * 1024 * 1024:
            print(f"  ...downloaded {self.bytes_read / 1048576:.1f} MB compressed", flush=True)
            self.last_report = self.bytes_read
        return n


def main() -> None:
    t0 = time.time()
    print(f"Streaming {URL} ...", flush=True)
    req = urllib.request.Request(URL, headers={"User-Agent": USER_AGENT})
    kept = 0
    seen_chr3 = False
    last_chrom = None
    last_pos = None

    with urllib.request.urlopen(req, timeout=180) as resp:
        counter = CountingStream(resp)
        buffered = io.BufferedReader(counter, buffer_size=1024 * 1024)
        with gzip.GzipFile(fileobj=buffered, mode="rb") as gz, open(
            OUT_TSV, "w", encoding="utf-8", newline="\n"
        ) as out:
            for raw_line in gz:
                line = raw_line.decode("utf-8")
                if line.startswith("#"):
                    out.write(line)
                    continue
                parts = line.split("\t")
                chrom = parts[0]
                if chrom != last_chrom:
                    print(
                        f"  reached {chrom} at {counter.bytes_read / 1048576:.1f} MB "
                        f"({time.time() - t0:.1f}s)",
                        flush=True,
                    )
                    last_chrom = chrom
                if chrom == "chr3":
                    seen_chr3 = True
                    pos = int(parts[1])
                    last_pos = pos
                    if CHR3_START <= pos <= CHR3_END:
                        out.write(line)
                        kept += 1
                    elif pos > CHR3_STOP:
                        print(f"  passed chr3:{CHR3_STOP}, stopping early.", flush=True)
                        break
                elif seen_chr3:
                    print(f"  left chr3 (now {chrom}), stopping early.", flush=True)
                    break

    print(
        f"Done in {time.time() - t0:.1f}s | downloaded={counter.bytes_read / 1048576:.1f} MB "
        f"| last={last_chrom}:{last_pos} | kept={kept} rows -> {OUT_TSV}",
        flush=True,
    )


if __name__ == "__main__":
    main()
