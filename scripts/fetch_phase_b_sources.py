"""Download SCN5A subsets directly from the original Zenodo predictor files.

Sources:
  - AlphaMissense: https://zenodo.org/records/10813168 (AlphaMissense_hg38.tsv.gz)
    We stream the gzipped file sequentially and stop immediately after chr3:38,700,000
    so we inspect the exact original bytes without keeping the full 613 MB file.
  - REVEL v1.3:    https://zenodo.org/records/7072866 (revel-v1.3_segments_chrom_03.zip)
    We download the chromosome 3 archive (37.9 MB), verify its Zenodo MD5 checksum,
    and save only rows in the SCN5A genomic window to data/processed/revel_v13_scn5a.csv.
"""

from __future__ import annotations

import hashlib
import io
import json
import urllib.request
import zipfile
import zlib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
RAW_REVEL_DIR = REPO_ROOT / "data" / "raw" / "revel"
PROC_DIR.mkdir(parents=True, exist_ok=True)
RAW_REVEL_DIR.mkdir(parents=True, exist_ok=True)

# Broad GRCh38 window covering SCN5A (chr3 ~38.548M-38.650M, minus strand).
CHR3_START = 38_540_000
CHR3_END = 38_660_000
CHR3_STOP_STREAM = 38_700_000
USER_AGENT = "scn5a-error-atlas/0.1 (educational research project)"


def fetch_zenodo_metadata() -> dict:
    """Save official Zenodo API metadata for records 10813168 and 7072866."""
    records = {}
    for rec_id in [10813168, 7072866]:
        url = f"https://zenodo.org/api/records/{rec_id}"
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        md = data.get("metadata", {})
        records[str(rec_id)] = {
            "id": data.get("id"),
            "doi": data.get("doi"),
            "html_url": data.get("links", {}).get("self_html"),
            "parent_url": data.get("links", {}).get("parent_html"),
            "title": md.get("title"),
            "version": md.get("version"),
            "publication_date": md.get("publication_date"),
            "access_right": md.get("access_right"),
            "license": md.get("license"),
            "creators": [c.get("name") for c in md.get("creators", [])],
            "related_identifiers": md.get("related_identifiers"),
            "description": md.get("description"),
            "files": [
                {
                    "key": f.get("key"),
                    "size_bytes": f.get("size"),
                    "checksum": f.get("checksum"),
                }
                for f in data.get("files", [])
            ],
        }
    out_path = PROC_DIR / "zenodo_metadata.json"
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(records, handle, indent=2)
    print(f"Saved Zenodo metadata -> {out_path}")
    return records


def md5_file(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_revel_scn5a(meta: dict) -> None:
    """Download REVEL v1.3 chr3 zip, verify MD5, and extract SCN5A rows."""
    target_name = "revel-v1.3_segments_chrom_03.zip"
    expected_md5 = None
    for f in meta["7072866"]["files"]:
        if f["key"] == target_name:
            expected_md5 = f["checksum"].replace("md5:", "")
            break

    zip_path = RAW_REVEL_DIR / target_name
    if not zip_path.exists():
        url = f"https://zenodo.org/records/7072866/files/{target_name}?download=1"
        print(f"Downloading {url} ...")
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=120) as resp, open(zip_path, "wb") as out:
            total = 0
            while True:
                chunk = resp.read(1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
                total += len(chunk)
        print(f"Downloaded {total / 1048576:.1f} MB -> {zip_path}")

    actual_md5 = md5_file(zip_path)
    print(f"REVEL chr3 MD5: actual={actual_md5} expected={expected_md5}")
    if expected_md5 and actual_md5 != expected_md5:
        raise ValueError(f"MD5 mismatch for {zip_path}: {actual_md5} != {expected_md5}")

    out_csv = PROC_DIR / "revel_v13_scn5a.csv"
    kept_rows = 0
    with zipfile.ZipFile(zip_path, "r") as zf:
        csv_names = [n for n in zf.namelist() if n.endswith(".csv")]
        print(f"Archive contents: {zf.namelist()}")
        with zf.open(csv_names[0], "r") as raw_stream, open(out_csv, "w", encoding="utf-8", newline="\n") as out:
            text_stream = io.TextIOWrapper(raw_stream, encoding="utf-8")
            header = text_stream.readline()
            out.write(header)
            cols = [c.strip() for c in header.split(",")]
            pos_idx = cols.index("grch38_pos")
            for line in text_stream:
                parts = line.split(",")
                pos_str = parts[pos_idx].strip()
                if not pos_str or pos_str == ".":
                    continue
                pos = int(pos_str)
                if CHR3_START <= pos <= CHR3_END:
                    out.write(line)
                    kept_rows += 1
    print(f"Extracted {kept_rows} REVEL v1.3 rows in chr3:{CHR3_START}-{CHR3_END} -> {out_csv}")


def fetch_alphamissense_scn5a() -> None:
    """Stream AlphaMissense_hg38.tsv.gz and extract SCN5A rows on chr3."""
    url = "https://zenodo.org/records/10813168/files/AlphaMissense_hg38.tsv.gz?download=1"
    out_tsv = PROC_DIR / "alphamissense_scn5a_hg38.tsv"
    print(f"Streaming {url} (stopping after chr3:{CHR3_STOP_STREAM}) ...")

    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
    leftover = b""
    bytes_read = 0
    kept_rows = 0
    seen_chr3 = False
    stopped_early = False
    last_chrom = None
    last_pos = None

    with urllib.request.urlopen(req, timeout=180) as resp, open(out_tsv, "w", encoding="utf-8", newline="\n") as out:
        while not stopped_early:
            chunk = resp.read(512 * 1024)
            if not chunk:
                break
            bytes_read += len(chunk)
            text = leftover + decompressor.decompress(chunk)
            lines = text.split(b"\n")
            leftover = lines[-1]
            for raw_line in lines[:-1]:
                line = raw_line.decode("utf-8")
                if line.startswith("#"):
                    out.write(line + "\n")
                    continue
                parts = line.split("\t")
                chrom = parts[0]
                if chrom != last_chrom:
                    print(f"  reached {chrom} after {bytes_read / 1048576:.1f} MB compressed")
                    last_chrom = chrom
                if chrom == "chr3":
                    seen_chr3 = True
                    pos = int(parts[1])
                    last_pos = pos
                    if CHR3_START <= pos <= CHR3_END:
                        out.write(line + "\n")
                        kept_rows += 1
                    elif pos > CHR3_STOP_STREAM:
                        stopped_early = True
                        break
                elif seen_chr3:
                    stopped_early = True
                    break

    print(
        f"Stopped after {bytes_read / 1048576:.1f} MB compressed "
        f"(last={last_chrom}:{last_pos}). Extracted {kept_rows} rows -> {out_tsv}"
    )


if __name__ == "__main__":
    meta = fetch_zenodo_metadata()
    fetch_revel_scn5a(meta)
    fetch_alphamissense_scn5a()
