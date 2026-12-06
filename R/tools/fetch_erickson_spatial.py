#!/usr/bin/env python3
"""Fetch the annotated Visium sections of Erickson et al. 2022, once.

Purpose:  The spatial validation of R/46 and its figure need six Visium
          sections of one prostate: a count matrix, a spot-position table, the
          scale factors and the pathologists' consensus annotation for each,
          plus the registered haematoxylin and eosin image for the three
          sections the figure draws.
Source:   Mendeley Data 10.17632/svw96g68dv.5, CC BY-NC 3.0, deposited with
          Erickson, A., He, M., Berglund, E. et al. Spatially resolved clonal
          copy number alterations in benign and malignant tissue. Nature 608,
          360-367 (2022). https://doi.org/10.1038/s41586-022-05023-2
Outputs:  data/validation/erickson2022_svw96g68dv/<section>/

WHY IT IS WRITTEN THIS WAY
  The deposit is a single 6.3 GB zip. The files needed come to about 75 MB, so
  the archive is read over HTTP range requests and only the wanted entries are
  decompressed: the zip's central directory is fetched first, then each entry
  by byte range. Nothing else is transferred and nothing is cached on disk.
  The range-reader follows the authors' own 00_list_remote_zip.py.

  zipfile checks each entry against the CRC32 recorded in the publisher's
  central directory as it decompresses, so a truncated or altered transfer
  raises rather than producing a short file. The seventh annotated section,
  V1_2, is benign only and its archive copy is a zero-length matrix, so it is
  not fetched; that is a defect in the deposit, not in the transfer.

  Running it again is free: a file already present with the size the archive
  records is left alone.

  The files land under data/validation/ and are read from there by the
  spatial validation step.
"""
import io, json, os, sys, zipfile
import requests

DOI = "10.17632/svw96g68dv.5"
API = "https://data.mendeley.com/public-api/zip/svw96g68dv/download/5"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
OUT = os.path.normpath(os.path.join(ROOT, "data", "validation",
                                    "erickson2022_svw96g68dv"))

# Six sections carry a complete count matrix and a consensus annotation. The
# figure draws three of them, and only those three need the image.
SECTIONS = ["H1_2", "H1_4", "H1_5", "H2_1", "H2_2", "H2_5"]
WITH_IMAGE = ["H1_2", "H1_4", "H2_5"]


class RangeReader(io.RawIOBase):
    """A seekable file over HTTP, so zipfile can read the directory and seek."""

    def __init__(self, url):
        self.url, self.pos = url, 0
        r = requests.get(url, headers={"Range": "bytes=0-0"}, timeout=60)
        r.raise_for_status()
        self.size = int(r.headers["Content-Range"].split("/")[1])

    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.pos

    def seek(self, offset, whence=0):
        self.pos = (offset if whence == 0 else
                    self.pos + offset if whence == 1 else self.size + offset)
        return self.pos

    def readinto(self, b):
        n = len(b)
        if n == 0 or self.pos >= self.size:
            return 0
        end = min(self.size, self.pos + n) - 1
        r = requests.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"},
                         timeout=300)
        r.raise_for_status()
        b[:len(r.content)] = r.content
        self.pos += len(r.content)
        return len(r.content)


def wanted(name):
    """The archive path of each file this project holds, to its local path."""
    for s in SECTIONS:
        base = f"Count_matrices/Patient 1/Visium_with_annotation/{s}/"
        for f in ("filtered_feature_bc_matrix.h5", "tissue_positions_list.csv",
                  "scalefactors_json.json", f"{s}_Final_Consensus_Annotations.csv"):
            if name.endswith(base + f):
                return os.path.join(OUT, s, f)
    for s in WITH_IMAGE:
        f = f"{s}_tissue_hires_image.png"
        if name.endswith(f"10x_spaceranger_tissue_highres_images/Patient 1/{f}"):
            return os.path.join(OUT, s, f)
    return None


def main():
    loc = requests.get(API, allow_redirects=False, timeout=60).headers["Location"]
    reader = RangeReader(loc)
    print(f"archive {reader.size / 1e9:.2f} GB, {DOI}")
    z = zipfile.ZipFile(io.BufferedReader(reader, 1 << 20))

    got = skipped = 0
    for info in z.infolist():
        if info.is_dir():
            continue
        dest = wanted(info.filename)
        if dest is None:
            continue
        if os.path.exists(dest) and os.path.getsize(dest) == info.file_size:
            skipped += 1
            continue
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        with open(dest, "wb") as fh:          # CRC32 checked on decompression
            fh.write(z.read(info))
        got += 1
        print(f"  {info.file_size / 1e6:7.2f} MB  {os.path.relpath(dest, ROOT)}",
              flush=True)

    print(f"{got} fetched, {skipped} already present")
    if got:
        print("files are in place under data/validation/")


if __name__ == "__main__":
    sys.exit(main())
