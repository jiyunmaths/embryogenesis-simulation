"""Fetch the registered field index and eighteen planes without downloading the full 9.1 GiB archive."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
from urllib.request import Request, urlopen
import zipfile
import zlib

BASE = "https://ssbd.riken.jp/data/284-Mashiko-EmbryoDyn"
FIELD = "20180720_H2B-mCherry_for_4days_3rd-CD9-EGFP_F001"


def fetch(folder):
    folder.mkdir(parents=True, exist_ok=True)
    tail = folder / "field-directory.zip.tail"
    length = 8 * 2**20
    req = Request(f"{BASE}/source/{FIELD}.zip", headers={"Range": f"bytes=-{length}"})
    with urlopen(req, timeout=90) as response:
        limits = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
        if response.status != 206 or not limits:
            raise ValueError("The server did not supply a partial archive")
        first, last, total = map(int, limits.groups())
        data = response.read(length + 1)
        if last + 1 != total or last + 1 - first != length or len(data) != length:
            raise ValueError("Invalid ZIP range")
    tail.write_bytes(data)
    with zipfile.ZipFile(tail) as archive:
        members = {info.filename: info for info in archive.infolist()}
    def download(name):
        info = members[f"{FIELD}/{name}"]
        path = folder / name
        existing = path.read_bytes() if path.exists() else b""
        if len(existing) == info.file_size and zlib.crc32(existing) == info.CRC:
            return
        with urlopen(f"{BASE}/raw_image/{FIELD}/{name}", timeout=60) as response:
            data = response.read(info.file_size + 1)
        if len(data) != info.file_size or zlib.crc32(data) != info.CRC:
            raise ValueError(f"Source CRC mismatch for {name}")
        path.write_bytes(data)
    names = [f"W1F001T{t:04d}Z{z:02d}C{c}.tif" for t in (1, 361, 493)
             for c, planes in ((1, (1, 26, 51)), (2, (22, 26, 30))) for z in planes]
    with ThreadPoolExecutor(4) as executor:
        list(executor.map(download, names))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    fetch(parser.parse_args().folder)
