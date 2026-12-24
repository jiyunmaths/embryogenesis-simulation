"""Fetch four predeclared additional e2 stacks, verify length, OME links and all planes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import tempfile
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import tifffile

from track import BASE, STAGE5, EMBRYO, digest


ROOT = BASE / "blastocyst-e2-pocket-tracking-v1" / "raw"
WEB = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/SchliffkaF_1/Lightsheet_full_volume_timelapses"
BURSTS = ("20201124_063513_04", "20201124_083513_05")


def check(path, burst, index):
    companion = STAGE5 / "evaluation_raw/november_lightsheet" / EMBRYO / (burst + "__companion.ome")
    ome = ET.parse(companion).getroot()
    uid = ome.find(f".//{{*}}TiffData[@FirstT='{index-1}']/{{*}}UUID")
    assert uid is not None
    with tifffile.TiffFile(path) as tf:
        embedded = ET.fromstring(tf.pages[0].description)
        assert embedded.get("UUID") == uid.text.strip()
        assert embedded.find("{*}BinaryOnly").get("UUID") == ome.get("UUID")
        assert len(tf.pages) == 41
        assert all(p.asarray().shape == (1024, 1024) for p in tf.pages)


def fetch(item, transport):
    burst, index = item
    name = f"t{index:04d}_Channel_1.tif"
    path = ROOT / (burst + "__" + name)
    url = f"{WEB}/{EMBRYO}/{burst}/{name}"
    if not path.exists() and transport == "rsync":
        with tempfile.TemporaryDirectory(dir=ROOT) as directory:
            part = Path(directory) / name
            subprocess.run(["rsync", "-z", "--contimeout=30", "--timeout=120",
                            url.replace("https://", "rsync://", 1), str(part)], check=True)
            check(part, burst, index)
            os.link(part, path)
    elif not path.exists():
        with urlopen(Request(url, method="HEAD"), timeout=45) as response:
            length = int(response.headers["Content-Length"])
            tag = response.headers["ETag"]
        with tempfile.NamedTemporaryFile(dir=ROOT, suffix=".part", delete=False) as f:
            tmp = Path(f.name)
        try:
            with tmp.open("wb") as f:
                for lo in range(0, length, 8*2**20):
                    hi = min(lo+8*2**20, length)-1
                    request = Request(url, headers={"Range":f"bytes={lo}-{hi}", "If-Match":tag})
                    for attempt in range(4):
                        try:
                            with urlopen(request, timeout=55) as response:
                                if response.status != 206 or response.headers.get("Content-Range") != f"bytes {lo}-{hi}/{length}":
                                    raise OSError("Wrong source byte range")
                                body = response.read(hi-lo+2)
                                if len(body) != hi-lo+1:
                                    raise OSError("Incomplete source byte range")
                            break
                        except OSError:
                            if attempt == 3:
                                raise
                    f.write(body)
            assert tmp.stat().st_size == length
            check(tmp, burst, index)
            os.link(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)
    check(path, burst, index)
    print(path.name, digest(path), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transport", choices=("https", "rsync"),
                        default="rsync" if shutil.which("rsync") else "https")
    transport = parser.parse_args().transport
    ROOT.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda item: fetch(item, transport), ((b, i) for b in BURSTS for i in (16,31))))
