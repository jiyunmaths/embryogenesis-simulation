#!/usr/bin/env python3
"""Bounded deposited-file provenance audit; does not fit mechanical parameters.

Fetch saves at most 64 KiB per microscopy object, never a complete nonempty
movie. Analyze operates offline on the saved HTTP receipts and prefixes.
"""
from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import struct
import urllib.parse
import urllib.request

CAP = 65536
# Direct host observed in the dataset service's redirects; avoids one redirect
# per file. The logical accession/path remains in every receipt.
BASE = "https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/057/S-BIAD1057/Files/"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(index, output, workers):
    output.mkdir(parents=True, exist_ok=False)
    (output/"prefixes").mkdir()
    entries = [e for e in json.loads(index.read_text()) if e["path"].startswith("dePlaterF2/") and e["path"].lower().endswith(".tif")]

    def one(item):
        url = BASE + urllib.parse.quote(item["path"])
        receipt = dict(path=item["path"], listed_bytes=item["size"], url=url,
                       requested_range=f"bytes=0-{CAP-1}")
        try:
            request = urllib.request.Request(url, headers={"Range": receipt["requested_range"]})
            with urllib.request.urlopen(request, timeout=12) as response:
                receipt.update(status=response.status, final_url=response.url, headers=dict(response.headers))
                if response.status != 206 and not (item["size"] == 0 and response.headers.get("Content-Length") == "0"):
                    receipt["error"] = "Range not honored; body not consumed"
                    return receipt
                data = response.read(CAP+1)
                if len(data) > CAP:
                    raise ValueError("Response exceeded cap")
                if data and not re.match(r"bytes 0-\d+/\d+$", response.headers.get("Content-Range", "")):
                    raise ValueError("Unexpected Content-Range")
            name = Path(item["path"]).name + ".prefix"
            (output/"prefixes"/name).write_bytes(data)
            receipt.update(prefix=name, received_bytes=len(data), prefix_sha256=digest(data))
        except Exception as exc:
            receipt["error"] = f"{type(exc).__name__}: {exc}"
        return receipt

    with ThreadPoolExecutor(max_workers=workers) as pool:
        receipts = list(pool.map(one, entries))
    (output/"receipts.json").write_text(json.dumps(receipts, indent=2)+"\n")
    (output/"index.json").write_bytes(index.read_bytes())
    print(json.dumps(dict(files=len(receipts), errors=sum("error" in r for r in receipts),
                          received_bytes=sum(r.get("received_bytes", 0) for r in receipts))))


def tiff_metadata(data):
    """Read first classic-TIFF directory and bounded ImageJ text blocks only."""
    if len(data) < 8:
        return dict(status="empty_or_unreadable")
    if data[:2] not in (b"II", b"MM"):
        return dict(status="unrecognized_byte_order")
    endian = "<" if data[:2] == b"II" else ">"
    encoding = "utf-16-le" if endian == "<" else "utf-16-be"
    if struct.unpack_from(endian+"H", data, 2)[0] != 42:
        return dict(status="unsupported_tiff_variant")

    def read(offset, size):
        if offset < 0 or offset+size > len(data):
            raise ValueError("Metadata outside bounded prefix")
        return data[offset:offset+size]

    offset = struct.unpack_from(endian+"I", data, 4)[0]
    n = struct.unpack(endian+"H", read(offset, 2))[0]
    sizes = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 7: 1, 11: 4, 12: 8}
    tags = {}
    for i in range(n):
        raw = read(offset+2+12*i, 12)
        tag, kind, count = struct.unpack(endian+"HHI", raw[:8])
        tags[tag] = (kind, count, raw[8:12])

    def payload(tag):
        kind, count, value = tags[tag]
        size = sizes[kind]*count
        return value[:size] if size <= 4 else read(struct.unpack(endian+"I", value)[0], size)

    def scalar(tag):
        kind, count, _ = tags[tag]
        if count != 1 or kind not in (3, 4):
            return None
        return struct.unpack(endian+({3: "H", 4: "I"}[kind]), payload(tag))[0]

    result = dict(status="first_directory_read", width=scalar(256), height=scalar(257),
                  resolution_unit=scalar(296) if 296 in tags else None,
                  description=payload(270).rstrip(b"\0").decode(errors="replace") if 270 in tags else "",
                  info="", labels=[], other_imagej_blocks=[])
    rationals = {}
    for tag in (282, 283):
        if tag in tags:
            num, den = struct.unpack(endian+"II", payload(tag))
            rationals[str(tag)] = [num, den]
    result["resolution_rationals"] = rationals
    if 50838 not in tags or 50839 not in tags:
        return result
    lengths = payload(50838)
    counts = struct.unpack(endian+f"{len(lengths)//4}I", lengths)
    metadata = payload(50839)
    header_size = counts[0]
    if metadata[:4] != (b"JIJI" if endian == "<" else b"IJIJ") or (header_size-4) % 8:
        raise ValueError("Unexpected ImageJ metadata header")
    cursor, index = header_size, 1
    for k in range(4, header_size, 8):
        kind = metadata[k:k+4]
        if endian == "<":
            kind = kind[::-1]
        number = struct.unpack(endian+"I", metadata[k+4:k+8])[0]
        for _ in range(number):
            length = counts[index]
            block = metadata[cursor:cursor+length]
            if len(block) != length:
                raise ValueError("Truncated ImageJ metadata block")
            if kind in (b"info", b"labl", b"prop"):
                text = block.decode(encoding)
                if kind == b"info":
                    result["info"] += text
                elif kind == b"labl":
                    result["labels"].append(text)
                else:
                    result.setdefault("properties", []).append(text)
            else:
                result["other_imagej_blocks"].append(dict(kind=kind.decode(errors="replace"), bytes=length))
            cursor += length
            index += 1
    if cursor != len(metadata) or index != len(counts):
        raise ValueError("ImageJ block counts/lengths disagree")
    result["status"] = "bounded_imagej_metadata_read"
    return result


def analyze(run, source_report, output):
    source = json.loads(source_report.read_text())
    entries = json.loads((run/"index.json").read_text())
    movies = {Path(e["path"]).stem: e for e in entries if e["path"].startswith("dePlaterF2/") and e["path"].lower().endswith(".tif")}
    records = []
    for r in source["mouse_records"]:
        name = r["source_id"]
        # Only whitespace trimming is accepted. No typo repair or embryo inference.
        literal, clean = movies.get(name), movies.get(name.strip())
        match = literal or clean
        records.append(dict(source_row=r["row"], source_id=name, source_group=r["group"],
                            match_policy="literal" if literal else "trim_outer_whitespace" if clean else "unresolved",
                            candidate_path=match["path"] if match else None,
                            listed_bytes=match["size"] if match else None,
                            verified_parent_embryo=None, verified_experimental_batch=None))
    probes = []
    receipts = json.loads((run/"receipts.json").read_text())
    for receipt in receipts:
        probe = dict(receipt)
        if "prefix" in receipt:
            data = (run/"prefixes"/receipt["prefix"]).read_bytes()
            if digest(data) != receipt["prefix_sha256"] or len(data) != receipt["received_bytes"]:
                raise ValueError("Prefix receipt mismatch")
            try:
                decoded = tiff_metadata(data)
            except (ValueError, KeyError, struct.error, UnicodeError, IndexError) as exc:
                decoded = dict(status="unresolved", reason=str(exc))
            probe["metadata"] = decoded
            text = "\n".join([decoded.get("description", ""), decoded.get("info", ""), *decoded.get("labels", []), *decoded.get("properties", [])])
            pattern = r"(?i)\b(?:pressure|suction|fluigent|maesflow|mbar|pascal|probing|holding)\b|\b\d+(?:\.\d+)?\s*Pa\b"
            probe["pressure_keyword_lines"] = [line for line in text.splitlines() if re.search(pattern, line)]
        probes.append(probe)
    positive = [e for e in movies.values() if e["size"] > 0]
    group_tag = lambda name: re.search(r"DPA\d+", name).group()
    report = dict(source_report_sha256=digest(source_report.read_bytes()), index_sha256=digest((run/"index.json").read_bytes()),
                  n_table_records=len(records), n_movie_paths=len(movies),
                  matching_counts=dict(Counter(r["match_policy"] for r in records)), matches=records,
                  n_listed_nonempty_movies=len(positive), n_listed_empty_movies=len(movies)-len(positive),
                  n_all_source_id_groups=len({group_tag(s) for s in movies}),
                  n_groups_with_listed_nonempty_movies=len({group_tag(e["path"]) for e in positive}),
                  fetch_errors=sum("error" in p for p in probes),
                  bytes_received=sum(p.get("received_bytes", 0) for p in probes), per_object_cap_bytes=CAP,
                  metadata_status_counts=dict(Counter(p.get("metadata", {}).get("status", "fetch_error") for p in probes)),
                  n_objects_with_pressure_keyword_lines=sum(bool(p.get("pressure_keyword_lines")) for p in probes),
                  probes=probes,
                  scope="First TIFF directory and bounded ImageJ metadata, not all frames/private tags or visible annotations",
                  pressure_brackets_recovered=False, pipette_radii_recovered=False,
                  verified_sample_crosswalk=False, independent_protocol_available=False,
                  scientific_prediction_launched=False)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps({k: v for k, v in report.items() if k not in ("matches", "probes")}, indent=2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("--index", type=Path, required=True)
    f.add_argument("--output", type=Path, required=True)
    f.add_argument("--workers", type=int, choices=range(1, 5), default=4)
    a = sub.add_parser("analyze")
    a.add_argument("--run", type=Path, required=True)
    a.add_argument("--source-report", type=Path, required=True)
    a.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if args.command == "fetch":
        fetch(args.index, args.output, args.workers)
    else:
        analyze(args.run, args.source_report, args.output)


if __name__ == "__main__":
    main()
