"""Assemble four frozen paper files locally from verified GEO rows and the recorded layout.

No segmentation, geometric projection, risk estimation, model fit or statistical
summary is computed here. Expected output digests are independently recorded in
the paper's source and table indexes.
"""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import tempfile

from geo_inputs import acquire, inventory

ROOT = Path(__file__).resolve().parents[1]
TARGETS = (
    "source_data/Fig1B_source_data.csv.gz",
    "source_data/Fig1C_source_data.csv.gz",
    "source_data/FigS1D_source_data.csv",
    "supplementary_tables/Table_S14.csv",
)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def read_locator(root):
    with gzip.open(root / "data_manifest/geo_excerpt_locator.json.gz", "rt", encoding="utf8") as stream:
        recipe = json.load(stream)
    if recipe["schema"] != 1 or set(recipe["target_sha256"]) != set(TARGETS):
        raise ValueError("Unexpected locator schema or target set")
    expected = {}
    for index, path_key in (("figure_source_index.csv", "source"), ("table_index.csv", "file")):
        with (root / "data_manifest" / index).open(encoding="utf-8-sig", newline="") as stream:
            expected.update({r[path_key]: r["sha256"] for r in csv.DictReader(stream) if r[path_key] in TARGETS})
    if expected != recipe["target_sha256"]:
        raise ValueError("The locator and frozen paper indexes disagree")
    return recipe

def wanted_inputs(root, recipe):
    index = {(r["sample"], r["filename"]): r for r in inventory(root / "data_manifest/geo_files.csv")}
    return {kind: index[(p["sample"], p["filename"])] for kind, p in recipe["inputs"].items()}

def csv_bytes(header, rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\r\n")
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue().encode("utf8")

def gz_bytes(target, raw):
    stream = io.BytesIO()
    with gzip.GzipFile(filename=Path(target).name[:-3], fileobj=stream, mode="wb", mtime=0, compresslevel=9) as z:
        z.write(raw)
        z.flush()
    return stream.getvalue()

def assemble(root, inputs, allow_fetch=False):
    import numpy as np
    import pandas as pd
    import pyarrow.parquet as pq
    recipe = read_locator(root)
    inputs = Path(inputs).resolve()
    frozen = recipe["target_sha256"]
    # Never replace a previously existing file with different bytes.
    for n in TARGETS:
        dest = root / n
        if dest.is_symlink() or root not in dest.resolve().parents:
            raise ValueError("Unsafe output path")
        if dest.exists() and sha(dest.read_bytes()) != frozen[n]:
            raise ValueError("Conflicting existing output: " + n)
    paths = {}
    for kind, row in wanted_inputs(root, recipe).items():
        acquire(row, inputs, allow_fetch)
        paths[kind] = inputs / row["sample"] / row["filename"]

    cols = ["x_centroid", "y_centroid"]
    mouse = pd.read_csv(paths["mouse_cells"], usecols=cols, float_precision="round_trip")[cols].to_numpy()
    with gzip.open(paths["human_cells"], "rb") as src:
        human = pq.read_table(io.BytesIO(src.read()), columns=cols).to_pandas()[cols].to_numpy()
    def fmt(a):
        return "%.15g" % float(a)
    def centers():
        for data, group, section in ((mouse, "mouse_cells", "M1"), (human, "human_cells", "H1")):
            if recipe["fig1b"][group] != "all deposited rows in file order":
                raise ValueError("Unsupported cell order")
            for x, y in data:
                yield [fmt(x), fmt(y), recipe["inputs"][group]["sample"], section]
    fmt1b = gz_bytes(TARGETS[0], csv_bytes(["x_um","y_um","sample","section"], centers()))

    spec = recipe["fig1c"]
    kind_of = {"centroid":"mouse_cells", "cell_boundary":"vertices", "transcript":"molecules"}
    selected = {k:set() for k in ("vertices","molecules")}
    for kind, group, ref, enc in spec["rows"]:
        if isinstance(ref, int) and kind_of[kind] in selected:
            selected[kind_of[kind]].add(ref)
    dis = {}
    for src_kind, col in (("vertices", ["vertex_x","vertex_y"]), ("molecules", ["x_location","y_location"])):
        needed = sorted(selected[src_kind])
        pos = 0
        offset = 0
        for block in pd.read_csv(paths[src_kind], usecols=col, float_precision="round_trip", chunksize=220000):
            end = offset + len(block)
            values = block[col].to_numpy()
            while pos < len(needed) and needed[pos] < end:
                ref = needed[pos]
                dis[src_kind, ref] = values[ref-offset]
                pos += 1
            offset = end
            if pos == len(needed):
                break
        if pos != len(needed):
            raise ValueError("A deposited row is missing")
    def field_rows():
        for kind, group, ref, enc in spec["rows"]:
            if isinstance(ref, int):
                src_kind = kind_of[kind]
                pair = mouse[ref] if src_kind == "mouse_cells" else dis[src_kind, ref]
                if enc == "float32":
                    pair = np.asarray(pair, dtype=np.float32)
                elif enc != "float64":
                    raise ValueError("Unknown source number format")
                x, y = (fmt(v) for v in pair)
            else:
                # These are the frozen virtual grid, frame and clipped border values.
                x, y = ref, enc
            row = dict(spec["constant_fields"], x_um=x, y_um=y, object=kind, group=group)
            yield [row[k] for k in spec["header"]]
    fmt1c = gz_bytes(TARGETS[1], csv_bytes(spec["header"], field_rows()))

    spec_a = recipe["annotations"]
    with gzip.open(paths["annotation_dictionary"], "rt", encoding="utf-8-sig", newline="") as src:
        annotations = {r["clusterID"]: r for r in csv.DictReader(src)}
    def table_rows():
        for vals in spec_a["project_rows"]:
            row = dict(zip(spec_a["project_columns"], vals))
            upstream = annotations[row["cluster_id"]]
            row.update(sample=spec_a["sample"], author_label=upstream["clusterName"], reported_frequency=upstream["Frequency"])
            yield [row[k] for k in spec_a["header"]]
    table = csv_bytes(spec_a["header"], table_rows())
    outputs = dict(zip(TARGETS, (fmt1b, fmt1c, table, table)))
    if any(sha(data) != frozen[n] for n, data in outputs.items()):
        raise ValueError("Assembled bytes differ from the frozen digest; no outputs written")
    for n, data in outputs.items():
        dest = root / n
        if not dest.exists():
            with tempfile.NamedTemporaryFile(dir=dest.parent, suffix=".partial", delete=False) as tmp:
                tmp.write(data)
                tmpname = Path(tmp.name)
            try:
                if dest.exists() and sha(dest.read_bytes()) != frozen[n]:
                    raise ValueError("Output changed during preparation")
                if not dest.exists():
                    tmpname.replace(dest)
            finally:
                tmpname.unlink(missing_ok=True)
        print(frozen[n], n)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=ROOT / "public_data",
                        help="Deposited files arranged as <input folder>/<GSM>/<official filename>")
    parser.add_argument("--list-inputs", action="store_true", help="List the five official inputs without downloading")
    parser.add_argument("--fetch", action="store_true", help="Explicitly obtain missing inputs from GEO; existing inputs are verified")
    args = parser.parse_args()
    if args.list_inputs:
        for r in wanted_inputs(ROOT, read_locator(ROOT)).values():
            print(r["sample"], r["filename"], r["download_sha256"], r["public_url"], sep="\t")
        return
    assemble(ROOT, args.inputs, args.fetch)

if __name__ == "__main__":
    main()

