#!/usr/bin/env python3
"""Add the closest reference hit (percent identity, overlap) for each OTU to MAP results.

Runs vsearch --usearch_global of every OTU consensus sequence against a reference FASTA and appends
'Top Hit' columns to the end of the 'By Sample' and 'By Replicate' tables, in the Excel results file
and in the TSV versions.

  python3 8-MAP_top_hits.py --ref REFERENCE.fasta --results_dir output/12S_170bp
  python3 8-MAP_top_hits.py --ref REFERENCE.fasta --xlsx "Metabarcoding Results - RUN_12S_170.xlsx"

New files go to <results folder>/Top_Hits/ unless --in_place is given. Needs python3, openpyxl and vsearch.
"""
import argparse
import csv
import glob
import os
import shutil
import subprocess
import sys
import tempfile

SHEETS = {"By Sample": "OTU_Consensus_Sequence", "By Replicate": "Run_OTU_Consensus_Sequence"}
RANKS = [("Kingdom", "kd"), ("Phylum", "p"), ("Class", "c"), ("Order", "o"),
         ("Family", "f"), ("Genus", "g"), ("Species", "s")]
COLS = ["Top Hit ID", "Top Hit %ID", "Top Hit Overlap (bp)", "Top Hit Query Coverage (%)",
        "Top Hit Mismatches", "Top Hit Gap Opens"] + [f"Top Hit {r}" for r, _ in RANKS]
WIDTHS = [30, 14, 20, 26, 20, 18] + [20] * len(RANKS)


def die(msg):
    sys.exit(f"ERROR: {msg}")


def find_inputs(args):
    xlsx, tsvs = args.xlsx, list(args.tsv or [])
    if args.results_dir:
        d = args.results_dir
        found = sorted(set(glob.glob(os.path.join(d, "Metabarcoding Results - *.xlsx"))
                           + glob.glob(os.path.join(d, "*", "Metabarcoding Results - *.xlsx"))))
        found = [f for f in found if os.sep + "Top_Hits" + os.sep not in f]
        if len(found) > 1:
            die("more than one results file under " + d + " (run once per marker folder):\n  " + "\n  ".join(found))
        if found and not xlsx:
            xlsx = found[0]
        for pat in ("Metabarcoding_Results_*_BySample.tsv", "Metabarcoding_Results_*_ByReplicate.tsv"):
            hits = sorted(set(glob.glob(os.path.join(d, pat)) + glob.glob(os.path.join(d, "*", pat))))
            tsvs += [h for h in hits if os.sep + "Top_Hits" + os.sep not in h and h not in tsvs]
    if not xlsx and not tsvs:
        die("no MAP results found (give --results_dir, --xlsx or --tsv).")
    return xlsx, tsvs


def tsv_sheet(path):
    if path.endswith("_BySample.tsv"):
        return "By Sample"
    if path.endswith("_ByReplicate.tsv"):
        return "By Replicate"
    die(f"{path}: name must end in _BySample.tsv or _ByReplicate.tsv")


def open_xlsx(path):
    import io
    import re
    import zipfile
    from openpyxl import load_workbook
    buf = io.BytesIO()
    with zipfile.ZipFile(path) as zin, zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zout:
        names = set(zin.namelist())
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename.endswith(".rels"):
                base = os.path.dirname(os.path.dirname(item.filename))   # rels in x/_rels/ point relative to x/

                def keep(m):
                    rel, target = m.group(0), m.group(1).decode()
                    if b'TargetMode="External"' in rel:
                        return rel
                    part = target.lstrip("/") if target.startswith("/") else os.path.normpath(os.path.join(base, target))
                    return rel if part in names else b""

                data = re.sub(rb'<Relationship [^>]*Target="([^"]+)"[^>]*/>', keep, data)
            zout.writestr(item, data)
    buf.seek(0)
    return load_workbook(buf)


def collect_otus(xlsx, tsvs):
    """OTU_ID -> run-wide consensus sequence, from every table given."""
    otus = {}

    def add(otu, seq, where):
        if otu in (None, "", "NA") or seq in (None, "", "NA"):
            return
        otu, seq = str(otu).strip(), str(seq).strip().upper()
        if otus.setdefault(otu, seq) != seq:
            die(f"{where}: {otu} has two different consensus sequences.")

    if xlsx:
        wb = open_xlsx(xlsx)
        for sheet, seqcol in SHEETS.items():
            if sheet not in wb.sheetnames:
                continue
            rows = wb[sheet].iter_rows(values_only=True)
            head = [str(h) if h is not None else "" for h in next(rows, [])]
            if "OTU_ID" not in head or seqcol not in head:
                die(f"{xlsx} / {sheet}: needs columns OTU_ID and {seqcol}.")
            i, j = head.index("OTU_ID"), head.index(seqcol)
            for r in rows:
                add(r[i], r[j], f"{os.path.basename(xlsx)} / {sheet}")
    for t in tsvs:
        seqcol = SHEETS[tsv_sheet(t)]
        with open(t, newline="") as fh:
            rows = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
            head = next(rows, [])
            if "OTU_ID" not in head or seqcol not in head:
                die(f"{t}: needs columns OTU_ID and {seqcol}.")
            i, j = head.index("OTU_ID"), head.index(seqcol)
            for r in rows:
                if len(r) > max(i, j):
                    add(r[i], r[j], os.path.basename(t))
    if not otus:
        die("no OTU sequences found in the results.")
    return otus


def parse_label(label):
    """'ID;tax=k:A,p:B,...;' -> (ID, {rank: name})"""
    ident, _, tax = label.partition(";tax=")
    ident = ident.split(";")[0]
    names = {}
    for item in tax.rstrip(";").split(";")[0].split(","):
        code, _, name = item.partition(":")
        for rank, codes in RANKS:
            if code.strip() and code.strip() in codes and name:
                names[rank] = name.strip()
    return ident, names


def run_vsearch(otus, args, workdir):
    qry = os.path.join(workdir, "top_hit_queries.fasta")
    out = os.path.join(workdir, "top_hit_vsearch.tsv")
    with open(qry, "w") as fh:
        for otu, seq in otus.items():
            fh.write(f">{otu}\n{seq}\n")
    cmd = [args.vsearch, "--usearch_global", qry, "--db", args.ref,
           "--userout", out, "--userfields", "query+target+id+mism+opens+qilo+qihi+ql+tl",
           "--id", str(args.min_id), "--strand", "plus", "--maxhits", "1",
           "--maxaccepts", str(args.maxaccepts), "--maxrejects", str(args.maxrejects),
           "--minseqlength", "1", "--notrunclabels", "--threads", str(args.threads)]
    print("Running: " + " ".join(cmd), flush=True)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        die("vsearch failed:\n" + proc.stderr[-2000:])
    hits = {}
    with open(out) as fh:
        for line in fh:
            q, t, ident, mism, opens, qilo, qihi, ql, tl = line.rstrip("\n").split("\t")
            if q in hits:
                continue
            ref_id, names = parse_label(t)
            overlap = int(qihi) - int(qilo) + 1 if int(qihi) > 0 else 0
            cov = round(100 * overlap / int(ql), 1) if int(ql) > 0 else 0.0
            hits[q] = [ref_id, round(float(ident), 1), overlap, cov, int(mism), int(opens)] + \
                      [names.get(r, "") for r, _ in RANKS]
    return hits, out


def update_xlsx(src, dst, hits):
    from copy import copy
    from openpyxl.styles import Alignment
    from openpyxl.utils import get_column_letter
    centre = Alignment(horizontal="center")
    wb = open_xlsx(src)
    for sheet in SHEETS:
        if sheet not in wb.sheetnames:
            continue
        ws = wb[sheet]
        head = [c.value for c in ws[1]]
        while head and head[-1] is None:
            head.pop()
        otu_col = head.index("OTU_ID") + 1
        if COLS[0] in head:                      # re-run: overwrite our own columns
            first = head.index(COLS[0]) + 1
        else:
            first = len(head) + 1
        hstyle = ws.cell(1, len(head)) if head else None
        for k, name in enumerate(COLS):
            c = ws.cell(1, first + k, name)
            if hstyle is not None and hstyle.has_style:
                c.font, c.border, c.alignment, c.fill = copy(hstyle.font), copy(hstyle.border), copy(hstyle.alignment), copy(hstyle.fill)
            ws.column_dimensions[get_column_letter(first + k)].width = WIDTHS[k]
        for r in range(2, ws.max_row + 1):
            otu = ws.cell(r, otu_col).value
            vals = hits.get(str(otu).strip()) if otu is not None else None
            for k in range(len(COLS)):
                c = ws.cell(r, first + k, vals[k] if vals and vals[k] != "" else None)
                if 1 <= k <= 5:
                    c.alignment = centre
                    if k in (1, 3):
                        c.number_format = "0.0"
    wb.save(dst)


def update_tsv(src, dst, hits):
    cols = [c.replace(" ", "_") for c in COLS]
    with open(src, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    head = rows[0]
    first = head.index(cols[0]) if cols[0] in head else len(head)
    otu_i = head.index("OTU_ID")
    out = [head[:first] + cols]
    for r in rows[1:]:
        vals = hits.get(r[otu_i].strip()) if len(r) > otu_i else None
        out.append(r[:first] + [("NA" if not vals or vals[k] == "" else str(vals[k])) for k in range(len(cols))])
    with open(dst, "w", newline="") as fh:
        csv.writer(fh, delimiter="\t", quoting=csv.QUOTE_NONE, escapechar="\\", lineterminator="\n").writerows(out)


def mem_warning(ref):
    """vsearch indexes the FASTA in memory (about 4.5 x its size); warn if that looks like too much."""
    try:
        with open("/proc/meminfo") as fh:
            avail = next(int(l.split()[1]) * 1024 for l in fh if l.startswith("MemAvailable:"))
    except (OSError, StopIteration):
        return
    need = os.path.getsize(ref) * 9 // 2
    if need > avail * 0.85:
        print(f"WARNING: indexing {os.path.basename(ref)} needs about {need / 2**30:.1f} GB of memory and "
              f"{avail / 2**30:.1f} GB is available; vsearch may be stopped for lack of memory.", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True, help="reference FASTA (SINTAX headers give the taxonomy columns)")
    ap.add_argument("--results_dir", help="one marker's output folder, e.g. output/12S_170bp")
    ap.add_argument("--xlsx", help="a 'Metabarcoding Results - ....xlsx' file")
    ap.add_argument("--tsv", nargs="+", help="Metabarcoding_Results_*_BySample.tsv / _ByReplicate.tsv file(s)")
    ap.add_argument("--min_id", type=float, default=0.7, help="lowest identity (0-1) reported as a hit (default 0.7)")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--maxaccepts", type=int, default=32)
    ap.add_argument("--maxrejects", type=int, default=256)
    ap.add_argument("--vsearch", default="vsearch")
    ap.add_argument("--in_place", action="store_true", help="overwrite the results files (MAP uses this)")
    ap.add_argument("--out_dir", help="where new files go (default: <results folder>/Top_Hits)")
    ap.add_argument("--hits_table", help="also save the raw vsearch hit table here")
    args = ap.parse_args()

    if not 0 < args.min_id <= 1:
        die(f"--min_id must be between 0 and 1 (got {args.min_id}).")
    if not os.path.isfile(args.ref):
        die(f"reference not found: {args.ref}")
    if shutil.which(args.vsearch) is None and not os.path.isfile(args.vsearch):
        die(f"vsearch not found ({args.vsearch}).")

    mem_warning(args.ref)
    xlsx, tsvs = find_inputs(args)
    otus = collect_otus(xlsx, tsvs)
    print(f"{len(otus)} OTUs; searching {os.path.basename(args.ref)} (identity >= {args.min_id})", flush=True)

    with tempfile.TemporaryDirectory() as wd:
        hits, raw = run_vsearch(otus, args, wd)
        if args.hits_table:
            with open(args.hits_table, "w") as fo, open(raw) as fi:
                fo.write("query\ttarget\tid\tmismatches\tgap_opens\tquery_start\tquery_end\tquery_length\ttarget_length\n")
                shutil.copyfileobj(fi, fo)
        print(f"{len(hits)} of {len(otus)} OTUs have a hit at >= {args.min_id * 100:g}% identity", flush=True)

        if args.in_place:
            out_dir = None
        else:
            base = args.results_dir or os.path.dirname(os.path.abspath(xlsx or tsvs[0]))
            out_dir = args.out_dir or os.path.join(base, "Top_Hits")
            os.makedirs(out_dir, exist_ok=True)
        #### write every file to a temporary name first, so a failure leaves all results as they were
        done = []
        for f in ([xlsx] if xlsx else []) + tsvs:
            dst = f if out_dir is None else os.path.join(out_dir, os.path.basename(f))
            tmp = os.path.join(os.path.dirname(dst) or ".", ".tophit_tmp_" + os.path.basename(dst))
            try:
                (update_xlsx if f.endswith(".xlsx") else update_tsv)(f, tmp, hits)
            except Exception:
                for t_, _ in done + [(tmp, None)]:
                    if os.path.exists(t_):
                        os.remove(t_)
                raise
            done.append((tmp, dst))
        for tmp, dst in done:
            os.replace(tmp, dst)
            print("Wrote " + dst)

if __name__ == "__main__":
    main()
