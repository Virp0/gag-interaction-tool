"""Run the GAG pipeline on GAG-containing PDB entries and summarise the results.

Run from the repository folder:
    py -3.14 benchmark_gag_pdb.py            # up to 600 entries
    py -3.14 benchmark_gag_pdb.py --max 3000 --jobs 6

Needs an internet connection. Entries come from the six reference papers plus RCSB searches
(GAG residue codes and GAG keywords). Finished entries are skipped on a re-run.
Output: benchmark_output/benchmark.csv, summary.txt, entries/<ID>/entry.json
"""
import argparse, csv, json, os, statistics, sys, urllib.request
import numpy as np
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed

LITERATURE = [
    "1J8I", "2JP1", "1F2L", "1MWP", "1TKN", "1B2T", "1U4L", "2NWG", "1TB6", "1FQ9", "1T8U", "3UAN", "4NDZ",
    "1XMN", "3B9F", "1E0F", "1JMO", "2B5T", "1SR5", "1T1F", "1AZX", "1E03", "1NQ9", "2GD4", "3EVJ",
    "1RG8", "1BFF", "1QQK", "1IHK", "4CJM", "2AXM", "1BFB", "2YD2", "1LOH", "1LXK", "1OFL",
]
KEYWORDS = ["heparin", "heparan sulfate", "chondroitin sulfate", "dermatan sulfate", "hyaluronan",
            "hyaluronic acid", "keratan sulfate", "glycosaminoglycan"]
PUBLISHED = {
    "1AZX": [11, 13, 46, 47, 114, 125, 129, 132], "1E03": [11, 13, 46, 47, 114, 125, 129, 132],
    "1XMN": [93, 101, 126, 165, 233, 236, 240], "1FQ9": [27, 120],
}
SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
PATTERNS = ["cardin_weintraub", "basic_clusters", "turn", "vwf", "clamp", "margalit", "cpc_clip"]
CSV_FIELDS = ["pdb", "source", "gag_found", "gag_sugars", "sugar_codes", "contact_residues", "unit_residues",
              "unit_chain", "gag_chain", "published_recall", "plip_shared", "plip_total", "motif_precision",
              "motif_recall"] + PATTERNS + ["error"]


SEARCH_OK = []


def rcsb_search(node):
    body = {"query": node, "return_type": "entry", "request_options": {"return_all_hits": True}}
    req = urllib.request.Request(SEARCH_URL, json.dumps(body).encode(), {"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            text = resp.read().decode()
    except Exception as e:
        print(f"  search failed: {e}", file=sys.stderr)
        return []
    SEARCH_OK.append(1)
    return [h["identifier"].upper() for h in json.loads(text).get("result_set", [])] if text else []


def find_ids():
    from gag_pipeline.gag_detector import UNAMBIGUOUS_GAG_CODES
    codes = sorted(UNAMBIGUOUS_GAG_CODES)
    ordered, source = [], {}

    def add(ids, label):
        for i in sorted(set(ids)):
            if i not in source:
                source[i] = label
                ordered.append(i)

    add(LITERATURE, "literature")
    print("RCSB search: GAG residue codes")
    for attribute in ("rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                      "rcsb_branched_entity_container_identifiers.chem_comp_monomers"):
        node = {"type": "terminal", "service": "text",
                "parameters": {"attribute": attribute, "operator": "in", "value": codes}}
        hits = rcsb_search(node)
        print(f"  {attribute.split('.')[0]}: {len(hits)} entries")
        add(hits, "ccd_code")
    print("RCSB search: keywords")
    for word in KEYWORDS:
        hits = rcsb_search({"type": "terminal", "service": "full_text", "parameters": {"value": word}})
        print(f"  {word}: {len(hits)} entries")
        add(hits, "keyword")
    return ordered, source


def analyze_entry(pid, out_root, cutoff, plip, source, local_file=None):
    from gag_pipeline import pdb_parser, residue_contacts
    from gag_pipeline.main import run_pipeline
    out = os.path.join(out_root, "entries", pid)
    marker = os.path.join(out, "entry.json")
    if os.path.exists(marker):
        return json.load(open(marker))
    rec = {"pdb": pid, "source": source, "error": ""}
    try:
        r = run_pipeline(pid, out, cutoff=cutoff, local_file=local_file, run_plip=plip,
                         include_documentation=False)
        structure = pdb_parser.parse_pdb(r["structure_path"])
    except Exception as e:
        rec["error"] = str(e)[:200]
        return rec
    rcs = r["residue_contacts"]
    unit_chain, gag_chain = residue_contacts.pick_functional_unit(rcs)
    sugars = r["gag_molecules"]
    unit = sorted({(rc.protein_res_seq, rc.protein_res_name) for rc in rcs if rc.protein_chain_id == unit_chain})
    background = Counter()
    seen = set()
    for a in structure.protein_atoms:
        key = (a.chain_id, a.res_seq, a.icode)
        if a.chain_id == unit_chain and key not in seen:
            seen.add(key)
            background[a.res_name] += 1
    kinds = Counter(m.kind for m in r["extra_motifs"])
    s = r["seq_vs_struct"]
    rec.update(
        gag_found=bool(sugars), gag_sugars=len(sugars), sugar_codes=dict(Counter(g.res_name for g in sugars)),
        contact_residues=len({(rc.protein_chain_id, rc.protein_res_seq) for rc in rcs}),
        unit_chain=unit_chain or "", gag_chain=gag_chain or "", unit_contacts=unit,
        unit_residues=len(unit), background=dict(background),
        gag_atoms=[[a.name, a.element, g.res_name, a.x, a.y, a.z]
                   for g in sugars if g.chain_id == gag_chain for a in g.atoms],
        structure_file=os.path.relpath(r["structure_path"], out_root),
        cardin_weintraub=len(r["motif_matches"]), basic_clusters=len(r["basic_clusters"]),
        cpc_clip=len(r["cpc_matches"]), turn=kinds.get("TURN", 0), vwf=kinds.get("vWF", 0),
        clamp=kinds.get("CLAMP", 0), margalit=kinds.get("MARGALIT", 0),
        motif_precision=s.get("precision") if unit else None, motif_recall=s.get("recall") if unit else None,
    )
    if r.get("plip"):
        rec.update(plip_shared=r["plip"]["both"], plip_total=r["plip"]["ours"])
    wanted = PUBLISHED.get(pid)
    if wanted and unit:
        rec["published_recall"] = len({n for n, _ in unit} & set(wanted)) / len(wanted)
    json.dump(rec, open(marker, "w"))
    return rec


def csv_row(rec):
    row = {k: rec.get(k, "") for k in CSV_FIELDS}
    row["sugar_codes"] = " ".join(f"{k}x{v}" for k, v in (rec.get("sugar_codes") or {}).items())
    for k in ("motif_precision", "motif_recall", "published_recall"):
        if row[k] not in ("", None):
            row[k] = f"{row[k]:.2f}"
    return row


def summarise(records):
    ok = [r for r in records if not r["error"]]
    lines = [f"Entries run: {len(records)}   failed: {len(records) - len(ok)}"]
    by_source = Counter(r["source"] for r in records)
    lines.append("By source: " + ", ".join(f"{k} {v}" for k, v in by_source.items()))
    for src in ("literature", "ccd_code", "keyword"):
        group = [r for r in ok if r["source"] == src]
        if group:
            lines.append(f"GAG detected, {src}: {sum(1 for r in group if r['gag_found'])} of {len(group)}")
    hit = [r for r in ok if r["gag_found"] and r["unit_residues"]]
    lines.append(f"Entries with a GAG and at least one contact: {len(hit)}")

    def stat(label, values):
        if values:
            q1, q3 = np.percentile(values, [25, 75])
            lines.append(f"{label}: median {statistics.median(values):.3g}, IQR {q1:.3g}-{q3:.3g}, "
                         f"range {min(values):.3g}-{max(values):.3g} (n={len(values)})")

    stat("GAG sugars per entry", [r["gag_sugars"] for r in hit])
    stat("Contact residues, functional unit", [r["unit_residues"] for r in hit])
    stat("Pattern precision", [r["motif_precision"] for r in hit if r["motif_precision"] is not None])
    stat("Pattern recall", [r["motif_recall"] for r in hit if r["motif_recall"] is not None])
    pr = [(r["motif_precision"] or 0, r["motif_recall"] or 0) for r in hit]
    stat("Pattern F1", [2 * p * q / (p + q) if p + q else 0 for p, q in pr])
    lines.append(f"Entries with pattern recall of 0: {sum(1 for _, q in pr if q == 0)} of {len(pr)}")
    lines.append(f"Entries with pattern recall of at least 0.5: {sum(1 for _, q in pr if q >= 0.5)} of {len(pr)}")
    plip = [r["plip_shared"] / r["plip_total"] for r in hit if r.get("plip_total")]
    stat("Share of contacts also found by PLIP", plip)
    for p in PATTERNS:
        n = sum(1 for r in hit if r[p])
        lines.append(f"Entries with at least one {p} hit: {n} ({100 * n / max(len(hit), 1):.0f}%)")
    contact, background = Counter(), Counter()
    for r in hit:
        contact.update(n for _, n in r["unit_contacts"])
        background.update(r["background"])
    total_c, total_b = sum(contact.values()), sum(background.values())
    if total_c:
        lines.append("Contact residue share vs chain share (enrichment):")
        for aa, n in contact.most_common(8):
            lines.append(f"  {aa}: {100 * n / total_c:.1f}% of contacts, {100 * background[aa] / total_b:.1f}% of chain "
                         f"({(n / total_c) / max(background[aa] / total_b, 1e-9):.1f}x)")
        basic = sum(contact[a] for a in ("ARG", "LYS", "HIS"))
        lines.append(f"Arg + Lys + His: {100 * basic / total_c:.0f}% of contacting residues, "
                     f"{100 * sum(background[a] for a in ('ARG', 'LYS', 'HIS')) / total_b:.0f}% of chain residues")
    pub = [r for r in ok if r.get("published_recall") not in (None, "")]
    for r in pub:
        lines.append(f"Published residues found, {r['pdb']}: {r['published_recall']:.2f}")
    lines.append("No GAG found: " + ", ".join(r["pdb"] for r in ok if not r["gag_found"]))
    lines.append("Failed: " + ", ".join(r["pdb"] for r in records if r["error"]))
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="benchmark_output")
    ap.add_argument("--cutoff", type=float, default=3.5)
    ap.add_argument("--max", type=int, default=600, help="most entries to run")
    ap.add_argument("--jobs", type=int, default=4, help="parallel workers")
    ap.add_argument("--no-plip", action="store_true")
    ap.add_argument("--ids-file", help="text file with one PDB ID per line instead of the RCSB search")
    ap.add_argument("--local", action="append", default=[], help="ID=path, run a local file instead of downloading")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    plip = not a.no_plip
    if plip:
        from gag_pipeline import plip_check
        if not plip_check.plip_available():
            print("PLIP is not installed, running without it (pip install plip to add it)")
            plip = False
    ids_path = os.path.join(a.out, "ids.json")
    local = dict(x.split("=", 1) for x in a.local)
    if local:
        ids, source = list(local), {i: "literature" for i in local}
    elif a.ids_file:
        ids = [x.strip().upper() for x in open(a.ids_file) if x.strip()]
        source = {i: "literature" if i in LITERATURE else "keyword" for i in ids}
    elif os.path.exists(ids_path):
        saved = json.load(open(ids_path))
        ids, source = saved["ids"], saved["source"]
    else:
        ids, source = find_ids()
        if not SEARCH_OK:
            sys.exit("RCSB search could not be reached. Check the internet connection and run again.")
        json.dump({"ids": ids, "source": source}, open(ids_path, "w"))
    ids = ids[:a.max]
    print(f"Running {len(ids)} entries with {a.jobs} workers (PLIP {'on' if plip else 'off'})")
    records = {}
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        futures = {pool.submit(analyze_entry, i, a.out, a.cutoff, plip, source.get(i, "keyword"), local.get(i)): i for i in ids}
        for n, fut in enumerate(as_completed(futures), 1):
            pid = futures[fut]
            try:
                records[pid] = fut.result()
            except Exception as e:
                records[pid] = {"pdb": pid, "source": source.get(pid, "keyword"), "error": str(e)[:200]}
            rec = records[pid]
            state = rec["error"] or ("GAG" if rec.get("gag_found") else "no GAG")
            print(f"[{n}/{len(ids)}] {pid} {state}", flush=True)
    ordered = [records[i] for i in ids]
    with open(os.path.join(a.out, "benchmark.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        w.writeheader()
        w.writerows(csv_row(r) for r in ordered)
    text = summarise(ordered)
    open(os.path.join(a.out, "summary.txt"), "w").write(text + "\n")
    print("\n" + text)


if __name__ == "__main__":
    main()
