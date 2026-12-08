"""Compare the GAG pipeline with published results.

Run from the repository folder:
    py -3.14 benchmark_compare.py

A. Published binding residues from other groups: bFGF-heparin (Faham 1996, 1BFB and 1BFC) and the
   fibronectin heparin site (Sachchidanand 2002, as cited by Mottarella 2014, unbound structure 1FNH).
B. Mottarella 2014 (ClusPro heparin docking, J Chem Inf Model): the 13 bound/unbound pairs from their
   Tables 1 and 3. ClusPro docks a heparin probe onto the unbound protein and ranked the true site
   first in every pair. Here the contacts come from the bound structure and the pattern scans run on
   the unbound structure alone (no GAG), so both tools predict a site from the unbound protein.
C. Torrent 2012 (PLoS ONE): the CPC clip motif was reported in all PDB heparin-binding structures
   they examined. Measures how often the pipeline finds it in the bound structures above.
Output: compare_output/comparison.csv, summary.txt, Figure4_comparison, Figure5_residue_contacts
No other tool is run; only published numbers are used.
"""
import argparse, csv, os
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ONE2THREE = {"Arg": "ARG", "Lys": "LYS", "Asn": "ASN", "Gln": "GLN", "His": "HIS"}


def residues(text):
    out = set()
    for part in text.split(";"):
        name, nums = part.split(":")
        out.update((ONE2THREE[name.strip()], int(n)) for n in nums.split(","))
    return out


FAHAM = residues("Asn:28,102;Arg:121;Lys:27,126,136;Gln:135")
FIBRONECTIN = residues("Arg:98,99,101,115;Lys:117")
PUBLISHED = {
    ("1BFB", "bFGF + tetrasaccharide"): FAHAM,
    ("1BFC", "bFGF + hexasaccharide"): FAHAM,
}
PAIRS = [("1T8U", "1T8T"), ("3QMK", "3Q7L"), ("1GMN", "1NK1"), ("3DY0", "1LQ8"), ("1BFC", "1BFG"),
         ("1OJN", "1N7O"), ("1RWH", "1RWA"), ("1G5N", "2IE7"), ("3E7J", "2FUQ"), ("2HYU", "2HYW"),
         ("2BRS", "1H8U"), ("1BFB", "1BFG"), ("3IN9", "3IMN")]
TABLE1 = {"1T8U", "3QMK", "1GMN", "3DY0", "1BFC"}
FIELDS = ["comparison", "pdb", "unbound", "protein", "published_n", "found_n", "recall", "precision",
          "gag_found", "contact_residues", "predicted_residues", "overlap", "enrichment", "cpc_hit", "offset", "error"]
GREEN_ORANGE = ("#E08A1E", "#1F5FA8")


def per_chain(rcs):
    chains = {}
    for rc in rcs:
        chains.setdefault(rc.protein_chain_id, set()).add((rc.protein_res_name, rc.protein_res_seq))
    return chains


def chain_size(path, chain):
    from gag_pipeline import pdb_parser
    s = pdb_parser.parse_pdb(path)
    return len({a.res_seq for a in s.protein_atoms if a.chain_id == chain})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="compare_output")
    ap.add_argument("--local", action="append", default=[], help="ID=path, use a local file (tests)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    from gag_pipeline import motif_extra
    from gag_pipeline.main import run_pipeline
    local = dict(x.split("=", 1) for x in a.local)
    cache = {}

    def get(pid, with_plip=False):
        if pid not in cache:
            try:
                cache[pid] = run_pipeline(pid, os.path.join(a.out, pid), local_file=local.get(pid),
                                          run_plip=False, include_documentation=False)
            except Exception as e:
                cache[pid] = str(e)[:150]
        return cache[pid]

    rows, residue_plot = [], {}
    for (pid, protein), published in PUBLISHED.items():
        r = get(pid)
        row = dict(comparison="A_published_residues", pdb=pid, protein=protein, published_n=len(published))
        if isinstance(r, str):
            row["error"] = r
        else:
            chains = per_chain(r["residue_contacts"])
            best, off = set(), 0
            for shift in (0, -1, 1):
                shifted = {(n, k + shift) for n, k in published}
                for c in chains.values():
                    if len(c & shifted) > len(best & {(n, k + off) for n, k in published}) or not best:
                        best, off = c, shift
            hit = {(n, k) for n, k in published if (n, k + off) in best}
            row.update(found_n=len(hit), recall=len(hit) / len(published),
                       precision=len(hit) / len(best) if best else 0.0, gag_found=bool(r["gag_molecules"]),
                       contact_residues=len(best), offset=off)
        rows.append(row)
    r = get("1FNH")
    row = dict(comparison="A_published_residues", pdb="1FNH", protein="Fibronectin FN13 (pattern scan)",
               published_n=len(FIBRONECTIN))
    if isinstance(r, str):
        row["error"] = r
    else:
        kinds = [m for m in r["extra_motifs"] if m.kind in ("TURN", "vWF")]
        pred = motif_extra.motif_residue_set(r["motif_matches"], r["basic_clusters"], [], kinds)
        nums = {n for _, n in pred}
        hit = {k for _, k in FIBRONECTIN if k in nums}
        row.update(found_n=len(hit), recall=len(hit) / len(FIBRONECTIN), predicted_residues=len(nums),
                   precision=len(hit) / len(nums) if nums else 0.0, gag_found=False)
    rows.append(row)

    for bound, unbound in PAIRS:
        rb, ru = get(bound, True), get(unbound)
        row = dict(comparison="B_unbound_prediction", pdb=bound, unbound=unbound)
        if isinstance(rb, str) or isinstance(ru, str):
            row["error"] = rb if isinstance(rb, str) else ru
            rows.append(row)
            continue
        chain, _ = __import__("gag_pipeline.residue_contacts", fromlist=["x"]).pick_functional_unit(rb["residue_contacts"])
        truth = {rc.protein_res_seq for rc in rb["residue_contacts"] if rc.protein_chain_id == chain}
        kinds = [m for m in ru["extra_motifs"] if m.kind in ("TURN", "vWF")]
        predicted = motif_extra.motif_residue_set(ru["motif_matches"], ru["basic_clusters"], [], kinds)
        by_chain = {}
        for c, n in predicted:
            by_chain.setdefault(c, set()).add(n)
        uchain = max(by_chain, key=lambda c: len(by_chain[c] & truth), default=None)
        pred = by_chain.get(uchain, set())
        size = chain_size(ru["structure_path"], uchain) if uchain else 0
        overlap = pred & truth
        base = len(truth) / size if size else 0
        prec = len(overlap) / len(pred) if pred else 0.0
        row.update(cpc_hit=int(bool(rb["cpc_matches"])), gag_found=bool(rb["gag_molecules"]), contact_residues=len(truth), predicted_residues=len(pred),
                   overlap=len(overlap), recall=len(overlap) / len(truth) if truth else 0.0, precision=prec,
                   enrichment=prec / base if base else 0.0)
        rows.append(row)
        counts = Counter(c.protein_res_seq for c in rb["atom_contacts"] if c.protein_chain_id == chain)
        residue_plot[bound] = (counts, pred)

    with open(os.path.join(a.out, "comparison.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({f: (f"{r[f]:.2f}" if isinstance(r.get(f), float) else r.get(f, "")) for f in FIELDS})

    A = [r for r in rows if r["comparison"] == "A_published_residues" and not r.get("error")]
    B = [r for r in rows if r["comparison"] == "B_unbound_prediction" and not r.get("error")]
    L = ["A. Published binding residues (Faham 1996; Sachchidanand 2002)"]
    for r in A:
        L.append(f"  {r['pdb']} {r['protein']}: {r['found_n']} of {r['published_n']} found "
                 f"(recall {r['recall']:.2f}, precision {r['precision']:.2f})")
    L.append("B. Site from the unbound protein (Mottarella 2014 pairs; ClusPro ranked the true site first in all)")
    for r in B:
        L.append(f"  {r['pdb']} (unbound {r['unbound']}): {r['overlap']} of {r['contact_residues']} true residues "
                 f"in {r['predicted_residues']} predicted; precision {r['precision']:.2f}, "
                 f"{r['enrichment']:.1f}x over chance")
    if B:
        L.append(f"  Pairs better than chance: {sum(1 for r in B if r['enrichment'] > 1)} of {len(B)}; "
                 f"pairs with any overlap: {sum(1 for r in B if r['overlap'])} of {len(B)}; "
                 f"median recall {np.median([r['recall'] for r in B]):.2f}")
    cp = [r for r in B if r.get("cpc_hit") != ""]
    L.append("C. CPC clip motif (Torrent 2012: found in all heparin structures examined)")
    L.append(f"  Found by the pipeline in {sum(r['cpc_hit'] for r in cp)} of {len(cp)} bound structures")
    L.append("Errors: " + "; ".join(f"{r['pdb']} {r['error']}" for r in rows if r.get("error")))
    text = "\n".join(L)
    open(os.path.join(a.out, "summary.txt"), "w").write(text + "\n")
    print(text)

    def letter(ax, s):
        ax.text(-0.02, 1.04, s, transform=ax.transAxes, fontsize=14, fontweight="bold", ha="right")

    fig, ax = plt.subplots(1, 3, figsize=(8.4, 3.4), gridspec_kw={"width_ratios": [1.6, 2.2, 1.1]})
    if A:
        x = np.arange(len(A))
        ax[0].bar(x - 0.2, [r["recall"] for r in A], 0.4, color="#C2185B", label="Recall")
        ax[0].bar(x + 0.2, [r["precision"] for r in A], 0.4, color="#1F5FA8", label="Precision")
        ax[0].set_xticks(x, [r["pdb"] for r in A], fontsize=7)
        ax[0].set_ylim(0, 1.2)
        ax[0].set_ylabel("Versus published residues")
        ax[0].legend(frameon=False, fontsize=7, ncol=2, loc="upper center")
    letter(ax[0], "A")
    if B:
        x = np.arange(len(B))
        ax[1].bar(x, [r["enrichment"] for r in B], color=["#1B8A7A" if r["pdb"] in TABLE1 else "#8E8E8E" for r in B])
        ax[1].axhline(1, color="#333", ls="--", lw=0.8)
        ax[1].set_xticks(x, [r["pdb"] for r in B], rotation=60, fontsize=6.5)
        ax[1].set_ylabel("Site residues found,\nfold over chance")
        ax[1].text(0.98, 0.95, "teal: ClusPro Table 1 set", transform=ax[1].transAxes, ha="right", va="top", fontsize=7)
    letter(ax[1], "B")
    if B:
        k = sum(r["cpc_hit"] for r in B if r.get("cpc_hit") != "")
        n = len([r for r in B if r.get("cpc_hit") != ""])
        ax[2].bar(["Torrent\n2012", "This\ntool"], [100, 100 * k / max(n, 1)], color=["#8E8E8E", "#5B9B3A"])
        ax[2].set_ylabel("Structures with CPC clip (%)")
        ax[2].set_ylim(0, 115)
    letter(ax[2], "C")
    for s in ax:
        s.spines["top"].set_visible(False)
        s.spines["right"].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(a.out, f"Figure4_comparison.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)

    keys = [p for p in ("1T8U", "3QMK", "1GMN", "3DY0", "1BFC") if p in residue_plot]
    if keys:
        fig, axes = plt.subplots(len(keys), 1, figsize=(7.2, 1.7 * len(keys)), squeeze=False)
        for ax2, k in zip(axes.ravel(), keys):
            counts, pred = residue_plot[k]
            nums = sorted(counts)
            ax2.bar(range(len(nums)), [counts[n] for n in nums], color=GREEN_ORANGE[0])
            hit = [i for i, n in enumerate(nums) if n in pred]
            ax2.scatter(hit, [-0.06 * max(counts.values(), default=1)] * len(hit), marker="^", s=14,
                        color=GREEN_ORANGE[1], clip_on=False)
            ax2.set_xticks(range(len(nums)), [str(n) for n in nums], rotation=90, fontsize=5)
            ax2.set_ylabel(k, fontsize=8)
            ax2.spines["top"].set_visible(False)
            ax2.spines["right"].set_visible(False)
        handles = [plt.Rectangle((0, 0), 1, 1, color=GREEN_ORANGE[0]), plt.Line2D([], [], marker="^", ls="", color=GREEN_ORANGE[1])]
        fig.legend(handles, ["Atom contacts with the GAG (bound structure)", "Residue predicted from the unbound protein"],
                   loc="lower center", ncol=2, frameon=False, fontsize=7)
        fig.tight_layout(rect=(0, 0.04, 1, 1))
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(a.out, f"Figure5_residue_contacts.{ext}"), dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main()
