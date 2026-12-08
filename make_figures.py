"""Draw the manuscript figures from benchmark_output.

Run after benchmark_gag_pdb.py:
    py -3.14 make_figures.py
Output: figures/Figure1_workflow.png, Figure2_structures.png, Figure3_benchmark.png (also .pdf)
"""
import argparse, glob, json, os
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})
MAGENTA, GREY, BLUE, TEAL, ORANGE, GREEN = "#C2185B", "#8E8E8E", "#1F5FA8", "#1B8A7A", "#E08A1E", "#5B9B3A"
ELEMENT = {"C": "#9AA0A6", "N": "#2F5FD0", "O": "#D62828", "S": "#E6B800", "P": "#E08A1E"}
ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
AA_ORDER = ["ARG", "LYS", "HIS", "SER", "THR", "ASN", "GLN", "TYR", "TRP", "GLY", "ALA", "VAL", "LEU", "ILE",
            "PRO", "PHE", "MET", "CYS", "ASP", "GLU"]


def save(fig, folder, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(folder, f"{name}.{ext}"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def panel_letter(ax, letter):
    ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=14, fontweight="bold", va="bottom", ha="right")


def load(out):
    recs = []
    for path in sorted(glob.glob(os.path.join(out, "entries", "*", "entry.json"))):
        recs.append(json.load(open(path)))
    return [r for r in recs if not r.get("error")]


def figure_workflow(folder):
    fig, ax = plt.subplots(figsize=(7.2, 8.6))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 24)
    ax.axis("off")
    groups = [
        ("A", "Input and GAG detection", BLUE, 20.2, [
            "PDB ID, uploaded file or sequence",
            "Read protein and hetero atoms (model 1)",
            "Match residue codes to curated GAG list",
            "Ambiguous sugars: keep only if bonded to a GAG residue",
            "Unknown codes: look up in RCSB chemical dictionary"]),
        ("B", "Contacts and functional unit", TEAL, 13.6, [
            "Atom pairs within 3.2 to 3.5 A of a GAG sugar",
            "Merge to residue contacts (closest pair)",
            "Pick protein chain with most contacting residues",
            "Pair it with its most touched GAG chain"]),
        ("C", "Pattern scans", ORANGE, 7.9, [
            "Cardin-Weintraub XBBXBX and XBBBXXBX",
            "Basic clusters, CPC clip, Hileman turn, vWF",
            "Margalit 20 A spacing, Cheng clamp",
            "Pattern hits compared with contacting residues"]),
        ("D", "Outputs", MAGENTA, 2.6, [
            "Report, contact CSV, interaction-region PDB",
            "Interactive 3D viewer (JSmol) and web app",
            "Optional PLIP cross-check"]),
    ]
    top = 23.5
    edges = []
    for letter, title, color, _, steps in groups:
        h = 1.2 + 1.05 * len(steps)
        ax.add_patch(FancyBboxPatch((0.4, top - h), 9.2, h, boxstyle="round,pad=0.05,rounding_size=0.25",
                                    fc=color, ec="none", alpha=0.12))
        ax.text(0.7, top - 0.15, letter, fontsize=15, fontweight="bold", color=color, va="top")
        ax.text(1.5, top - 0.2, title, fontsize=11, fontweight="bold", color=color, va="top")
        for i, step in enumerate(steps):
            y = top - 1.5 - i * 1.05
            ax.text(1.0, y, f"{i + 1}", fontsize=8, color="white", ha="center", va="center",
                    bbox=dict(boxstyle="circle,pad=0.25", fc=color, ec="none"))
            ax.text(1.5, y, step, fontsize=9, va="center")
        edges.append((top, top - h))
        top -= h + 0.9
    for (_, bottom), (nxt_top, _) in zip(edges[:-1], edges[1:]):
        ax.add_patch(FancyArrowPatch((5, bottom - 0.05), (5, nxt_top + 0.05), arrowstyle="-|>",
                                     mutation_scale=14, color="#444", lw=1.5))
    ax.set_ylim(top + 0.5, 24)
    save(fig, folder, "Figure1_workflow")


def read_region(path):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            name, res, chain = line[12:16].strip(), line[17:20].strip(), line[21]
            try:
                seq = int(line[22:26])
            except ValueError:
                continue
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            el = (line[76:78].strip() or name[0]).upper()
            atoms.append(dict(name=name, res=res, chain=chain, seq=seq, xyz=np.array(xyz), el=el,
                              gag=line.startswith("HETATM") and res not in ONE))
    return atoms


def draw_structure(ax, region_path, title, gag_chain):
    atoms = read_region(region_path)
    if not atoms:
        ax.axis("off")
        return
    xyz = np.array([a["xyz"] for a in atoms])
    centre = xyz.mean(axis=0)
    u, s, vt = np.linalg.svd(xyz - centre, full_matrices=False)
    proj = (xyz - centre) @ vt.T
    x, y, z = proj[:, 0], proj[:, 1], proj[:, 2]
    n = len(atoms)
    dist = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    order = np.argsort(z)
    for i in range(n):
        for j in range(i + 1, n):
            if dist[i, j] < 1.9 and (atoms[i]["res"], atoms[i]["seq"], atoms[i]["chain"]) == (
                    atoms[j]["res"], atoms[j]["seq"], atoms[j]["chain"]):
                gag = atoms[i]["gag"]
                shade = 0.55 + 0.45 * (z[i] + z[j] - 2 * z.min()) / (2 * (np.ptp(z) + 1e-9))
                ax.plot([x[i], x[j]], [y[i], y[j]], color=MAGENTA if gag else "#555555", lw=2.2 if gag else 1.6,
                        alpha=min(shade, 1), solid_capstyle="round", zorder=1 + z[i] * 1e-3)
    for i in order:
        a = atoms[i]
        c = ELEMENT.get(a["el"], "#999999")
        if a["gag"] and a["el"] == "C":
            c = MAGENTA
        ax.scatter(x[i], y[i], s=22 if a["gag"] else 16, color=c, edgecolor="none", zorder=2 + z[i] * 1e-3)
    seen = {}
    for i, a in enumerate(atoms):
        if not a["gag"] and a["name"] == "CA":
            seen[(a["chain"], a["seq"])] = (x[i], y[i], a["res"])
    cx, cy = x.mean(), y.mean()
    for (chain, seq), (px, py, res) in seen.items():
        d = np.array([px - cx, py - cy])
        d = d / (np.linalg.norm(d) + 1e-9)
        ax.annotate(f"{ONE.get(res, res[:1])}{seq}", (px, py), xytext=(px + d[0] * 2.2, py + d[1] * 2.2),
                    fontsize=7.5, ha="center", va="center", color="#111",
                    arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.5))
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=8, loc="left", pad=10)


def figure_structures(recs, out, folder, n=4):
    ranked = sorted((r for r in recs if r.get("gag_found") and r.get("unit_residues", 0) >= 4),
                    key=lambda r: (r["source"] != "literature", -r["unit_residues"]))
    picks = ranked[:n]
    if not picks:
        return False
    cols = 2
    rows = int(np.ceil(len(picks) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(7.2, 3.6 * rows), squeeze=False)
    for ax in axes.ravel():
        ax.axis("off")
    for k, (ax, r) in enumerate(zip(axes.ravel(), picks)):
        folder_e = os.path.join(out, "entries", r["pdb"])
        found = glob.glob(os.path.join(folder_e, "*_interaction_region.pdb"))
        if not found:
            continue
        codes = ", ".join(f"{c}" for c in list(r["sugar_codes"])[:3])
        draw_structure(ax, found[0], f"{r['pdb']}: {r['unit_residues']} contact residues\nchain {r['unit_chain']} + GAG chain {r['gag_chain']} ({codes})", r["gag_chain"])
        panel_letter(ax, "ABCDEFGH"[k])
    handles = [plt.Line2D([], [], marker="o", ls="", color=MAGENTA, label="GAG carbon"),
               plt.Line2D([], [], marker="o", ls="", color=ELEMENT["C"], label="Protein carbon"),
               plt.Line2D([], [], marker="o", ls="", color=ELEMENT["N"], label="Nitrogen"),
               plt.Line2D([], [], marker="o", ls="", color=ELEMENT["O"], label="Oxygen"),
               plt.Line2D([], [], marker="o", ls="", color=ELEMENT["S"], label="Sulfur")]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    save(fig, folder, "Figure2_structures")
    return True


def figure_benchmark(recs, folder):
    hit = [r for r in recs if r.get("gag_found") and r.get("unit_residues")]
    fig, axes = plt.subplots(2, 3, figsize=(7.4, 5.6))
    a = axes.ravel()

    sources = [("literature", "Reference papers"), ("ccd_code", "GAG residue code"), ("keyword", "Keyword search")]
    xs, found, total = [], [], []
    for key, label in sources:
        g = [r for r in recs if r["source"] == key]
        if g:
            xs.append(label)
            total.append(len(g))
            found.append(sum(1 for r in g if r.get("gag_found")))
    a[0].bar(xs, total, color="#D9D9D9", label="Run")
    a[0].bar(xs, found, color=BLUE, label="GAG detected")
    a[0].set_ylabel("Entries")
    a[0].tick_params(axis="x", labelsize=7)
    a[0].set_xticks(range(len(xs)), [x.replace(" ", "\n", 1) for x in xs])
    a[0].set_ylim(0, max(total or [1]) * 1.3)
    a[0].legend(frameon=False, fontsize=7, loc="upper right")
    panel_letter(a[0], "A")

    counts = [r["unit_residues"] for r in hit]
    if counts:
        a[1].hist(counts, bins=range(0, max(counts) + 3, 2), color=TEAL, edgecolor="white")
        a[1].axvline(np.median(counts), color="#333", ls="--", lw=1)
        a[1].text(np.median(counts) + 0.5, a[1].get_ylim()[1] * 0.92, f"median {np.median(counts):g}", fontsize=7)
    a[1].set_xlabel("Contact residues per functional unit")
    a[1].set_ylabel("Entries")
    panel_letter(a[1], "B")

    contact, background = Counter(), Counter()
    for r in hit:
        contact.update(n for _, n in r["unit_contacts"])
        background.update(r["background"])
    tc, tb = sum(contact.values()), sum(background.values())
    if tc:
        enrich = {aa: (contact[aa] / tc) / max(background[aa] / tb, 1e-9) for aa in AA_ORDER if background[aa]}
        order = sorted(enrich, key=lambda k: -enrich[k])
        colors = [MAGENTA if aa in ("ARG", "LYS", "HIS") else GREY for aa in order]
        a[2].bar([ONE[o] for o in order], [enrich[o] for o in order], color=colors)
        a[2].axhline(1, color="#333", lw=0.8, ls="--")
    a[2].set_ylabel("Enrichment at the interface")
    a[2].set_xlabel("Amino acid")
    panel_letter(a[2], "C")

    names = [("cardin_weintraub", "Cardin-\nWeintraub"), ("basic_clusters", "Basic\ncluster"), ("turn", "Hileman\nturn"),
             ("vwf", "vWF"), ("margalit", "Margalit"), ("clamp", "Clamp"), ("cpc_clip", "CPC clip")]
    pct = [100 * sum(1 for r in hit if r.get(k)) / max(len(hit), 1) for k, _ in names]
    a[3].barh([n for _, n in names][::-1], pct[::-1], color=ORANGE)
    a[3].set_xlabel("Entries with a hit (%)")
    a[3].tick_params(axis="y", labelsize=7)
    panel_letter(a[3], "D")

    plip = [r["plip_shared"] / r["plip_total"] for r in hit if r.get("plip_total")]
    if plip:
        a[4].hist(plip, bins=np.linspace(0, 1, 11), color=GREEN, edgecolor="white")
        a[4].set_xlabel("Contacts also found by PLIP (fraction)")
        a[4].set_ylabel("Entries")
        a[4].text(0.02, 0.92, f"median {np.median(plip):.2f}\nn = {len(plip)}", transform=a[4].transAxes,
                  fontsize=7, va="top")
    else:
        a[4].text(0.5, 0.5, "PLIP not run", ha="center", va="center", transform=a[4].transAxes, color="#777")
        a[4].axis("off")
    panel_letter(a[4], "E")

    rec = [r["motif_recall"] for r in hit if r.get("motif_recall") is not None]
    prec = [r["motif_precision"] for r in hit if r.get("motif_precision") is not None]
    if rec:
        bp = a[5].boxplot([prec, rec], tick_labels=["Precision", "Recall"], patch_artist=True, widths=0.5,
                          medianprops=dict(color="#222"))
        for patch, c in zip(bp["boxes"], (BLUE, MAGENTA)):
            patch.set(facecolor=c, alpha=0.6)
        a[5].set_ylabel("Pattern hits vs real contacts")
        a[5].set_ylim(0, 1.02)
    panel_letter(a[5], "F")
    fig.tight_layout()
    save(fig, folder, "Figure3_benchmark")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="benchmark_output")
    ap.add_argument("--figs", default="figures")
    a = ap.parse_args()
    os.makedirs(a.figs, exist_ok=True)
    recs = load(a.out)
    print(f"{len(recs)} entries loaded")
    figure_workflow(a.figs)
    if recs:
        print("structures:", "ok" if figure_structures(recs, a.out, a.figs) else "no entry with 4+ contacts")
        figure_benchmark(recs, a.figs)
    print(f"Figures written to {a.figs}/")


if __name__ == "__main__":
    main()
