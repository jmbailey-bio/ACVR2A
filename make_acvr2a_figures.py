"""Render four print figures directly from the exported study tables."""
from io import BytesIO
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from PIL import Image
from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "figures"
TEAL = "#087c73"
RUST = "#ae582e"
INK = "#233642"
NAVY = "#2c5282"
MOUSE = "#8c969e"
GRAY = "#52606c"
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": "#acb6bd",
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.axisbelow": True,
    "legend.frameon": False,
})


def read(name):
    return pd.read_csv(ROOT / name)


def caption(fig, title, note, name):
    fig.suptitle(title, x=0.02, y=0.985, ha="left", fontsize=14, fontweight="bold", color="#16343a")
    fig.text(0.5, 0.012, note, ha="center", va="bottom", color=GRAY, fontsize=8.5, linespacing=1.35)
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / name, dpi=300, facecolor="white")
    plt.close(fig)


def expression():
    contrasts = read("geo_acvr2a_contrasts.csv")
    genes = read("geo_acvr2a_genes.csv")
    d = read("geo_acvr2a_audit_results.csv").merge(genes, on="gene_ix").merge(
        contrasts[["contrast_id", "contrast_label"]], on="contrast_id"
    )
    focus = ["BMPR2", "SOX17", "ACVR2A"]
    panel_a = [
        (1, "Round 1 high flow", NAVY, "o"),
        (2, "Round 1 low flow", NAVY, "s"),
        (5, "Round 2 high flow", TEAL, "o"),
        (6, "Round 2 low flow", TEAL, "s"),
    ]
    panel_b = [
        (3, "Round 1", NAVY, "D"),
        (7, "Round 2", TEAL, "D"),
    ]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 6.6), sharex=False)
    fig.subplots_adjust(left=0.14, right=0.98, top=0.84, bottom=0.23, wspace=0.28)
    lows, highs = [], []

    def draw(ax, specs, title):
        offsets = np.linspace(-0.27, 0.27, len(specs)) if len(specs) > 2 else np.array([-0.11, 0.11])
        centers = np.arange(len(focus), dtype=float)
        for g_idx, gene in enumerate(focus):
            for off, (cid, _label, color, marker) in zip(offsets, specs):
                row = d[(d.contrast_id == cid) & (d.gene == gene)].iloc[0]
                y = centers[g_idx] + off
                ax.errorbar(
                    row.difference, y,
                    xerr=[[row.difference - row.ci_low], [row.ci_high - row.difference]],
                    fmt=marker, color=color, ecolor=color, capsize=2.4, ms=5.5, lw=1.15,
                )
                lows.append(row.ci_low)
                highs.append(row.ci_high)
        ax.axvline(0, lw=0.9, color=GRAY)
        ax.set_yticks(centers, focus)
        ax.set_ylim(-0.55, len(focus) - 0.45)
        ax.set_title(title, pad=8)
        ax.grid(axis="x", alpha=0.16)
        ax.invert_yaxis()

    draw(a, panel_a, "A.  Flow versus static")
    draw(b, panel_b, "B.  High flow versus low flow")
    span = max(abs(min(lows)), abs(max(highs)))
    limit = min(6, max(2, int(np.ceil(span + 0.15))))
    for ax in (a, b):
        ax.set_xlim(-limit, limit)
        ax.set_xticks(np.arange(-limit, limit + 1, 1 if limit <= 4 else 2))
        ax.set_xlabel("Paired difference, log₂ units", labelpad=8)
    a.plot([], [], "o", color=NAVY, label="Round 1 high flow")
    a.plot([], [], "s", color=NAVY, label="Round 1 low flow")
    a.plot([], [], "o", color=TEAL, label="Round 2 high flow")
    a.plot([], [], "s", color=TEAL, label="Round 2 low flow")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=8.2)
    b.plot([], [], "D", color=NAVY, label="Round 1")
    b.plot([], [], "D", color=TEAL, label="Round 2")
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=8.2)
    caption(
        fig,
        "Flow versus static, not shear magnitude",
        "Title-corrected HF-LP and LF-LP versus static, and HF-LP versus LF-LP. Bars are paired 95% t intervals. Nine donors in each round.",
        "figure2_endothelium.png",
    )


def associations():
    g = read("acvr2a_genetic_variants.csv")
    d = g[(g.record == "association") & (g.disease_id == "MONDO_0015924")].sort_values("score")
    fig, ax = plt.subplots(figsize=(11.4, 5.6))
    fig.subplots_adjust(left=0.16, right=0.96, top=0.82, bottom=0.16)
    y = np.arange(len(d))
    ax.barh(y, d.score, color=TEAL, height=0.68)
    ax.set_yticks(y, d.gene)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Direct-evidence association score")
    ax.set_title("Pulmonary arterial hypertension", pad=8)
    for i, v in enumerate(d.score):
        ax.text(v + 0.018, i, f"{v:.3f}", va="center", fontsize=8, clip_on=False)
    caption(
        fig,
        "Open Targets direct-evidence scores, 7 December 2026",
        "Scores use enableIndirect: false (Open Targets 26.09) for MONDO_0015924. They rank stored direct evidence. They are not probabilities that a drug will work.",
        "figure1_associations.png",
    )


def structures():
    summary = read("acvr2a_pdb_sasa_summary.csv")
    pockets = read("acvr2a_pdb_pocket_residues.csv")
    order = ["39NT", "39NU", "7U5P", "2GOO", "1LX5"]
    foot = summary[summary.sasa_mode == "receptor_footprint"].set_index("pdb").loc[order]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 5.5), gridspec_kw={"width_ratios": [1, 1.15]})
    fig.subplots_adjust(left=0.12, right=0.98, top=0.80, bottom=0.26, wspace=0.32)
    y = np.arange(len(order))
    colors = [NAVY if uni == "P27037" else MOUSE for uni in foot.receptor_uniprot]
    a.barh(y, foot.delta_sasa_960, color=colors, height=0.62)
    a.set_yticks(y, order)
    a.invert_yaxis()
    cap = 100 * np.ceil((foot.delta_sasa_960.max() * 1.12) / 100)
    a.set_xlim(0, cap)
    a.set_xticks(np.arange(0, cap + 1, 400 if cap > 1200 else 200))
    for i, v in enumerate(foot.delta_sasa_960):
        a.text(v + cap * 0.012, i, f"{v:.0f}", va="center", fontsize=8)
    a.set_xlabel("960-point footprint (Å²)")
    a.set_title("A.  Assembly 1 footprint", pad=10)
    a.legend(
        handles=[Patch(facecolor=NAVY, label="Human P27037"), Patch(facecolor=MOUSE, label="Mouse P27038")],
        loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=1, fontsize=8.5,
    )
    tri = pockets[pockets.triad == True]
    means = tri.groupby(["pdb", "uniprot_position"]).delta_sasa_960.mean().unstack("uniprot_position").loc[order]
    x = np.arange(len(order))
    width = 0.24
    for shift, pos, color, label in (
        (-width, 61, TEAL, "Phe61"),
        (0, 79, INK, "Trp79"),
        (width, 102, RUST, "Phe102"),
    ):
        b.bar(x + shift, means[pos], width=width, color=color, label=label)
    b.set_xticks(x, order)
    top = 20 * np.ceil((means.max().max() * 1.18) / 20)
    b.set_ylim(0, top)
    b.set_yticks(np.arange(0, top + 1, 20))
    b.set_ylabel("960-point residue burial (Å²)")
    b.set_title("B.  Hydrophobic triad", pad=10)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, fontsize=9)
    caption(
        fig,
        "Partner burial on the type II receptor ectodomain",
        "Panel A shows 960-point assembly-1 footprints (2GOO and 1LX5 include two receptor chains). Panel B shows per-chain means for Phe61, Trp79, and Phe102.",
        "figure3_pockets.png",
    )


def _draw(ax, smiles, ref, title):
    mol = Chem.MolFromSmiles(smiles)
    rdCoordGen.AddCoords(mol)
    extras = []
    if ref is not None:
        match = mol.GetSubstructMatch(ref)
        core = set(match)
        extras = [i for i in range(mol.GetNumAtoms()) if i not in core]
    drawer = Draw.rdMolDraw2D.MolDraw2DCairo(840, 680)
    opt = drawer.drawOptions()
    opt.padding = 0.04
    opt.additionalAtomLabelPadding = 0.05
    opt.bondLineWidth = 2.4
    opt.minFontSize = 14
    opt.maxFontSize = 20
    colors = {i: (0.78, 0.92, 0.90) for i in extras}
    if extras:
        Draw.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=extras, highlightAtomColors=colors)
    else:
        Draw.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
    ax.set_axis_off()
    ax.set_title(title, loc="center", fontsize=10, fontweight="bold", pad=4, color=INK)


def chemistry():
    d = read("acvr2a_compound_candidates.csv")
    sim = d[d.category == "Computational substitution"].sort_values("compound")
    parent = d[d.compound.eq("TAK")].iloc[0]
    fig = plt.figure(figsize=(11.6, 8.0))
    outer = fig.add_gridspec(2, 1, left=0.08, right=0.98, top=0.86, bottom=0.08, hspace=0.42, height_ratios=[0.85, 1.45])
    top = outer[0].subgridspec(1, 2, wspace=0.28)
    bot = outer[1].subgridspec(1, 3, wspace=0.08)
    sub = pd.concat([parent.to_frame().T, sim], ignore_index=True)
    x = np.arange(len(sub))
    labels = ["TAK", *[name.replace("ACVR2A-", "") for name in sim.compound]]
    ax = fig.add_subplot(top[0, 0])
    values = sub["cLogP"].astype(float).to_numpy()
    ax.scatter([x[0]], [values[0]], color=RUST, s=46, zorder=3, label="TAK (3Q4T)")
    ax.scatter(x[1:], values[1:], color=TEAL, s=46, zorder=3, label="ACVR2A-OPT-1–6")
    ax.set_ylim(2, 5)
    ax.set_yticks([2, 3, 4, 5])
    ax.set_xlim(-0.6, len(sub) - 0.4)
    ax.set_xticks(x, labels, fontsize=8)
    ax.set_ylabel("cLogP")
    ax.set_title("A.  Calculated lipophilicity", pad=8)
    ax.grid(axis="y", alpha=0.18)
    ax.legend(loc="upper center", bbox_to_anchor=(1.15, -0.22), ncol=2, fontsize=8.8)
    ax = fig.add_subplot(top[0, 1])
    values = sub["TPSA"].astype(float).to_numpy()
    ax.scatter([x[0]], [values[0]], color=RUST, s=46, zorder=3)
    ax.scatter(x[1:], values[1:], color=TEAL, s=46, zorder=3)
    ax.set_ylim(40, 140)
    ax.set_yticks([40, 60, 80, 100, 120, 140])
    ax.set_xlim(-0.6, len(sub) - 0.4)
    ax.set_xticks(x, labels, fontsize=8)
    ax.set_ylabel("TPSA (Å²)")
    ax.set_title("B.  Polar surface area", pad=8)
    ax.grid(axis="y", alpha=0.18)
    ref = Chem.MolFromSmiles(parent.smiles)
    rdCoordGen.AddCoords(ref)
    picks = [
        (parent, None, "C. TAK (3Q4T)"),
        (sim[sim.compound.eq("ACVR2A-OPT-1")].iloc[0], ref, "ACVR2A-OPT-1"),
        (sim[sim.compound.eq("ACVR2A-OPT-5")].iloc[0], ref, "ACVR2A-OPT-5"),
    ]
    for j, (row, core, title) in enumerate(picks):
        ax = fig.add_subplot(bot[0, j])
        _draw(ax, row.smiles, core, title)
    caption(
        fig,
        "Substitutions on the dorsomorphin piperidine",
        "TAK is dorsomorphin in PDB 3Q4T. Teal atoms were added at PDB CCD C3 (IUPAC C4, para to N). The six analogs are achiral.",
        "figure4_chemistry.png",
    )


if __name__ == "__main__":
    for stale in ("figure1_endothelium.png", "figure2_associations.png", "figure2_faers.png"):
        path = OUT / stale
        if path.exists():
            path.unlink()
    associations()
    expression()
    structures()
    chemistry()
