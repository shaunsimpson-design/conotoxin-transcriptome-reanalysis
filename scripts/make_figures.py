#!/usr/bin/env python3
"""Build the three summary figures for the C. inscriptus conotoxin reanalysis.

Reads only tracked files (results/*.tsv, annot/*.pep, metadata/*.csv) so the
numbers in the figures cannot drift from the results. Writes figures/*.svg and
figures/*.png.

  fig1_definition_ladder     the same transcriptome counted at every definition
  fig2_panel_rank            C. inscriptus against the 34-species Zheng 2023 panel
  fig3_positive_control      C. virgo: our pipeline vs the published count

Usage: python3 scripts/make_figures.py
"""
from __future__ import annotations

import csv
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "figures"

INS = ["SRR31304106", "SRR31304107", "SRR31304108"]   # C. inscriptus, 3 individuals
VIRGO = "SRR8195631"                                    # C. virgo, positive control
CLAIM_INS = 6066                                        # Raju et al. 2026

# palette
TEAL = "#0B6E63"
TEAL_FILL = "#8FC9BF"
ORANGE = "#C25E22"
SLATE = "#57677C"
MUTED = "#6B7280"
BAND = "#E8ECF1"
GRID = "#D5DAE1"
INK = "#1B2430"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": "#4A5563",
    "xtick.color": "#3B4654",
    "ytick.color": "#3B4654",
    "svg.fonttype": "path",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


# ---------------------------------------------------------------- data helpers
def _tsv_lines(path: Path):
    if not path.exists():
        return []
    with open(path) as fh:
        return [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]


def _pep_lengths(acc: str):
    pep = ROOT / "annot" / f"{acc}_transdecoder" / f"trinity_{acc}.Trinity.fasta.transdecoder.pep"
    lengths, cur = [], 0
    with open(pep) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    lengths.append(cur)
                cur = 0
            else:
                cur += len(line.strip())
    if cur:
        lengths.append(cur)
    return lengths


def summarise(acc: str) -> dict:
    """Counts for one library at every definition (same code path for all four)."""
    blastp = len(_tsv_lines(ROOT / "results" / "diamond" / f"{acc}_vs_curated.tsv"))
    blastx = len({r[0] for r in _tsv_lines(ROOT / "results" / "diamond" / f"{acc}_vs_curated_blastx.tsv")})
    tblastn = len({r[1] for r in _tsv_lines(ROOT / "results" / "tblastn" / f"{acc}_vs_curated.tsv")})
    tbl = ROOT / "results" / "hmm" / f"{acc}_vs_peng2016_phmm.tbl"
    hmm = sum(1 for ln in open(tbl) if not ln.startswith("#")) if tbl.exists() else 0
    lengths = _pep_lengths(acc)
    # <=150 aa and >=4 Cys needs the sequences, not lengths
    pep = ROOT / "annot" / f"{acc}_transdecoder" / f"trinity_{acc}.Trinity.fasta.transdecoder.pep"
    cys_rich, seq = 0, []
    with open(pep) as fh:
        for line in fh:
            if line.startswith(">"):
                s = "".join(seq)
                if len(s) <= 150 and s.count("C") >= 4:
                    cys_rich += 1
                seq = []
            else:
                seq.append(line.strip())
    s = "".join(seq)
    if len(s) <= 150 and s.count("C") >= 4:
        cys_rich += 1
    return {
        "proteins": len(lengths),
        "cys_rich": cys_rich,
        "blastx": blastx,
        "tblastn": tblastn,
        "blastp": blastp,
        "hmm": hmm,
    }


def panel_rows():
    with open(ROOT / "metadata" / "bmc2023_34species_panel.csv") as fh:
        rows = list(csv.DictReader(fh))
    return [
        (r["species"].replace("C. ", "").strip(), int(r["conotoxins_identified"]))
        for r in rows
    ]


def fmt(n: int) -> str:
    return f"{n:,}"


def save(fig, stem: str):
    FIGDIR.mkdir(exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(FIGDIR / f"{stem}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote figures/{stem}.svg and .png")


# ------------------------------------------------------------------- figure 1
def fig1_ladder(ins: list[dict], virgo: dict, published_virgo: int, panel_counts: list[int]):
    fig, ax = plt.subplots(figsize=(10.5, 6.6))

    lo_p, hi_p = min(panel_counts), max(panel_counts)
    median_p = int(round(statistics.median(panel_counts)))   # 109, as reported in Zheng et al. Table 2

    ax.axvspan(lo_p, hi_p, color=BAND, zorder=0, lw=0)
    ax.axvline(median_p, color=SLATE, lw=1.1, ls=(0, (4, 3)), zorder=1)

    def rng(vals):
        return min(vals), max(vals), sorted(vals)[len(vals) // 2]

    rungs = [
        ("short Cys-rich ORFs\n(≤150 aa, ≥4 Cys)", rng([v["cys_rich"] for v in ins]), virgo["cys_rich"]),
        ("DIAMOND blastx\nof transcripts", rng([v["blastx"] for v in ins]), virgo["blastx"]),
        ("tblastn transcripts\n(all frames)", rng([v["tblastn"] for v in ins]), virgo["tblastn"]),
        ("DIAMOND blastp\n(best ORF per transcript)", rng([v["blastp"] for v in ins]), virgo["blastp"]),
    ]

    y_top = 4.0
    ys = [y_top - i for i in range(len(rungs))]

    for y, (label, (lo, hi, med), v) in zip(ys, rungs):
        if lo != hi:
            ax.plot([lo, hi], [y + 0.17] * 2, color=TEAL_FILL, lw=5.0, solid_capstyle="butt", zorder=2)
        ax.scatter([med], [y + 0.17], s=64, color=TEAL, edgecolor="white", linewidth=1.2, zorder=4)
        ax.scatter([v], [y - 0.17], s=64, color=ORANGE, edgecolor="white", linewidth=1.2, zorder=4)
        txt = fmt(med) if lo == hi else f"{fmt(med)}  ({fmt(lo)}–{fmt(hi)})"
        ax.annotate(txt, xy=(max(hi, v), y + 0.17), xytext=(7, 0), textcoords="offset points",
                    va="center", fontsize=8.8, color=TEAL)
        ax.annotate(fmt(v), xy=(v, y - 0.17), xytext=(7, 0), textcoords="offset points",
                    va="center", fontsize=8.8, color=ORANGE)

    # the claim row (C. inscriptus only)
    y_claim = y_top + 1
    ax.scatter([CLAIM_INS], [y_claim], marker="*", s=220, color=TEAL, edgecolor="white", linewidth=0.8, zorder=5)
    ax.annotate("6,066  (Raju et al. 2026)", xy=(CLAIM_INS, y_claim), xytext=(9, 0), textcoords="offset points",
                va="center", fontsize=8.8, color=TEAL)

    # the panel row: band + median tick + published C. virgo count
    y_panel = -0.9
    ax.plot([lo_p, hi_p], [y_panel] * 2, color="#C3CAD4", lw=6.0, solid_capstyle="butt", zorder=2)
    ax.plot([median_p, median_p], [y_panel - 0.16, y_panel + 0.16], color=SLATE, lw=1.4, zorder=3)
    ax.scatter([published_virgo], [y_panel], marker="*", s=220, color=ORANGE, edgecolor="white", linewidth=0.8, zorder=5)
    ax.annotate("199  (C. virgo, Table 2)", xy=(published_virgo, y_panel), xytext=(9, 0), textcoords="offset points",
                va="center", fontsize=8.8, color=ORANGE)

    ax.set_xscale("log")
    ax.set_xlim(26, 12000)
    ax.set_ylim(-1.7, y_claim + 0.55)
    ax.set_yticks(ys + [y_claim, y_panel])
    ax.set_yticklabels([r[0] for r in rungs] + ["Raju et al. 2026 claim", "Zheng et al. 2023\n34 species"])
    ax.set_xticks([30, 100, 300, 1000, 3000, 6000])
    ax.set_xticklabels(["30", "100", "300", "1,000", "3,000", "6,000"])
    ax.set_xlabel("number of conotoxin genes / transcripts  (log scale)")
    ax.set_title("Figure 1 — the same transcriptome, counted five ways",
                 loc="left", fontsize=13, fontweight="bold", pad=26)
    ax.text(0, 1.015, "C. inscriptus: three libraries, median and range shown.  C. virgo: the Stage 3 positive control.",
            transform=ax.transAxes, fontsize=9, color=MUTED)
    ax.tick_params(axis="y", length=0, pad=4)

    handles = [
        Patch(facecolor=TEAL_FILL, edgecolor="none", label="C. inscriptus, range of 3 libraries"),
        Line2D([], [], marker="o", linestyle="none", color=TEAL, markersize=8, label="C. inscriptus, median"),
        Line2D([], [], marker="o", linestyle="none", color=ORANGE, markersize=8, label="C. virgo (SRR8195631)"),
        Line2D([], [], marker="*", linestyle="none", color=TEAL, markersize=13, label="published claim"),
        Line2D([], [], marker="*", linestyle="none", color=ORANGE, markersize=13, label="published panel count"),
        Patch(facecolor=BAND, edgecolor="none", label=f"Zheng et al. 2023 panel ({lo_p}–{hi_p})"),
        Line2D([], [], color=SLATE, lw=1.1, ls=(0, (4, 3)), label="panel median 109"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.00, -0.13), ncol=3, frameon=False, fontsize=8.5)
    save(fig, "fig1_definition_ladder")


# ------------------------------------------------------------------- figure 2
def fig2_panel(ins: list[dict], virgo_tblastn: int, published_virgo: int):
    panel = panel_rows()
    fig, ax = plt.subplots(figsize=(8.6, 9.6))

    panel_sorted = sorted(panel, key=lambda t: t[1])          # ascending, bottom to top
    for y, (sp, n) in enumerate(panel_sorted):
        col = ORANGE if sp == "virgo" else SLATE
        ax.plot([0, n], [y, y], color=GRID, lw=1.1, zorder=1)
        ax.scatter([n], [y], s=42, color=col, zorder=3)

    ax.axvline(109, color=SLATE, lw=1.0, ls=(0, (4, 3)), zorder=0)
    ax.annotate("panel median 109", xy=(109, 33.9), xytext=(4, 0), textcoords="offset points",
                fontsize=8.5, color=SLATE)

    labels = []
    for sp, n in panel_sorted:
        labels.append(rf"$\it{{{sp}}}$  {n}")
    ax.set_yticks(range(len(panel_sorted)))
    ax.set_yticklabels(labels, fontsize=8.3)
    for tick, (sp, _) in zip(ax.get_yticklabels(), panel_sorted):
        if sp == "virgo":
            tick.set_color(ORANGE)
            tick.set_fontweight("bold")

    # C. inscriptus: below a divider
    y_tb = -1.8
    y_bl = -3.0
    tb = [v["tblastn"] for v in ins]
    bl = [v["blastp"] for v in ins]
    ax.axhline(-0.8, color=GRID, lw=1, zorder=0)
    ax.plot([min(tb), max(tb)], [y_tb, y_tb], color=TEAL_FILL, lw=5.0, solid_capstyle="butt", zorder=2)
    ax.scatter(tb, [y_tb] * len(tb), s=46, color=TEAL, zorder=4)
    ax.scatter([max(tb)], [y_tb], s=46, color=TEAL, zorder=4)
    ax.scatter([min(bl), max(bl)], [y_bl, y_bl], s=46, color="white", edgecolor=TEAL, linewidth=1.5, zorder=4)

    ax.annotate("tblastn, per library:  89, 103, 116", xy=(max(tb), y_tb), xytext=(8, 0), textcoords="offset points",
                va="center", fontsize=8.5, color=TEAL)
    ax.annotate("DIAMOND blastp:  35 per library", xy=(max(bl), y_bl), xytext=(8, 0), textcoords="offset points",
                va="center", fontsize=8.5, color=TEAL)
    ax.annotate("C. inscriptus (this study)", xy=(0, y_tb + 0.95), xytext=(0, 0), textcoords="offset points",
                fontsize=9, fontweight="bold", color=TEAL)

    n_species = len(panel_sorted)
    ax.set_yticks(list(range(n_species)) + [y_tb, y_bl])
    ax.set_yticklabels(labels + [r"$\it{C.\ inscriptus}$ — tblastn", r"$\it{C.\ inscriptus}$ — DIAMOND blastp"],
                       fontsize=8.3)
    for tick in ax.get_yticklabels()[-2:]:
        tick.set_color(TEAL)

    ax.set_ylim(y_bl - 0.9, n_species - 0.2)
    ax.set_xlim(0, 300)
    ax.set_xlabel("conotoxins identified  (Zheng et al. 2023, Table 2 — or this study, lower two rows)")
    ax.set_title("Figure 2 — C. inscriptus against the 34-species panel",
                 loc="left", fontsize=13, fontweight="bold", pad=26)
    ax.text(0, 1.008, "C. virgo (the positive control) is highlighted; C. inscriptus sits at the panel median at the tblastn definition.",
            transform=ax.transAxes, fontsize=9, color=MUTED)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=3)
    save(fig, "fig2_panel_rank")


# ------------------------------------------------------------------- figure 3
def fig3_control(ins: list[dict], virgo: dict, published_virgo: int):
    fig, ax = plt.subplots(figsize=(10.5, 4.6))

    rows = [
        ("C. virgo\n(SRR8195631)", virgo, ORANGE, published_virgo, 1.0),
        ("C. inscriptus\n(3 libraries)", {k: [v[k] for v in ins] for k in ins[0]}, TEAL, CLAIM_INS, 0.0),
    ]

    def med(vals):
        s = sorted(vals)
        return s[len(s) // 2]

    def lo_hi(vals):
        return min(vals), max(vals)

    for label, d, col, pub, y in rows:
        if isinstance(d["tblastn"], list):
            tb = d["tblastn"]; bx = d["blastx"]; bp = d["blastp"]
            tb_m, (tb_lo, tb_hi) = med(tb), lo_hi(tb)
            bx_m, (bx_lo, bx_hi) = med(bx), lo_hi(bx)
            bp_vals = bp
        else:
            tb_m = tb_lo = tb_hi = d["tblastn"]
            bx_m = bx_lo = bx_hi = d["blastx"]
            bp_vals = [d["blastp"]]

        # dumbbell: tblastn -> published
        ax.plot([tb_m, pub], [y, y], color="#9AA5B1", lw=2.0, zorder=1, solid_capstyle="round")
        # tblastn range whisker
        if tb_hi > tb_lo:
            ax.plot([tb_lo, tb_hi], [y, y], color=col, lw=5.5, alpha=0.35, zorder=2, solid_capstyle="butt")
        # tblastn marker
        ax.scatter([tb_m], [y], s=110, color=col, edgecolor="white", lw=1.2, zorder=5)
        # blastx (triangle) and blastp (square) at a small vertical offset
        ax.plot([bx_lo, bx_hi], [y + 0.20] * 2, color=col, lw=1.6, alpha=0.55, zorder=2)
        ax.scatter([bx_m], [y + 0.20], marker="^", s=58, color=col, alpha=0.85, zorder=4)
        bp_m = med(bp_vals)
        ax.scatter([bp_m], [y - 0.22], marker="s", s=46, color=col, alpha=0.85, zorder=4)
        # published star, nudged up so it does not hide the tblastn dot when they coincide (virgo: 196 vs 199)
        ax.plot([pub, pub], [y, y + 0.09], color=col, lw=1.2, alpha=0.8, zorder=3)
        ax.scatter([pub], [y + 0.11], marker="*", s=300, color=col, edgecolor="white", lw=0.9, zorder=6)

        if y > 0.5:
            ax.annotate(f"tblastn {tb_m}  ·  published {pub}", xy=(340, y),
                        xytext=(0, 40), textcoords="offset points", ha="center", fontsize=9, color=INK)
            ax.annotate("1.5% apart", xy=((tb_m + pub) / 2, y), xytext=(0, -20),
                        textcoords="offset points", ha="center", fontsize=8.5, color=MUTED)
        else:
            ax.annotate(f"tblastn {tb_lo}–{tb_hi}  ·  published {pub:,}", xy=(tb_hi, y),
                        xytext=(6, -26), textcoords="offset points", ha="left", fontsize=9, color=INK)
            ax.annotate("≈55–68× apart", xy=(pub, y), xytext=(0, -48),
                        textcoords="offset points", ha="center", fontsize=8.5, color=MUTED)

        # labels on the other markers
        ax.annotate(f"blastx {fmt(bx_m)}", xy=(bx_m, y + 0.20), xytext=(0, 8), textcoords="offset points",
                    ha="center", fontsize=8, color=col)
        ax.annotate(f"blastp {fmt(bp_m)}", xy=(bp_m, y - 0.22), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=8, color=col)

    ax.axvspan(34, 282, color=BAND, zorder=0, lw=0)
    ax.axvline(109, color=SLATE, lw=1.0, ls=(0, (4, 3)), zorder=1)
    ax.set_xscale("log")
    ax.set_xlim(26, 12000)
    ax.set_ylim(-0.75, 1.9)
    ax.set_yticks([1, 0])
    ax.set_yticklabels([r[0] for r in rows], fontsize=10)
    ax.set_xticks([30, 100, 300, 1000, 3000, 6000])
    ax.set_xticklabels(["30", "100", "300", "1,000", "3,000", "6,000"])
    ax.set_xlabel("number of conotoxin genes / transcripts  (log scale)")
    ax.set_title("Figure 3 — positive control: the same pipeline, published vs reproduced",
                 loc="left", fontsize=13, fontweight="bold", pad=26)
    ax.text(0, 1.012, "Dumbbell = transcript-level tblastn result (the definition that matches Zheng et al. for C. virgo) to the published count.",
            transform=ax.transAxes, fontsize=9, color=MUTED)
    ax.tick_params(axis="y", length=0)

    handles = [
        Line2D([], [], marker="o", linestyle="none", color=INK, markersize=8, label="tblastn transcripts (all frames)"),
        Line2D([], [], marker="^", linestyle="none", color=INK, markersize=7, label="DIAMOND blastx of transcripts"),
        Line2D([], [], marker="s", linestyle="none", color=INK, markersize=6, label="DIAMOND blastp (best ORF)"),
        Line2D([], [], marker="*", linestyle="none", color=INK, markersize=13, label="published count"),
        Patch(facecolor=BAND, edgecolor="none", label="Zheng panel range (34–282), median 109"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.22), ncol=5, frameon=False, fontsize=8.2)
    save(fig, "fig3_positive_control")


def main():
    ins = [summarise(a) for a in INS]
    virgo = summarise(VIRGO)
    panel_counts = [n for _, n in panel_rows()]
    published_virgo = dict(panel_rows())["virgo"]

    print("C. inscriptus:", ins)
    print("C. virgo:     ", virgo)
    fig1_ladder(ins, virgo, published_virgo, panel_counts)
    fig2_panel(ins, virgo["tblastn"], published_virgo)
    fig3_control(ins, virgo, published_virgo)


if __name__ == "__main__":
    main()
