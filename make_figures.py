"""
Generate two SVG figures for the Harwell lab demo, from real CPM-normalized
GSE281480 bulk RNA-seq data (marker_expression.tsv):
1. shh_axis.svg — MSA marker genes, DMSO vs Shh-agonist (SAG) treated astrocytes
2. fgf_axis.svg — LSA marker genes, PBS vs FGF2 vs FGF10 treated astrocytes
"""
import csv
from pathlib import Path

OUT = Path(__file__).parent

rows = {}
with open(OUT / "marker_expression.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        rows[r["gene"]] = r

MSA_GENES = ["Slc6a11", "Ptch1", "Lrig1", "Agt", "Igsf1"]
LSA_GENES = ["Slc1a2", "Lhx2", "Mfge8", "Gnao1", "Zic4"]


def bar_chart(genes, conditions, colors, title, subtitle, note_lines, fname):
    n_genes = len(genes)
    n_cond = len(conditions)
    GROUP_W = 46 * n_cond + 22
    LEFT = 60
    TOP = 88
    PLOT_H = 260
    W = LEFT + n_genes * GROUP_W + 40
    H = TOP + PLOT_H + 150 + 16 * len(note_lines)

    all_vals = [float(rows[g][c]) for g in genes for c in conditions]
    vmax = max(all_vals) * 1.12

    def y_of(v):
        return TOP + PLOT_H - (v / vmax) * PLOT_H

    bars, labels, val_labels = "", "", ""
    for gi, gene in enumerate(genes):
        gx0 = LEFT + gi * GROUP_W
        bw = 34
        for ci, cond in enumerate(conditions):
            v = float(rows[gene][cond])
            x = gx0 + 12 + ci * bw
            y = y_of(v)
            h = TOP + PLOT_H - y
            bars += (f'<rect x="{x:.1f}" y="{y:.1f}" width="{bw-6}" height="{h:.1f}" '
                     f'fill="{colors[ci]}" rx="1.5"/>')
            val_labels += (f'<text x="{x + (bw-6)/2:.1f}" y="{y-4:.1f}" text-anchor="middle" '
                            f'font-size="8" fill="#555">{v:.0f}</text>')
        gcx = gx0 + GROUP_W / 2
        labels += (f'<text x="{gcx:.1f}" y="{TOP+PLOT_H+18}" text-anchor="middle" '
                   f'font-size="11" font-weight="600" font-family="ui-monospace,Menlo,monospace" '
                   f'fill="#222">{gene}</text>')

    # axis
    axis = (f'<line x1="{LEFT}" y1="{TOP}" x2="{LEFT}" y2="{TOP+PLOT_H}" stroke="#ccc"/>'
            f'<line x1="{LEFT}" y1="{TOP+PLOT_H}" x2="{LEFT + n_genes*GROUP_W}" y2="{TOP+PLOT_H}" stroke="#999"/>'
            f'<text x="{LEFT-8}" y="{TOP+4}" text-anchor="end" font-size="8.5" fill="#888">{vmax:.0f}</text>'
            f'<text x="{LEFT-8}" y="{TOP+PLOT_H+4}" text-anchor="end" font-size="8.5" fill="#888">0</text>'
            f'<text x="{18}" y="{TOP+PLOT_H/2}" text-anchor="middle" font-size="9.5" fill="#666" '
            f'transform="rotate(-90 18 {TOP+PLOT_H/2})">CPM (mean)</text>')

    # legend
    legend = ""
    lx = LEFT
    for ci, cond in enumerate(conditions):
        legend += (f'<rect x="{lx}" y="{TOP-24}" width="10" height="10" fill="{colors[ci]}" rx="2"/>'
                   f'<text x="{lx+14}" y="{TOP-15}" font-size="9.5" fill="#444">{cond}</text>')
        lx += 18 + len(cond) * 6 + 18

    notes = ""
    ny = TOP + PLOT_H + 44
    box_h = 18 + 15 * len(note_lines)
    notes += f'<rect x="{LEFT}" y="{ny-16}" width="{n_genes*GROUP_W-10}" height="{box_h}" fill="#f6f6f4" rx="4"/>'
    for i, line in enumerate(note_lines):
        notes += f'<text x="{LEFT+10}" y="{ny+i*15}" font-size="9.5" fill="#444">{line}</text>'

    svg = f"""<svg viewBox="0 0 {W} {H}" xmlns="http://www.w3.org/2000/svg"
     style="font-family:-apple-system,system-ui,sans-serif; background:white;">
  <text x="{W//2}" y="22" text-anchor="middle" font-size="13" font-weight="600" fill="#222">{title}</text>
  <text x="{W//2}" y="38" text-anchor="middle" font-size="10" fill="#666">{subtitle}</text>
  {legend}
  {axis}
  {bars}
  {val_labels}
  {labels}
  {notes}
</svg>"""
    with open(OUT / fname, "w") as f:
        f.write(svg)
    print(f"Wrote {fname}")


shh_fc = float(rows["Ptch1"]["Shh"]) / float(rows["Ptch1"]["DMSO"])
bar_chart(
    MSA_GENES, ["DMSO", "Shh"], ["#b0b0b0", "#c0392b"],
    "Shh Signaling Drives Medial Septal Astrocyte (MSA) Identity",
    "GSE281480 · immunopanned cortical astrocytes · CPM, mean of 3 replicates per condition",
    [f"Ptch1 (direct Shh pathway readout) rises {shh_fc:.1f}× with SAG treatment — confirms the",
     "perturbation worked. Slc6a11 and Lrig1 (MSA identity markers) also rise; Agt and Igsf1 do not —",
     "Shh alone reproduces part, not all, of the medial septal astrocyte transcriptional program."],
    "shh_axis.svg",
)

bar_chart(
    LSA_GENES, ["PBS", "FGF2", "FGF10"], ["#b0b0b0", "#2980b9", "#16a085"],
    "FGF Signaling Alone Does Not Reproduce Lateral Septal Astrocyte (LSA) Identity",
    "GSE281480 · immunopanned cortical astrocytes · CPM, mean of 3–4 replicates per condition",
    ["None of the five LSA markers (Slc1a2, Lhx2, Mfge8, Gnao1, Zic4) rise with FGF2 or FGF10 vs PBS —",
     "several trend down. This matches the paper's own note of \"minimal changes\" in FGF-treated cells,",
     "and suggests LSA identity needs more than diffusible FGF — e.g. cell contact or a co-factor."],
    "fgf_axis.svg",
)
