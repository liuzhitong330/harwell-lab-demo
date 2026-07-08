"""
Pull real bulk RNA-seq counts from GEO GSE281480 — "Bulk RNA-seq of immunopanned
astrocytes with the treatment of Shh and Fgf" (Xie, Lu, Li; Harwell lab, UCSF).
This is the causal-perturbation dataset behind the lab's 2025 Nature Neuroscience
paper (Xie, Reid, Turrero Garcia et al.), which shows septal astrocyte identity
(medial/MSA vs lateral/LSA) is set by local Shh vs FGF signaling, not lineage
alone. Design: immunopanned cortical astrocytes treated with SAG (Shh agonist,
vehicle=DMSO) or FGF2/FGF10 (vehicle=PBS).

Verified live on NCBI GEO before use (2026-07-08):
  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281480
Supplementary file: GSE281480_matrix_shh_fgf.tsv.gz (raw gene x sample counts,
17 samples: DMSO n=3, Shh n=3, PBS n=4, FGF2 n=4, FGF10 n=3).
"""
import csv, gzip, urllib.request
from pathlib import Path

OUT = Path(__file__).parent
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281480/suppl/GSE281480_matrix_shh_fgf.tsv.gz"

# Marker genes reported in Xie et al. 2025 (Nat Neurosci) as distinguishing
# medial septal astrocytes (MSA, Shh-responsive) from lateral septal
# astrocytes (LSA, FGF-responsive), plus two pan-astrocyte reference genes.
MSA_MARKERS = ["Slc6a11", "Ptch1", "Agt", "Igsf1", "Lrig1"]
LSA_MARKERS = ["Slc1a2", "Lhx2", "Zic4", "Mfge8", "Gnao1"]
REF_GENES   = ["Gfap", "Aqp4"]
ALL_GENES = MSA_MARKERS + LSA_MARKERS + REF_GENES

GROUPS = {
    "DMSO":  ["DMSO_1", "DMSO_2", "DMSO_3"],
    "Shh":   ["Shh_1", "Shh_2", "Shh_3"],
    "PBS":   ["PBS_1", "PBS_2", "PBS_3", "PBS_4"],
    "FGF2":  ["FGF2_1", "FGF2_2", "FGF2_3", "FGF2_4"],
    "FGF10": ["FGF10_1", "FGF10_2", "FGF10_3"],
}

raw_path = OUT / "GSE281480_matrix_shh_fgf.tsv.gz"
if not raw_path.exists():
    print(f"Downloading {URL} ...")
    urllib.request.urlretrieve(URL, raw_path)
print(f"Downloaded {raw_path.stat().st_size:,} bytes")

with gzip.open(raw_path, "rt") as f:
    reader = csv.DictReader(f, delimiter="\t")
    samples = [c for c in reader.fieldnames if c != "gene"]
    counts = {row["gene"]: {s: int(row[s]) for s in samples} for row in reader}

# library-size normalization -> counts per million (CPM)
lib_size = {s: sum(counts[g][s] for g in counts) for s in samples}
def cpm(gene, sample):
    return counts[gene][sample] / lib_size[sample] * 1e6

rows = []
for gene in ALL_GENES:
    if gene not in counts:
        print(f"  WARNING: {gene} not found in matrix, skipping")
        continue
    group_mean_cpm = {}
    for g, cols in GROUPS.items():
        vals = [cpm(gene, s) for s in cols]
        group_mean_cpm[g] = sum(vals) / len(vals)
    role = "MSA" if gene in MSA_MARKERS else ("LSA" if gene in LSA_MARKERS else "ref")
    rows.append({"gene": gene, "role": role, **{g: round(v, 2) for g, v in group_mean_cpm.items()}})
    print(f"  {gene:10s} ({role:3s})  DMSO={group_mean_cpm['DMSO']:.1f}  Shh={group_mean_cpm['Shh']:.1f}  "
          f"PBS={group_mean_cpm['PBS']:.1f}  FGF2={group_mean_cpm['FGF2']:.1f}  FGF10={group_mean_cpm['FGF10']:.1f}")

fieldnames = ["gene", "role"] + list(GROUPS.keys())
with open(OUT / "marker_expression.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print(f"\nSaved marker_expression.tsv ({len(rows)} genes, CPM-normalized from {len(samples)} real samples)")
