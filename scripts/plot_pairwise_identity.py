
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# ============================================================
# CYTOCHROME-C PAIRWISE SEQUENCE IDENTITY HEATMAP
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE_DIR / "results" / "msa" / "pairwise_identity.csv"
)

OUTPUT_DIR = BASE_DIR / "figures"

PNG_FILE = OUTPUT_DIR / "pairwise_identity_heatmap.png"
PDF_FILE = OUTPUT_DIR / "pairwise_identity_heatmap.pdf"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 70)
print("CYTOCHROME-C PAIRWISE SEQUENCE IDENTITY ANALYSIS")
print("=" * 70)

# ------------------------------------------------------------
# 1. LOAD CSV DATA
# ------------------------------------------------------------

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Input file not found: {INPUT_FILE}"
    )

df = pd.read_csv(INPUT_FILE)

required_columns = [
    "Species_1",
    "Species_2",
    "Identity_Percentage"
]

missing_columns = [
    column for column in required_columns
    if column not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )

if df.empty:
    raise ValueError("Pairwise identity CSV is empty.")

if df["Identity_Percentage"].isna().any():
    raise ValueError("Identity percentages contain missing values.")

if not df["Identity_Percentage"].between(0, 100).all():
    raise ValueError("Identity percentages must be between 0 and 100.")

# ------------------------------------------------------------
# 2. IDENTIFY SPECIES
# ------------------------------------------------------------

species = sorted(
    set(df["Species_1"].astype(str))
    | set(df["Species_2"].astype(str))
)

number_of_species = len(species)

if number_of_species != 10:
    raise ValueError(
        f"Expected 10 species, found {number_of_species}."
    )

species_labels = {
    name: name.split("|")[0]
    for name in species
}

# ------------------------------------------------------------
# 3. CREATE IDENTITY MATRIX
# ------------------------------------------------------------

identity_matrix = pd.DataFrame(
    np.nan,
    index=species,
    columns=species
)

# Self-identity is 100%.
for name in species:
    identity_matrix.loc[name, name] = 100.0

# Fill pairwise identity values.
for _, row in df.iterrows():

    species_1 = str(row["Species_1"])
    species_2 = str(row["Species_2"])

    identity = float(row["Identity_Percentage"])

    if species_1 == species_2:
        raise ValueError("Unexpected self-comparison in CSV.")

    if pd.notna(identity_matrix.loc[species_1, species_2]):
        raise ValueError(
            f"Duplicate comparison: {species_1} and {species_2}"
        )

    identity_matrix.loc[species_1, species_2] = identity
    identity_matrix.loc[species_2, species_1] = identity

if identity_matrix.isna().any().any():
    raise ValueError(
        "Some pairwise comparisons are missing from the CSV."
    )

expected_comparisons = (
    number_of_species * (number_of_species - 1) // 2
)

if len(df) != expected_comparisons:
    raise ValueError(
        f"Expected {expected_comparisons} pairwise comparisons, "
        f"found {len(df)}."
    )

# ------------------------------------------------------------
# 4. DISPLAY ANALYSIS SUMMARY
# ------------------------------------------------------------

print("\nANALYSIS SUMMARY")
print("-" * 70)

print(f"Number of species: {number_of_species}")
print(f"Pairwise comparisons: {len(df)}")

print(
    f"Average pairwise identity: "
    f"{df['Identity_Percentage'].mean():.2f}%"
)

print(
    f"Minimum pairwise identity: "
    f"{df['Identity_Percentage'].min():.2f}%"
)

print(
    f"Maximum pairwise identity: "
    f"{df['Identity_Percentage'].max():.2f}%"
)

# ------------------------------------------------------------
# 5. PREPARE DISPLAY MATRIX
# ------------------------------------------------------------

display_matrix = identity_matrix.copy()

display_matrix.index = [
    species_labels[name] for name in species
]

display_matrix.columns = [
    species_labels[name] for name in species
]

print("\nPAIRWISE IDENTITY MATRIX")
print("-" * 70)

print(display_matrix.round(2).to_string())

# ------------------------------------------------------------
# 6. CREATE HEATMAP
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(12, 10))

matrix_values = identity_matrix.to_numpy(dtype=float)

image = ax.imshow(
    matrix_values,
    cmap="viridis",
    vmin=0,
    vmax=100,
    aspect="equal"
)

# ------------------------------------------------------------
# 7. SPECIES LABELS
# ------------------------------------------------------------

labels = [
    species_labels[name] for name in species
]

ax.set_xticks(range(number_of_species))
ax.set_yticks(range(number_of_species))

ax.set_xticklabels(
    labels,
    rotation=45,
    ha="right",
    fontsize=10
)

ax.set_yticklabels(
    labels,
    fontsize=10
)

# ------------------------------------------------------------
# 8. ADD PERCENTAGE VALUES
# ------------------------------------------------------------

for i in range(number_of_species):
    for j in range(number_of_species):

        value = matrix_values[i, j]

        ax.text(
            j,
            i,
            f"{value:.1f}%",
            ha="center",
            va="center",
            color="white" if value < 75 else "black",
            fontsize=8,
            fontweight="bold"
        )

# ------------------------------------------------------------
# 9. COLOR BAR
# ------------------------------------------------------------

colorbar = fig.colorbar(
    image,
    ax=ax,
    fraction=0.046,
    pad=0.04
)

colorbar.set_label(
    "Sequence Identity (%)",
    fontsize=11
)

# ------------------------------------------------------------
# 10. TITLES AND AXES
# ------------------------------------------------------------

ax.set_title(
    "Cytochrome-C Pairwise Sequence Identity Heatmap",
    fontsize=15,
    fontweight="bold",
    pad=18
)

ax.set_xlabel(
    "Species",
    fontsize=12,
    fontweight="bold"
)

ax.set_ylabel(
    "Species",
    fontsize=12,
    fontweight="bold"
)

# ------------------------------------------------------------
# 11. GRID LINES
# ------------------------------------------------------------

ax.set_xticks(
    np.arange(-0.5, number_of_species, 1),
    minor=True
)

ax.set_yticks(
    np.arange(-0.5, number_of_species, 1),
    minor=True
)

ax.grid(
    which="minor",
    color="white",
    linestyle="-",
    linewidth=1
)

ax.tick_params(
    which="minor",
    bottom=False,
    left=False
)

# ------------------------------------------------------------
# 12. ADJUST TITLE SPACING
# ------------------------------------------------------------

plt.tight_layout()

# Extra top spacing to prevent title clipping.
fig.subplots_adjust(top=0.90)

# ------------------------------------------------------------
# 13. SAVE HIGH-RESOLUTION PNG
# ------------------------------------------------------------

plt.savefig(
    PNG_FILE,
    dpi=300,
    bbox_inches="tight",
    facecolor="white"
)

# ------------------------------------------------------------
# 14. SAVE PDF
# ------------------------------------------------------------

plt.savefig(
    PDF_FILE,
    format="pdf",
    bbox_inches="tight",
    facecolor="white"
)

# ------------------------------------------------------------
# 15. DISPLAY GRAPH
# ------------------------------------------------------------

plt.show()

# ------------------------------------------------------------
# 16. FINAL OUTPUT
# ------------------------------------------------------------

print("\nOUTPUT FILES")
print("-" * 70)

print(f"PNG: {PNG_FILE}")
print(f"PDF: {PDF_FILE}")

print("\n" + "=" * 70)
print("PAIRWISE IDENTITY HEATMAP COMPLETED SUCCESSFULLY")
print("=" * 70)
