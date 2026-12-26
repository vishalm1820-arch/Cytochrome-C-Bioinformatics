
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ============================================================
# CYTOCHROME-C CONSERVATION VISUALIZATION
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

INPUT_FILE = BASE_DIR / "results" / "msa" / "msa_conservation.csv"
OUTPUT_DIR = BASE_DIR / "figures"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = OUTPUT_DIR / "msa_conservation_plot.png"

print("=" * 65)
print("CYTOCHROME-C CONSERVATION VISUALIZATION")
print("=" * 65)

# ------------------------------------------------------------
# 1. LOAD DATA
# ------------------------------------------------------------

if not INPUT_FILE.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

df = pd.read_csv(INPUT_FILE)

required_columns = [
    "Position",
    "Conservation_Percentage",
    "Gap_Percentage",
    "Gap_Count",
    "Fully_Conserved"
]

missing_columns = [
    column for column in required_columns
    if column not in df.columns
]

if missing_columns:
    raise ValueError(f"Missing CSV columns: {missing_columns}")

print("\nDATA INFORMATION")
print("-" * 65)
print(f"Alignment positions: {len(df)}")
print(f"Average conservation: {df['Conservation_Percentage'].mean():.2f}%")
print(f"Average gap percentage: {df['Gap_Percentage'].mean():.2f}%")

# ------------------------------------------------------------
# 2. PREPARE DATA
# ------------------------------------------------------------

positions = df["Position"]
conservation = df["Conservation_Percentage"]
gap_percentage = df["Gap_Percentage"]
fully_conserved = df["Fully_Conserved"].astype(str).str.lower().eq("true")

# ------------------------------------------------------------
# 3. CREATE FIGURE
# ------------------------------------------------------------

fig, (ax1, ax2) = plt.subplots(
    2, 1,
    figsize=(14, 9),
    sharex=True
)

fig.suptitle(
    "Cytochrome-C Multiple Sequence Alignment Analysis",
    fontsize=16,
    fontweight="bold"
)

# ------------------------------------------------------------
# 4. CONSERVATION PLOT
# ------------------------------------------------------------

ax1.plot(
    positions,
    conservation,
    linewidth=1.5,
    label="Conservation percentage"
)

ax1.scatter(
    positions[fully_conserved],
    conservation[fully_conserved],
    s=18,
    label="Fully conserved positions",
    zorder=3
)

ax1.set_title("Sequence Conservation Across Alignment Positions")
ax1.set_ylabel("Conservation (%)")
ax1.set_ylim(-5, 105)
ax1.set_yticks(range(0, 101, 20))
ax1.grid(True, linestyle="--", alpha=0.4)
ax1.legend(loc="lower right")

# ------------------------------------------------------------
# 5. GAP PERCENTAGE PLOT
# ------------------------------------------------------------

ax2.plot(
    positions,
    gap_percentage,
    linewidth=1.5,
    label="Gap percentage"
)

ax2.fill_between(
    positions,
    gap_percentage,
    alpha=0.2
)

ax2.set_title("Gap Distribution Across Alignment Positions")
ax2.set_xlabel("Alignment Position")
ax2.set_ylabel("Gaps (%)")
ax2.set_ylim(-5, 105)
ax2.set_yticks(range(0, 101, 20))
ax2.grid(True, linestyle="--", alpha=0.4)
ax2.legend(loc="upper right")

# ------------------------------------------------------------
# 6. FINAL FORMATTING
# ------------------------------------------------------------

ax2.set_xticks(range(0, int(positions.max()) + 1, 10))

plt.tight_layout(rect=[0, 0, 1, 0.96])

# ------------------------------------------------------------
# 7. SAVE FIGURE
# ------------------------------------------------------------

plt.savefig(
    OUTPUT_FILE,
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nOUTPUT")
print("-" * 65)
print(f"Graph saved successfully:")
print(OUTPUT_FILE)

print("\n" + "=" * 65)
print("CONSERVATION VISUALIZATION COMPLETED")
print("=" * 65)
