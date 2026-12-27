"""Illustrative NAT-class distributions and motif panels using fictional data."""
import csv
from collections import defaultdict
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from figure_style import style_axes

# The CSV is authored for this demo, not derived from research. The motif-to-
# class labels are illustrative assignments, not validated biochemical rules.
base = Path(__file__).resolve().parent
with (base / "synthetic_nat_motifs.csv").open(newline="") as handle:
    rows = list(csv.DictReader(handle))
for row in rows:
    row["count"] = int(row["count"])
    assert row["count"] > 0

classes = ["NatA", "NatB", "NatC", "NatC/NatE", "NatE-like", "Other"]
colors = dict(zip(classes, ["#09BFCB", "#FB1493", "#9200DC",
                           "#FFD600", "#078900", "#D4D4D4"]))
samples = list(dict.fromkeys(row["sample"] for row in rows))
assert len(samples) == 4
totals = {sample: sum(r["count"] for r in rows if r["sample"] == sample)
          for sample in samples}
counts = defaultdict(int)
for row in rows:
    assert row["illustrative_class"] in colors
    counts[(row["sample"], row["illustrative_class"])] += row["count"]

fig = plt.figure(figsize=(9, 10.1), facecolor="white")
grid = fig.add_gridspec(3, 2, height_ratios=[1.25, 1, 1], hspace=.70, wspace=.3,
                       top=.885, bottom=.135, left=.12, right=.97)
fig.suptitle("Illustrative N-terminal acetylation profiles", x=.12, y=.985,
             ha="left", fontsize=17, fontweight="bold")
fig.text(.12, .942, "FICTIONAL DATA  •  NAT classes and motif distributions are illustrative",
         fontsize=9.7, color="#596773", ha="left")
ax = fig.add_subplot(grid[0, :])
bottom = [0.0] * len(samples)
for label in classes:
    values = [100 * counts[(sample, label)] / totals[sample] for sample in samples]
    ax.bar(samples, values, bottom=bottom, color=colors[label],
           width=.67, edgecolor="white", linewidth=.65)
    bottom = [a + b for a, b in zip(bottom, values)]
assert all(abs(x - 100) < 1e-8 for x in bottom)
ax.set(ylim=(0, 100), ylabel="Illustrative Nt-Ac sites (%)")
ax.set_yticks(range(0, 101, 20))
ax.set_title("NAT-compatible class distribution", loc="left", fontweight="bold", pad=11)
ax.text(-.10, 1.085, "A", transform=ax.transAxes, fontsize=15, fontweight="bold")
style_axes(ax, 10)
ax.set_axisbelow(True)
ax.grid(axis="y", alpha=.15)
for tick in ax.get_xticklabels():
    tick.set_fontweight("bold")
handles = [Patch(facecolor=colors[c], label=c) for c in classes]
ax.legend(handles=handles, ncol=6, frameon=False, fontsize=9,
          loc="upper center", bbox_to_anchor=(.5, -.15), handlelength=1)

for i, sample in enumerate(samples):
    ax = fig.add_subplot(grid[1 + i//2, i % 2])
    subset = sorted((r for r in rows if r["sample"] == sample),
                    key=lambda row: (-row["count"], row["motif"]))
    labels = [r["motif"] for r in subset]
    values = [100 * r["count"] / totals[sample] for r in subset]
    bars = ax.bar(labels, values, color=[colors[r["illustrative_class"]] for r in subset],
                  edgecolor="#858585", linewidth=.35, width=.72)
    ax.bar_label(bars, labels=[str(r["count"]) for r in subset],
                 fontsize=8, padding=2)
    ax.set_title(f"{sample} (n = {totals[sample]})", fontweight="bold", fontsize=11)
    ax.set(ylim=(0, 25), ylabel="Illustrative Nt-Ac sites (%)",
           xlabel="Illustrative N-terminal motif")
    ax.set_yticks(range(0, 26, 5))
    ax.tick_params(axis="x", rotation=45)
    style_axes(ax, 8.5)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=.13)
    if i == 0:
        ax.text(-.23, 1.18, "B", transform=ax.transAxes, fontsize=15, fontweight="bold")
fig.text(.12, .025,
         "Counts above motif bars are generated examples. No biological assignment, sample or result is inferred.",
         fontsize=9, color="#596773", ha="left")
fig.savefig(base / "synthetic_nat_classes.png", dpi=180)
plt.close(fig)
print("Synthetic NAT and motif figure generated; all sample totals reconcile.")
