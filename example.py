"""Generic figure styling with fictional counts, not experimental data."""
import matplotlib.pyplot as plt
from figure_style import style_axes
from matplotlib.ticker import MaxNLocator

classes = ["NatA", "NatB", "NatC"]
counts = [12, 18, 15]  # arbitrary illustrative numbers, not observations
fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
bars = ax.bar(classes, counts, color=["#287C8E", "#D78435", "#7C6C9C"], width=.58)
ax.bar_label(bars, padding=4)
ax.set(xlabel="Illustrative NAT class", ylabel="Fictional count",
       title="Synthetic NAT class chart\nFICTIONAL COUNTS | visualization only")
ax.set_ylim(0, max(counts) * 1.25)
style_axes(ax, label_size=11)
ax.yaxis.set_major_locator(MaxNLocator(integer=True))
ax.grid(axis="y", alpha=.15)
ax.set_axisbelow(True)
fig.savefig("synthetic_nat_classes.png", dpi=180)
plt.close(fig)
print("Saved synthetic_nat_classes.png")
