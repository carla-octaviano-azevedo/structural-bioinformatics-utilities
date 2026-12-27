"""3D C-alpha trace of public PDB 1CFD; hypothetical site annotations only."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

residues = {}
for line in Path("1cfd.pdb").read_text().splitlines():
    if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == "A":
        residue = int(line[22:26])
        residues.setdefault(residue, tuple(float(line[i:i+8]) for i in (30, 38, 46)))

fig = plt.figure(figsize=(9, 6), layout="constrained")
ax = fig.add_subplot(projection="3d")
segments = [(range(1, 76), "#287C8E"), (range(75, 83), "#ACB1B5"),
            (range(82, 149), "#D78435")]
for numbers, color in segments:
    xyz = [residues[i] for i in numbers if i in residues]
    ax.plot(*zip(*xyz), color=color, lw=3, solid_capstyle="round")
for number, color, marker in [(1, "#7450A7", "o"), (35, "#C43373", "D"),
                               (110, "#C43373", "D")]:
    ax.scatter(*residues[number], color=color, marker=marker, s=90,
               edgecolor="white", depthshade=False)
ax.set_box_aspect((1.3, 1, .85))
ax.view_init(elev=18, azim=-68)
ax.set_axis_off()
fig.suptitle("Public calmodulin structure • PDB 1CFD", fontsize=16, fontweight="bold")
ax.set_title("3D Cα trace | Hypothetical annotations, not modeled modifications", fontsize=10)
legend = [
    Line2D([0], [0], color="#287C8E", lw=4, label="N-terminal lobe (illustrative range)"),
    Line2D([0], [0], color="#D78435", lw=4, label="C-terminal lobe (illustrative range)"),
    Line2D([0], [0], color="#ACB1B5", lw=4, label="Linker"),
    Line2D([0], [0], marker="o", linestyle="", color="#7450A7", label="Nt-Ac callout (Ala1; hypothetical)"),
    Line2D([0], [0], marker="D", linestyle="", color="#C43373", label="Variant site callouts (35, 110; hypothetical)"),
]
ax.legend(handles=legend, loc="lower center", bbox_to_anchor=(.5, -.06), fontsize=9, frameon=False, ncol=2)
fig.savefig("public_structure_preview.png", dpi=180)
plt.close(fig)
