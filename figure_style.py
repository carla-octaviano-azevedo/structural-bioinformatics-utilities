"""Generic structural adaptation of local figure-formatting code, with AI assistance.
No research data, structures, sequences, results or project settings are included.
"""

def style_axes(ax, label_size, hide_borders=("top", "right")):
    if label_size <= 0:
        raise ValueError("label size must be positive")
    unknown = set(hide_borders) - set(ax.spines)
    if unknown:
        raise ValueError("unknown axis border")
    ax.tick_params(labelsize=label_size)
    for border in hide_borders:
        ax.spines[border].set_visible(False)
