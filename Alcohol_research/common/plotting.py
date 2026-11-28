"""Shared figure style: one font, recessive axes, fixed direction colours, full (wrapped, never truncated) labels."""
import textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                # noqa: E402

UP, DN, OPP, NEUTRAL, INK, MUTED = "#eb6834", "#2a78d6", "#6a3d9a", "#b9b9b9", "#222222", "#6b6b6b"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
                     "savefig.dpi": 200, "savefig.bbox": "tight", "svg.hashsalt": "alcohol", "pdf.fonttype": 42})


def wrap(s, width=46):
    return "\n".join(textwrap.wrap(str(s), width)) or str(s)


def forest(ax, labels, est, lo, hi, colors=None, xlabel="log2 fold change", width=46):
    y = np.arange(len(labels))[::-1]
    colors = colors or [UP if e > 0 else DN for e in est]
    for yi, e, l, h, c in zip(y, est, lo, hi, colors):
        ax.plot([l, h], [yi, yi], color=c, lw=2, solid_capstyle="round")
        ax.plot(e, yi, "o", ms=7, color=c, mec="white", mew=1.5)
    ax.axvline(0, color=MUTED, lw=1, ls="--")
    ax.set_yticks(y); ax.set_yticklabels([wrap(s, width) for s in labels], fontsize=11)
    ax.set_xlabel(xlabel)
    return ax


def save(fig, path_png):
    """PNG (200 dpi) + PDF next to it."""
    fig.savefig(path_png)
    fig.savefig(str(path_png).rsplit(".", 1)[0] + ".pdf", metadata={"CreationDate": None})
    plt.close(fig)
