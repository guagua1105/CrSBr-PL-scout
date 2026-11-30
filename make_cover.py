"""Redraw the README figure using the synthetic benchmark, seed 2026."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle

from cross_sample import compare, synthetic_maps


def main():
    maps, references = synthetic_maps(2026)
    found = {(r["sample_id"], r["orientation"]): r for r in compare(maps, references)}
    cases = [
        ("unusual_peak", "a", "1  A different PL peak", "Generated extra peak"),
        ("drift_control", "a", "2  A false alarm", "Simulated background signal"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.6),
                             gridspec_kw={"width_ratios": [1, 1.6]}, constrained_layout=True)
    fig.patch.set_facecolor("#faf9f6")
    for row, (sid, orientation, heading, note) in enumerate(cases):
        result = found[(sid, orientation)]
        m = result["map"]
        ax_map, ax_spec = axes[row]
        ax_map.set_facecolor("#eae8e3")
        ax_map.imshow(result["predicted"].reshape(m["y"], m["x"]),
                      cmap=ListedColormap(["#eae8e3", "#d48a17"]),
                      vmin=0, vmax=1, origin="lower", interpolation="nearest")
        ax_map.add_patch(Rectangle((4.5, 4.5), 5, 5, fill=False,
                                   edgecolor="#344b60", linewidth=2.2))
        ax_map.set_title(heading, loc="left", fontsize=13, weight="bold", pad=9)
        ax_map.set_xlabel("x position in map")
        ax_map.set_ylabel("y position in map")
        ax_map.set_xticks([0, 5, 10, 15])
        ax_map.set_yticks([0, 5, 10, 15])
        ax_spec.set_facecolor("#faf9f6")
        normal_i = 2 + 2*m["x"]
        region_i = 7 + 7*m["x"]
        axis = m["axis"]
        baseline = lambda i: np.median(m["spectra"][i][(axis >= 730) & (axis <= 800)])
        ax_spec.plot(axis, m["spectra"][normal_i] - baseline(normal_i),
                     color="#527087", linewidth=2, label="ordinary pixel")
        ax_spec.plot(axis, m["spectra"][region_i] - baseline(region_i),
                     color="#c57716", linewidth=2, label="pixel in outlined area")
        ax_spec.set_xlim(870, 1030)
        ax_spec.set_ylim(bottom=0)
        ax_spec.set_xlabel("Wavelength (nm)")
        ax_spec.set_ylabel("PL signal (a.u.)")
        ax_spec.set_title(note, loc="left", fontsize=12, pad=9)
        ax_spec.spines[["top", "right"]].set_visible(False)
        ax_spec.legend(frameon=False, fontsize=9, loc="upper right")
    fig.suptitle("Where should I look again?  |  Synthetic example",
                 fontsize=17, weight="bold", x=0.05, ha="left")
    out = Path(__file__).resolve().parent / "figures" / "overview.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
