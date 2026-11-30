"""Exploratory PL map inventory and unusual-spectrum review. No instrument control."""
from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from nptdms import TdmsFile
from scipy.ndimage import gaussian_filter1d


def dimensions(name: str) -> tuple[int, int]:
    match = re.search(r"X_(\d+)\s*-\s*Y_(\d+)", name)
    if not match:
        raise ValueError(f"Grid dimensions missing from filename: {name}")
    return int(match.group(1)), int(match.group(2))


def read_map(path: Path) -> tuple[np.ndarray, np.ndarray, int, int]:
    td = TdmsFile.read(path)
    x, y = dimensions(path.name)
    axis = np.asarray(td["WL Values"].channels()[0][:], dtype=float)
    if axis.ndim != 1 or not np.all(np.diff(axis) > 0):
        raise ValueError(f"Invalid wavelength axis: {path}")
    groups = {int(g.name): g for g in td.groups() if g.name.isdigit()}
    if not groups or sorted(groups) != list(range(len(groups))):
        raise ValueError(f"Numeric groups must be consecutive from zero: {path}")
    if len(groups) > x * y:
        raise ValueError(f"More spectra than planned grid points: {path}")
    spectra = np.full((x * y, len(axis)), np.nan)
    for i, group in groups.items():
        channels = group.channels()
        if len(channels) != 1 or len(channels[0]) != len(axis):
            raise ValueError(f"Unexpected spectrum shape in group {i}: {path}")
        spectra[i] = channels[0][:]
    return axis, spectra, x, y


def analyse(axis: np.ndarray, spectra: np.ndarray) -> dict[str, np.ndarray]:
    finite = np.isfinite(spectra).all(axis=1)
    base_band = (axis >= 730) & (axis <= 800)
    signal_band = (axis >= 850) & (axis <= 1050)
    if base_band.sum() < 10 or signal_band.sum() < 20:
        raise ValueError("Expected wavelength bands not covered by this file")
    baseline = np.full(len(spectra), np.nan)
    noise = np.full(len(spectra), np.nan)
    baseline[finite] = np.median(spectra[finite][:, base_band], axis=1)
    noise[finite] = 1.4826 * np.median(
        np.abs(spectra[finite][:, base_band] - baseline[finite, None]), axis=1)
    corrected = spectra[:, signal_band] - baseline[:, None]
    smooth = gaussian_filter1d(np.nan_to_num(corrected), sigma=2, axis=1)
    height = np.max(smooth, axis=1)
    snr = height / np.maximum(noise, 1.0)
    # A signal may have small baseline noise yet be only substrate/background.
    # Keep a within-map relative floor as well as an absolute SNR floor.
    relative_floor = 0.25 * np.percentile(height[finite], 90) if finite.any() else np.inf
    valid = finite & (snr >= 5) & (height >= max(20.0, relative_floor))
    positive = np.maximum(smooth, 0)
    area = positive.sum(axis=1)
    shape = positive / np.maximum(area[:, None], 1e-12)
    score = np.full(len(spectra), np.nan)
    if valid.sum() >= 5:
        reference = np.median(shape[valid], axis=0)
        score[valid] = np.sqrt(np.mean((shape[valid] - reference) ** 2, axis=1))
    peak_nm = axis[signal_band][np.argmax(smooth, axis=1)].astype(float)
    peak_nm[~finite] = np.nan
    return dict(finite=finite, valid=valid, baseline=baseline, noise=noise,
                height=height, snr=snr, shape_score=score, peak_nm=peak_nm)


def plot_map(axis, spectra, metrics, x, y, title, out):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    for ax, values, label, cmap in [
        (axs[0, 0], metrics["height"], "Peak height above baseline (counts)", "magma"),
        (axs[0, 1], metrics["peak_nm"], "Peak wavelength (nm)", "viridis"),
        (axs[1, 0], metrics["shape_score"], "Shape difference (review score)", "plasma"),
    ]:
        vals = values.copy().astype(float)
        vals[~(metrics["finite"] if label.startswith("Peak height") else metrics["valid"])] = np.nan
        im = ax.imshow(vals.reshape(y, x), origin="lower", interpolation="nearest", cmap=cmap)
        ax.set_title(label)
        ax.set_xlabel("x index")
        ax.set_ylabel("y index")
        fig.colorbar(im, ax=ax, fraction=0.046)
    ax = axs[1, 1]
    good = np.flatnonzero(metrics["valid"])
    if len(good):
        typical = good[np.nanargmin(metrics["shape_score"][good])]
        ax.plot(axis, spectra[typical] - metrics["baseline"][typical], label=f"typical #{typical}", lw=1.4)
        for i in good[np.argsort(metrics["shape_score"][good])[-3:][::-1]]:
            ax.plot(axis, spectra[i] - metrics["baseline"][i], label=f"candidate #{i}", alpha=.8)
        ax.legend(fontsize=8)
    ax.set_xlim(850, 1050)
    ax.set_title("Baseline-corrected raw spectra")
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Counts")
    fig.suptitle(title, fontsize=13)
    fig.savefig(out, dpi=160)
    plt.close(fig)


def load_manifest(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError("Manifest is empty")
    for row in rows:
        p = Path(row["tdms_path"])
        row["path"] = p if p.is_absolute() else (path.parent / p).resolve()
        if row["orientation"] not in ("a", "45", "b"):
            raise ValueError(f"Invalid orientation: {row['orientation']}")
    return rows


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(rows, out):
    out.mkdir(parents=True, exist_ok=True)
    inventory, candidates = [], []
    for n, row in enumerate(rows, 1):
        axis, spectra, x, y = read_map(row["path"])
        m = analyse(axis, spectra)
        slug = f"{n:02d}_{row['sample_id']}_{row['orientation']}"
        plot_map(axis, spectra, m, x, y, slug, out / f"{slug}.png")
        count = int(m["finite"].sum())
        inventory.append(dict(sample_id=row["sample_id"], orientation=row["orientation"],
                              cell_type=row.get("cell_type", ""), x_points=x, y_points=y,
                              expected=x*y, measured=count, valid=int(m["valid"].sum()),
                              laser_mw=row.get("laser_mw", ""), exposure_ms=row.get("exposure_ms", "")))
        good = np.flatnonzero(m["valid"])
        for i in good[np.argsort(m["shape_score"][good])[-10:][::-1]]:
            candidates.append(dict(sample_id=row["sample_id"], orientation=row["orientation"],
                                   point_index=int(i), x_index=int(i % x), y_index=int(i // x),
                                   shape_score=float(m["shape_score"][i]),
                                   peak_nm=float(m["peak_nm"][i]), snr=float(m["snr"][i])))
    write_csv(out / "inventory.csv", inventory, list(inventory[0]))
    write_csv(out / "candidates.csv", candidates,
              ["sample_id", "orientation", "point_index", "x_index", "y_index", "shape_score", "peak_nm", "snr"])
    (out / "summary.json").write_text(json.dumps({"maps": len(rows), "specimens": len(set(r["sample_id"] for r in rows)),
                                                  "measured_spectra": sum(r["measured"] for r in inventory),
                                                  "valid_spectra": sum(r["valid"] for r in inventory)}, indent=2), encoding="utf-8")
    print((out / "summary.json").read_text())


def demo(out):
    rng = np.random.default_rng(7)
    axis = np.linspace(727.45, 1071.55, 1024)
    x, y = 20, 16
    spectra = []
    for i in range(x*y):
        peak = 970 if 60 <= i < 68 else 960
        height = 900 if 60 <= i < 68 else 650
        spectra.append(30 + height*np.exp(-.5*((axis-peak)/18)**2) + rng.normal(0, 8, len(axis)))
    spectra = np.asarray(spectra)
    m = analyse(axis, spectra)
    out.mkdir(parents=True, exist_ok=True)
    plot_map(axis, spectra, m, x, y, "Synthetic demonstration (not experimental data)", out / "synthetic_demo.png")
    print(f"Synthetic demo saved to {out}")


def explain(rows, sample_id, orientation, point_index):
    matches = [r for r in rows if r["sample_id"] == sample_id and r["orientation"] == orientation]
    if len(matches) != 1:
        raise ValueError(f"Expected one map for {sample_id}/{orientation}; found {len(matches)}")
    axis, spectra, x, y = read_map(matches[0]["path"])
    if not 0 <= point_index < x * y:
        raise ValueError(f"Point index must be between 0 and {x*y-1}")
    m = analyse(axis, spectra)
    i = point_index
    finite_heights = m["height"][m["finite"]]
    floor = max(20.0, .25 * np.percentile(finite_heights, 90)) if len(finite_heights) else np.inf
    reasons = []
    if not m["finite"][i]:
        reasons.append("not measured or contains non-finite values")
    else:
        if m["snr"][i] < 5:
            reasons.append("SNR below 5")
        if m["height"][i] < floor:
            reasons.append("peak height below within-map signal floor")
    good = np.flatnonzero(m["valid"])
    rank = None
    if m["valid"][i]:
        rank = int(np.sum(m["shape_score"][good] > m["shape_score"][i]) + 1)
    result = dict(sample_id=sample_id, orientation=orientation, point_index=i,
                  x_index=i % x, y_index=i // x, measured=bool(m["finite"][i]),
                  signal_floor_counts=round(float(floor), 2),
                  peak_height_counts=round(float(m["height"][i]), 2) if m["finite"][i] else None,
                  noise_counts=round(float(m["noise"][i]), 2) if m["finite"][i] else None,
                  snr=round(float(m["snr"][i]), 2) if m["finite"][i] else None,
                  peak_nm=round(float(m["peak_nm"][i]), 2) if m["finite"][i] else None,
                  included_in_shape_ranking=bool(m["valid"][i]),
                  shape_score=float(m["shape_score"][i]) if m["valid"][i] else None,
                  shape_rank_within_map=rank, excluded_reasons=reasons)
    print(json.dumps(result, indent=2, ensure_ascii=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("analyse")
    a.add_argument("--manifest", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    d = sub.add_parser("demo")
    d.add_argument("--out", required=True, type=Path)
    e = sub.add_parser("explain")
    e.add_argument("--manifest", required=True, type=Path)
    e.add_argument("--sample", required=True)
    e.add_argument("--orientation", required=True, choices=["a", "45", "b"])
    e.add_argument("--point", required=True, type=int)
    args = parser.parse_args()
    if args.command == "analyse":
        run(load_manifest(args.manifest), args.out)
    elif args.command == "demo":
        demo(args.out)
    else:
        explain(load_manifest(args.manifest), args.sample, args.orientation, args.point)


if __name__ == "__main__":
    main()
