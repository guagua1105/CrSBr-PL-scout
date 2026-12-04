"""Specimen-held-out, reference-based comparison of PL maps.

The benchmark uses generated spectra only. Its labels describe the generator,
not experimentally established phases or real CrSBr behaviour.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d, label

from strainpl import analyse, load_manifest, read_map

ORIENTATIONS = ("a", "45", "b")


def shapes(axis, spectra, valid):
    band = (axis >= 850) & (axis <= 1050)
    base = (axis >= 730) & (axis <= 800)
    baseline = np.median(spectra[:, base], axis=1)
    signal = np.maximum(gaussian_filter1d(spectra[:, band] - baseline[:, None], 2, axis=1), 0)
    result = signal / np.maximum(signal.sum(axis=1, keepdims=True), 1e-12)
    result[~valid] = np.nan
    return result


def prepare(sample_id, orientation, axis, spectra, x, y, truth=None):
    metrics = analyse(axis, spectra)
    return dict(sample_id=sample_id, orientation=orientation, axis=axis,
                spectra=spectra, x=x, y=y, valid=metrics["valid"],
                shape=shapes(axis, spectra, metrics["valid"]), truth=truth)


def compare(maps, reference_ids, min_region=3, percentile=99):
    """Fit only reference specimens; rank coherent unusual regions in held-out maps."""
    reference_ids = set(reference_ids)
    all_ids = {m["sample_id"] for m in maps}
    if not reference_ids or not reference_ids < all_ids:
        raise ValueError("Supply reference specimens and at least one distinct held-out specimen")
    results = []
    for orientation in ORIENTATIONS:
        subset = [m for m in maps if m["orientation"] == orientation]
        train = [m for m in subset if m["sample_id"] in reference_ids]
        test = [m for m in subset if m["sample_id"] not in reference_ids]
        if not train or not test:
            continue
        axes = [m["axis"] for m in subset]
        if any(len(a) != len(axes[0]) or not np.allclose(a, axes[0]) for a in axes[1:]):
            raise ValueError(f"Wavelength axes differ for orientation {orientation}; resampling is not implemented")
        normal = np.concatenate([m["shape"][m["valid"]] for m in train])
        if len(normal) < 20:
            raise ValueError(f"Too few valid reference points for {orientation}")
        template = np.median(normal, axis=0)
        # Distances from training specimens set the threshold; test labels are unused.
        train_distance = 1000 * np.sqrt(np.mean((normal - template) ** 2, axis=1))
        threshold = float(np.percentile(train_distance, percentile))
        for m in test:
            dist = np.full(m["x"] * m["y"], np.nan)
            dist[m["valid"]] = 1000 * np.sqrt(np.mean((m["shape"][m["valid"]] - template) ** 2, axis=1))
            mask = (dist > threshold).reshape(m["y"], m["x"])
            components, n = label(mask, structure=np.ones((3, 3), dtype=int))
            kept = np.zeros_like(mask)
            regions = []
            for region_id in range(1, n + 1):
                region = components == region_id
                if region.sum() >= min_region:
                    kept |= region
                    regions.append(dict(points=int(region.sum()), mean_score=float(np.nanmean(dist.reshape(mask.shape)[region]))))
            score = max((r["mean_score"] for r in regions), default=0.0)
            results.append(dict(sample_id=m["sample_id"], orientation=orientation,
                                score=score, threshold=threshold, regions=regions,
                                predicted=kept.ravel(), distance=dist, map=m))
    return sorted(results, key=lambda r: r["score"], reverse=True)


def synthetic_maps(seed=2026):
    rng = np.random.default_rng(seed)
    axis = np.linspace(727.45, 1071.55, 512)
    x = y = 16
    maps = []
    # Six ordinary reference specimens; held-out specimens include three anomalies,
    # two ordinary controls, and a nuisance background-signal control.
    sample_types = {**{f"ref{i}": "reference" for i in range(6)},
                    "ordinary1": "ordinary", "ordinary2": "ordinary",
                    "unusual_peak": "unusual_peak", "unusual_shift": "unusual_shift",
                    "unusual_quench": "unusual_quench", "drift_control": "artifact"}
    for sid, kind in sample_types.items():
        specimen_shift = rng.normal(0, 0.45)
        for orientation, center in zip(ORIENTATIONS, (940, 949, 958)):
            spectra = np.empty((x*y, len(axis)))
            truth = np.full(x*y, "normal", dtype=object)
            for i in range(x*y):
                yy, xx = divmod(i, x)
                local = (5 <= xx <= 9 and 5 <= yy <= 9)
                height = rng.normal(760, 45)
                peak = center + specimen_shift + rng.normal(0, 0.8)
                extra = 0.0
                if local and kind == "unusual_peak" and orientation == "a":
                    extra = 380 * np.exp(-0.5*((axis-997)/7)**2)
                    truth[i] = "unusual"
                if local and kind == "unusual_shift" and orientation == "45":
                    peak += 13
                    truth[i] = "unusual"
                if local and kind == "unusual_quench" and orientation == "b":
                    height *= 0.43
                    extra = 250 * np.exp(-0.5*((axis-1000)/9)**2)
                    truth[i] = "unusual"
                # A smooth local background signal produces an apparent shape change.
                # It is explicitly labelled a nuisance, not a material discovery.
                nuisance = 0.0
                if local and kind == "artifact" and orientation == "a":
                    nuisance = 160 * np.exp(-0.5*((axis-1000)/20)**2)
                    truth[i] = "artifact"
                spectra[i] = (35 + height*np.exp(-0.5*((axis-peak)/12)**2)
                              + extra + nuisance + rng.normal(0, 10, len(axis)))
            maps.append(prepare(sid, orientation, axis, spectra, x, y, truth))
    return maps, sorted(k for k, v in sample_types.items() if v == "reference")


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def benchmark(out, seed=2026):
    out.mkdir(parents=True, exist_ok=True)
    maps, reference_ids = synthetic_maps(seed)
    labels = []
    for m in maps:
        for i, known_label in enumerate(m["truth"]):
            labels.append(dict(sample_id=m["sample_id"], orientation=m["orientation"],
                               split="reference" if m["sample_id"] in reference_ids else "held_out",
                               point_index=i, x=i % m["x"], y=i // m["x"],
                               generated_label=known_label))
    write_csv(out / "synthetic_labels.csv", labels,
              ["sample_id", "orientation", "split", "point_index", "x", "y", "generated_label"])
    results = compare(maps, reference_ids)
    summary, errors = [], []
    tp = fp = fn = 0
    for r in results:
        m = r["map"]
        actual = m["truth"] == "unusual"
        predicted = r["predicted"]
        tp += int((predicted & actual).sum())
        fp += int((predicted & ~actual).sum())
        fn += int((~predicted & actual).sum())
        for i in np.flatnonzero(predicted & ~actual):
            errors.append(dict(sample_id=m["sample_id"], orientation=m["orientation"],
                               point_index=int(i), x=int(i % m["x"]), y=int(i // m["x"]),
                               known_label=m["truth"][i], score=round(float(r["distance"][i]), 4)))
        summary.append(dict(sample_id=m["sample_id"], orientation=m["orientation"],
                            sample_score=round(r["score"], 4), threshold=round(r["threshold"], 4),
                            candidate_points=int(predicted.sum()), known_unusual_points=int(actual.sum()),
                            artifact_hits=int((predicted & (m["truth"] == "artifact")).sum())))
    write_csv(out / "sample_comparison.csv", summary, list(summary[0]))
    write_csv(out / "false_positives.csv", errors,
              ["sample_id", "orientation", "point_index", "x", "y", "known_label", "score"])
    metrics = dict(seed=seed, reference_specimens=reference_ids, held_out_specimens=6,
                   true_positive_points=tp, false_positive_points=fp, false_negative_points=fn,
                   point_precision=tp/(tp+fp) if tp+fp else None,
                   point_recall=tp/(tp+fn) if tp+fn else None,
                   note="Synthetic point labels only; not experimental discovery accuracy")
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    # Show one caught anomaly and a nuisance false positive, if it occurs.
    chosen = [r for r in results if (r["sample_id"], r["orientation"]) in
              (("unusual_peak", "a"), ("drift_control", "a"))]
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), constrained_layout=True)
    for row, r in enumerate(chosen):
        m = r["map"]
        for col, (values, title) in enumerate(((r["distance"], "Distance to normal reference"),
                                                (r["predicted"].astype(float), "Candidate mask"),
                                                ((m["truth"] != "normal").astype(float), "Generated label"))):
            ax = axes[row, col]
            ax.imshow(values.reshape(m["y"], m["x"]), origin="lower", interpolation="nearest")
            ax.set_title(f"{m['sample_id']} / {title}")
            ax.set_xlabel("x index")
            ax.set_ylabel("y index")
    fig.suptitle("Synthetic benchmark: labels are generated, not human-reviewed")
    fig.savefig(out / "benchmark.png", dpi=150)
    plt.close(fig)
    print(json.dumps(metrics, indent=2))


def compare_private(manifest, reference_ids, out):
    rows = load_manifest(manifest)
    maps = []
    for row in rows:
        axis, spectra, x, y = read_map(row["path"])
        maps.append(prepare(row["sample_id"], row["orientation"], axis, spectra, x, y))
    results = compare(maps, reference_ids)
    out.mkdir(parents=True, exist_ok=True)
    report = [dict(sample_id=r["sample_id"], orientation=r["orientation"],
                   sample_score=r["score"], threshold=r["threshold"],
                   candidate_points=int(r["predicted"].sum())) for r in results]
    write_csv(out / "sample_comparison.csv", report, list(report[0]))
    print(f"Wrote {len(report)} map comparisons to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    b = sub.add_parser("benchmark")
    b.add_argument("--out", type=Path, default=Path("benchmark_results"))
    b.add_argument("--seed", type=int, default=2026)
    c = sub.add_parser("compare")
    c.add_argument("--manifest", required=True, type=Path)
    c.add_argument("--reference-samples", nargs="+", required=True)
    c.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "benchmark":
        benchmark(args.out, args.seed)
    else:
        compare_private(args.manifest, args.reference_samples, args.out)
