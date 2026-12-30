"""Collect saved realizations and draw Figs. 1–5 and 7(a,b)."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

from compute import HERE, case_path, load_config


FIGURES = {
    1: "figure_01_fidelity",
    2: "figure_02_survival",
    3: "figure_03_participation",
    4: "figure_04_spatial_1d",
    5: "figure_05_spatial_2d",
    7: "figure_07_spatial_comparison",
}


def read_case(root: Path, digest: str, dimension: int, size: int,
              model: str, rep: int) -> dict:
    path = case_path(root, digest, dimension, size, model, rep)
    with np.load(path, allow_pickle=False) as saved:
        if str(saved["config_hash"]) != digest:
            raise ValueError(f"Wrong config hash: {path}")
        return {key: saved[key].copy() for key in saved.files}


def collect_figure(config: dict, digest: str, root: Path, number: int) -> Path:
    data: dict[str, np.ndarray | str] = {
        "config_json": json.dumps(config, sort_keys=True), "config_hash": digest}
    reps = range(int(config["realizations"]))
    if number == 1:
        for dimension in (1, 2):
            for size in config[f"sizes_{dimension}d"]:
                cases = [read_case(root, digest, dimension, size, "isotropic", rep) for rep in reps]
                data[f"times_{dimension}d"] = cases[0]["fidelity_times"]
                data[f"fidelity_{dimension}d_{size}"] = np.stack([case["fidelity"] for case in cases])
    elif number in (2, 3):
        variable = "survival" if number == 2 else "participation"
        for dimension in (1, 2):
            for size in config[f"sizes_{dimension}d"]:
                for model in ("isotropic", "random"):
                    cases = [read_case(root, digest, dimension, size, model, rep) for rep in reps]
                    data["times"] = cases[0]["times"]
                    data[f"{variable}_{dimension}d_{size}_{model}"] = np.stack([case[variable] for case in cases])
    elif number in (4, 5):
        dimension = 1 if number == 4 else 2
        for size in config[f"sizes_{dimension}d"][1:]:
            for model in ("isotropic", "random"):
                case = read_case(root, digest, dimension, size, model, config["representative_realization"])
                label = f"{dimension}d_{size}_{model}"
                for key in ("spatial_times", "spatial_rows", "spatial", "eigenstate_probability", "initial_site"):
                    data[f"{key}_{label}"] = case[key]
    elif number == 7:
        size = config["sizes_2d"][1]
        for model in ("isotropic", "random"):
            case = read_case(root, digest, 2, size, model, config["representative_realization"])
            if len(case["spatial_rows"]) != size * size:
                raise ValueError("Figure 7 needs all site rows for the middle 2D size")
            for key in ("spatial_times", "spatial_rows", "spatial", "initial_site"):
                data[f"{key}_{model}"] = case[key]
    else:
        raise ValueError(number)
    folder = root / FIGURES[number]
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / "data.npz"
    np.savez_compressed(target, **data)
    return target


def half_decay(times: np.ndarray, values: np.ndarray) -> float:
    below = np.flatnonzero(values <= 0.5)
    if not len(below):
        return float("nan")
    i = int(below[0])
    if i == 0:
        return float(times[0])
    return float(np.interp(0.5, values[i - 1:i + 1][::-1], times[i - 1:i + 1][::-1]))


def smoothed_mean(samples: np.ndarray, width: int) -> np.ndarray:
    mean = samples.mean(axis=0)
    if width <= 1:
        return mean
    if width % 2 != 1:
        raise ValueError("plot_smoothing_points must be odd")
    half = width // 2
    padded = np.pad(mean, (half, half), mode="edge")
    return np.convolve(padded, np.ones(width) / width, mode="valid")


def plot_fidelity(config: dict, data: dict, folder: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True, layout="constrained")
    for ax, dimension in zip(axes, (1, 2)):
        times = data[f"times_{dimension}d"]
        for size in config[f"sizes_{dimension}d"]:
            mean = data[f"fidelity_{dimension}d_{size}"].mean(axis=0)
            tau = half_decay(times, mean)
            label = f"N={size if dimension == 1 else f'{size}²'}"
            if np.isfinite(tau):
                label += f", τ½={tau:.1f}"
                ax.axvline(tau, ls=":", lw=1, alpha=.6)
            ax.plot(times, mean, label=label)
        ax.axhline(.5, color="0.3", ls="--", lw=1)
        ax.set(xlabel="t/t₀", title=f"{dimension}D isotropic", xlim=(0, times[-1]), ylim=(0, 1.02))
        ax.legend(fontsize=8)
    axes[0].set_ylabel("Mean shielding fidelity")
    fig.savefig(folder / "figure.png", dpi=160)
    plt.close(fig)


def plot_curves(config: dict, data: dict, folder: Path, number: int) -> None:
    variable = "survival" if number == 2 else "participation"
    ylabel = "Survival probability P(t)" if number == 2 else "Participation ratio PR(t)"
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    times = data["times"]
    ranges = {(1, "isotropic"): (1e-1, 1e4), (1, "random"): (1e-3, 1e2),
              (2, "isotropic"): (1, 1e5), (2, "random"): (1e-3, 1e2 if number == 3 else 1)}
    for row, dimension in enumerate((1, 2)):
        for col, model in enumerate(("isotropic", "random")):
            ax = axes[row, col]
            for size in config[f"sizes_{dimension}d"]:
                samples = data[f"{variable}_{dimension}d_{size}_{model}"]
                label = f"N={size if dimension == 1 else f'{size}²'}"
                ax.plot(times, smoothed_mean(samples, int(config.get("plot_smoothing_points", 1))), label=label)
            ax.set(xscale="log", xlim=ranges[dimension, model],
                   xlabel="t/t₀", title=f"{dimension}D {'isotropic' if model == 'isotropic' else 'off-diagonal disorder'}")
            if number == 2:
                ax.set_ylim(0, 1.02)
            else:
                ax.set_ylim(bottom=0.95 if model == "isotropic" else 0)
            ax.legend(fontsize=8)
    for row in range(2):
        axes[row, 0].set_ylabel(ylabel)
    fig.savefig(folder / "figure.png", dpi=160)
    plt.close(fig)


def plot_spatial(config: dict, data: dict, folder: Path, dimension: int) -> None:
    sizes = config[f"sizes_{dimension}d"]
    representative_size = sizes[-1]
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), layout="constrained")
    image = None
    active_centers = {}
    if dimension == 2 and config.get("spatial_window_strategy") == "max_late_secondary_weight":
        for size in sizes[1:]:
            label = f"2d_{size}_isotropic"
            rows = data[f"spatial_rows_{label}"]
            spatial = data[f"spatial_{label}"]
            times = data[f"spatial_times_{label}"]
            if len(rows) != size * size:
                raise ValueError("Active-window plot requires full 2D spatial data")
            late = spatial[:, times >= 100].mean(axis=1).astype(float)
            late[int(data[f"initial_site_{label}"])] = 0
            active_centers[size] = int(np.argmax(late))
    for row, model in enumerate(("isotropic", "random")):
        label = f"{dimension}d_{representative_size}_{model}"
        profile = data[f"eigenstate_probability_{label}"]
        axes[row, 0].plot(np.arange(len(profile)), profile, lw=.8)
        axes[row, 0].set(xlabel="Site index", ylabel="Eigenstate probability",
                         title=f"{'Isotropic' if row == 0 else 'Off-diagonal disorder'} · {representative_size if dimension == 1 else f'{representative_size}²'}")
        for col, size in enumerate(sizes[1:], start=1):
            label = f"{dimension}d_{size}_{model}"
            rows = data[f"spatial_rows_{label}"]
            spatial = data[f"spatial_{label}"]
            times = data[f"spatial_times_{label}"]
            if dimension == 2:
                center = active_centers.get(size, int(data[f"initial_site_{label}"]))
                half_width = int(config["spatial_crop_half_width"])
                selected = (rows >= center - half_width) & (rows <= center + half_width)
                rows = rows[selected]
                spatial = spatial[selected]
            image = axes[row, col].pcolormesh(np.log10(times), rows, spatial,
                                               shading="nearest", cmap="magma",
                                               norm=LogNorm(vmin=1e-5 if dimension == 2 else 1e-4, vmax=1))
            axes[row, col].set(xlabel="log₁₀(t/t₀)", ylabel="Flattened site index" if dimension == 2 else "Site index",
                               title=f"{'Isotropic' if row == 0 else 'Off-diagonal disorder'} · {size if dimension == 1 else f'{size}²'}")
            axes[row, col].set_xlim(-4, 4 if model == "isotropic" else 1)
    fig.colorbar(image, ax=axes[:, 1:], shrink=.8, label="Site probability")
    fig.savefig(folder / "figure.png", dpi=160)
    plt.close(fig)


def plot_comparison(config: dict, data: dict, folder: Path) -> None:
    size = config["sizes_2d"][1]
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharey=True, layout="constrained")
    for ax, model in zip(axes, ("isotropic", "random")):
        image = ax.pcolormesh(np.log10(data[f"spatial_times_{model}"]),
                              data[f"spatial_rows_{model}"], data[f"spatial_{model}"],
                              shading="nearest", cmap="magma", norm=LogNorm(vmin=1e-6, vmax=1))
        ax.set(xlabel="log₁₀(t/t₀)", title=f"{'Isotropic' if model == 'isotropic' else 'Off-diagonal disorder'} · {size}²",
               xlim=(-4, 6))
    axes[0].set_ylabel("Flattened site index")
    fig.colorbar(image, ax=axes, shrink=.85, label="Site probability")
    fig.savefig(folder / "figure.png", dpi=160)
    plt.close(fig)


def plot_figure(config: dict, root: Path, number: int) -> Path:
    folder = root / FIGURES[number]
    with np.load(folder / "data.npz", allow_pickle=False) as saved:
        data = {key: saved[key].copy() for key in saved.files}
    if number == 1:
        plot_fidelity(config, data, folder)
    elif number in (2, 3):
        plot_curves(config, data, folder, number)
    elif number == 4:
        plot_spatial(config, data, folder, 1)
    elif number == 5:
        plot_spatial(config, data, folder, 2)
    else:
        plot_comparison(config, data, folder)
    return folder / "figure.png"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE / "config.json")
    parser.add_argument("--root", type=Path, default=HERE)
    parser.add_argument("--figure", type=int, choices=tuple(FIGURES), action="append")
    parser.add_argument("--plot-only", action="store_true",
                        help="Redraw figure.png from its saved data.npz without checkpoints")
    args = parser.parse_args()
    config, digest = load_config(args.config)
    for number in args.figure or FIGURES:
        if not args.plot_only:
            print(collect_figure(config, digest, args.root, number), flush=True)
        print(plot_figure(config, args.root, number), flush=True)


if __name__ == "__main__":
    main()
