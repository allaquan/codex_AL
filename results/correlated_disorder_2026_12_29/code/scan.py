"""Resumable exact-diagonalization grid for local runs or Slurm arrays.

Run from any directory: python cluster/scan.py plan examples/scan_1d.json
The observable is the finite-window, site-averaged return probability.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits


def load_config(path: Path) -> tuple[dict, str]:
    config = json.loads(path.read_text())
    required = {"dimension", "size", "W", "gamma", "J", "sigma_u",
                "alphas", "sigmas", "models", "realizations", "seed",
                "time_log10_min", "time_log10_max", "time_count"}
    missing = required - config.keys()
    if missing:
        raise ValueError(f"Missing config keys: {sorted(missing)}")
    if config["dimension"] not in (1, 2):
        raise ValueError("dimension must be 1 or 2")
    if int(config["size"]) < 2 or int(config["realizations"]) < 1:
        raise ValueError("size must be >=2 and realizations must be >=1")
    if int(config["time_count"]) < 2 or config["time_log10_min"] >= config["time_log10_max"]:
        raise ValueError("time grid needs >=2 points and min < max")
    if int(config.get("checkpoint_every", 0)) < 0:
        raise ValueError("checkpoint_every must be nonnegative")
    if not config["alphas"] or not config["sigmas"] or not config["models"]:
        raise ValueError("alphas, sigmas, and models must be nonempty")
    if any(a < 0 for a in config["alphas"]) or any(s < 0 for s in config["sigmas"]):
        raise ValueError("alpha and sigma values must be nonnegative")
    names = [model["name"] for model in config["models"]]
    if len(set(names)) != len(names):
        raise ValueError("model names must be unique")
    for model in config["models"]:
        if not 0 <= model["q"] <= 1 or model["ell"] < 0:
            raise ValueError("Each model needs 0 <= q <= 1 and ell >= 0")
    if any(model["q"] > 0 for model in config["models"]) and config["sigma_u"] <= 0:
        raise ValueError("sigma_u must be positive when site factors are used")
    canonical = json.dumps(config, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(canonical.encode()).hexdigest()[:16]
    return config, digest


def geometry(config: dict) -> tuple[np.ndarray, tuple[np.ndarray, np.ndarray], np.ndarray, np.ndarray]:
    size = int(config["size"])
    if config["dimension"] == 1:
        sites = np.arange(size)
        direct = np.abs(sites[:, None] - sites[None, :])
        distance = np.minimum(direct, size - direct).astype(float)
    else:
        x, y = np.indices((size, size))
        x, y = x.ravel(), y.ravel()
        distance = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
    upper = np.triu_indices(len(distance), 1)
    count = config.get("starting_sites", "all")
    if count == "all":
        starts = np.arange(len(distance))
    else:
        count = int(count)
        if not 1 <= count <= len(distance):
            raise ValueError("starting_sites must be 'all' or between 1 and N")
        starts = np.unique(np.linspace(0, len(distance) - 1, count).round().astype(int))
    return distance, upper, distance[upper], starts


def return_probability(hopping: np.ndarray, onsite: np.ndarray,
                       upper: tuple[np.ndarray, np.ndarray],
                       starts: np.ndarray, times: np.ndarray) -> float:
    n = len(onsite)
    h = np.empty((n, n), dtype=float)
    h[upper] = hopping
    h[(upper[1], upper[0])] = hopping
    np.fill_diagonal(h, onsite)
    eigenvalues, eigenvectors = np.linalg.eigh(h)
    weights = np.abs(eigenvectors[starts, :]) ** 2
    amplitudes = np.exp(-1j * np.outer(times, eigenvalues)) @ weights.T
    return float(np.mean(np.abs(amplitudes) ** 2))


def run_point(config: dict, digest: str, index: int, output: Path,
              overwrite: bool = False) -> Path:
    n_sigma = len(config["sigmas"])
    n_points = len(config["alphas"]) * n_sigma
    if not 0 <= index < n_points:
        raise ValueError(f"index must be in [0, {n_points - 1}]")
    point_dir = output / digest / "points"
    point_dir.mkdir(parents=True, exist_ok=True)
    target = point_dir / f"p{index:06d}.npz"
    if target.exists() and not overwrite:
        return target
    partial = point_dir / f"p{index:06d}.partial.npz"
    if overwrite:
        partial.unlink(missing_ok=True)

    ai, si = divmod(index, n_sigma)
    alpha = float(config["alphas"][ai])
    sigma = float(config["sigmas"][si])
    distance, upper, pair_r, starts = geometry(config)
    n = len(distance)
    times = np.logspace(config["time_log10_min"], config["time_log10_max"],
                        int(config["time_count"]))
    models = config["models"]
    n_reps = int(config["realizations"])
    checkpoint_every = int(config.get("checkpoint_every", 0))
    samples = np.empty((n_reps, len(models)))
    start_rep = 0
    if partial.exists():
        with np.load(partial, allow_pickle=False) as saved:
            start_rep = int(saved["completed_reps"])
            previous = saved["samples"]
            if (str(saved["config_hash"]) != digest or int(saved["index"]) != index
                    or not 0 < start_rep <= n_reps
                    or previous.shape != (start_rep, len(models))):
                raise ValueError(f"Mismatched partial point file: {partial}")
            samples[:start_rep] = previous
    length_values = sorted({float(m["ell"]) for m in models if m["q"] > 0 and m["ell"] > 0})
    with threadpool_limits(limits=1):
        factors = {ell: np.linalg.cholesky(np.exp(-distance / ell)) for ell in length_values}
        pair_corr = {ell: np.exp(-pair_r / ell) for ell in length_values}
        for rep in range(start_rep, n_reps):
            # Matched random numbers across all models and grid points.
            rng = np.random.default_rng(np.random.SeedSequence([int(config["seed"]), rep]))
            onsite = rng.uniform(-config["W"] / 2, config["W"] / 2, n)
            iid = rng.standard_normal(len(pair_r))
            innovations = rng.standard_normal(n)
            eta_by_ell = {}
            for ell in {float(m["ell"]) for m in models if m["q"] > 0}:
                u = config["sigma_u"] * (innovations if ell == 0 else factors[ell] @ innovations)
                c = 0.0 if ell == 0 else pair_corr[ell]
                product = (1 + u[upper[0]]) * (1 + u[upper[1]])
                variance = 2 * config["sigma_u"] ** 2 * (1 + c) + config["sigma_u"] ** 4 * (1 + np.asarray(c) ** 2)
                eta_by_ell[ell] = (product - (1 + config["sigma_u"] ** 2 * c)) / np.sqrt(variance)
            for mi, model in enumerate(models):
                q = float(model["q"])
                eta = np.cos(np.pi * q / 2) * iid
                if q > 0:
                    eta = eta + np.sin(np.pi * q / 2) * eta_by_ell[float(model["ell"])]
                hopping = -config["gamma"] - config["J"] / pair_r**alpha + sigma * eta / pair_r**alpha
                samples[rep, mi] = return_probability(hopping, onsite, upper, starts, times)
            if checkpoint_every and ((rep + 1) % checkpoint_every == 0 or rep + 1 == n_reps):
                temp_partial = point_dir / f".{partial.name}.{os.getpid()}.tmp.npz"
                try:
                    np.savez_compressed(temp_partial, samples=samples[:rep + 1],
                                        completed_reps=rep + 1, index=index, config_hash=digest)
                    os.replace(temp_partial, partial)
                finally:
                    temp_partial.unlink(missing_ok=True)

    temp = point_dir / f".{target.name}.{os.getpid()}.tmp.npz"
    try:
        np.savez_compressed(temp, samples=samples, alpha=alpha, sigma=sigma,
                            index=index, config_hash=digest)
        os.replace(temp, target)
        partial.unlink(missing_ok=True)
    finally:
        temp.unlink(missing_ok=True)
    return target


def collect(config: dict, digest: str, output: Path) -> Path:
    folder = output / digest
    n_alpha, n_sigma = len(config["alphas"]), len(config["sigmas"])
    samples = np.empty((n_alpha, n_sigma, int(config["realizations"]), len(config["models"])))
    missing = []
    for index in range(n_alpha * n_sigma):
        path = folder / "points" / f"p{index:06d}.npz"
        if not path.exists():
            missing.append(index)
            continue
        with np.load(path, allow_pickle=False) as point:
            if str(point["config_hash"]) != digest or int(point["index"]) != index:
                raise ValueError(f"Mismatched point file: {path}")
            ai, si = divmod(index, n_sigma)
            samples[ai, si] = point["samples"]
    if missing:
        raise RuntimeError(f"Missing {len(missing)} points; first indices: {missing[:12]}")
    target = folder / "results.npz"
    np.savez_compressed(target, samples=samples, means=samples.mean(axis=2),
                        alphas=np.asarray(config["alphas"]), sigmas=np.asarray(config["sigmas"]),
                        model_names=np.asarray([m["name"] for m in config["models"]]),
                        config_json=json.dumps(config, sort_keys=True), config_hash=digest)
    return target


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("plan", "run-task", "collect"))
    parser.add_argument("config", type=Path)
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--index", type=int)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    config, digest = load_config(args.config)
    total = len(config["alphas"]) * len(config["sigmas"])
    if args.command == "plan":
        n = int(config["size"]) ** int(config["dimension"])
        print(f"hash={digest} points={total} array=0-{total - 1} N={n} "
              f"realizations={config['realizations']} models={len(config['models'])}")
        print(f"output={args.output / digest}")
    elif args.command == "run-task":
        if args.index is None:
            parser.error("run-task requires --index")
        print(run_point(config, digest, args.index, args.output, args.overwrite))
    else:
        print(collect(config, digest, args.output))


if __name__ == "__main__":
    main()
