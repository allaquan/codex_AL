"""Resumable per-realization calculations for the J=0 paper figure study.

This file and config.json are self-contained within results/paper_j0/.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits


HERE = Path(__file__).resolve().parent


def load_config(path: Path = HERE / "config.json") -> tuple[dict, str]:
    config = json.loads(path.read_text())
    if config["J"] != 0 or config["hbar"] != 1 or config["omega0"] != 1:
        raise ValueError("This study's fidelity reference requires J=0 and hbar=omega0=1")
    digest = hashlib.sha256(json.dumps(config, sort_keys=True, separators=(",", ":")).encode()).hexdigest()[:16]
    return config, digest


def case_path(root: Path, digest: str, dimension: int, size: int, model: str, rep: int) -> Path:
    return root / "checkpoints" / digest / f"{dimension}d_{size}_{model}_r{rep:03d}.npz"


def initial_site(dimension: int, size: int) -> int:
    return size // 2 if dimension == 1 else (size // 2) * size + size // 2


def onsite_energies(config: dict, dimension: int, size: int, rep: int) -> np.ndarray:
    seed = np.random.SeedSequence([int(config["seed"]), dimension, size, rep, 0])
    rng = np.random.default_rng(seed)
    n = size ** dimension
    return rng.uniform(-config["W"] / 2, config["W"] / 2, n)


def hamiltonian(config: dict, dimension: int, size: int, model: str,
                onsite: np.ndarray, rep: int) -> np.ndarray:
    n = len(onsite)
    if model == "isotropic":
        h = np.full((n, n), -config["gamma"], dtype=np.float64)
    elif model == "random":
        h = np.empty((n, n), dtype=np.float64)
        upper = np.triu_indices(n, 1)
        rng = np.random.default_rng(np.random.SeedSequence(
            [int(config["seed"]), dimension, size, rep, 1]))
        bonds = rng.uniform(-config["lambda"] / 2, config["lambda"] / 2, len(upper[0]))
        h[upper] = -bonds
        h[(upper[1], upper[0])] = -bonds
    else:
        raise ValueError(model)
    np.fill_diagonal(h, onsite)
    J = float(config["J"])
    if J:
        if dimension == 1:
            sites = np.arange(size)
            h[sites, (sites + 1) % size] -= J
            h[(sites + 1) % size, sites] -= J
        else:
            for x in range(size):
                for y in range(size):
                    i = x * size + y
                    if x + 1 < size:
                        j = (x + 1) * size + y
                        h[i, j] -= J
                        h[j, i] -= J
                    if y + 1 < size:
                        j = x * size + y + 1
                        h[i, j] -= J
                        h[j, i] -= J
    return h


def _time_evolution(eigenvalues: np.ndarray, eigenvectors: np.ndarray,
                    coefficients: np.ndarray, times: np.ndarray,
                    chunk_size: int = 20):
    for start in range(0, len(times), chunk_size):
        stop = min(start + chunk_size, len(times))
        phase = np.exp(-1j * eigenvalues[:, None] * times[None, start:stop])
        yield start, stop, eigenvectors @ (coefficients[:, None] * phase)


def run_case(config: dict, digest: str, root: Path, dimension: int, size: int,
             model: str, rep: int, overwrite: bool = False) -> Path:
    target = case_path(root, digest, dimension, size, model, rep)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and not overwrite:
        with np.load(target, allow_pickle=False) as saved:
            if str(saved["config_hash"]) != digest:
                raise ValueError(f"Stale checkpoint: {target}")
        return target
    onsite = onsite_energies(config, dimension, size, rep)
    i0 = initial_site(dimension, size)
    times = np.logspace(config["dynamics_log10_min"], config["dynamics_log10_max"],
                        int(config["dynamics_time_count"]))
    representative = rep == config["representative_realization"]
    stride = int(config["representative_time_stride"])
    spatial_times = times[::stride] if representative else np.empty(0)
    rows = (np.arange(len(onsite)) if dimension == 2 and config.get("full_spatial_2d", False) else
            np.arange(max(0, i0 - int(config["spatial_crop_half_width"])),
                      min(len(onsite), i0 + int(config["spatial_crop_half_width"]) + 1)))
    survival = np.empty(len(times))
    participation = np.empty(len(times))
    spatial = np.empty((len(rows), len(spatial_times)), dtype=np.float32) if representative else np.empty((0, 0), dtype=np.float32)
    fidelity = np.empty(0)
    fidelity_times = np.empty(0)
    eigenstate_probability = np.empty(0, dtype=np.float32)

    with threadpool_limits(limits=1):
        h = hamiltonian(config, dimension, size, model, onsite, rep)
        eigenvalues, eigenvectors = np.linalg.eigh(h)
        del h
        if representative:
            eigenstate_probability = (eigenvectors[:, np.argmin(np.abs(eigenvalues))] ** 2).astype(np.float32)
        coefficients = eigenvectors[i0, :].copy()
        for start, stop, amplitudes in _time_evolution(eigenvalues, eigenvectors, coefficients, times):
            probs = np.abs(amplitudes) ** 2
            survival[start:stop] = probs[i0]
            participation[start:stop] = 1.0 / np.sum(probs ** 2, axis=0)
            if representative:
                local_indices = [j for j in range(start, stop) if j % stride == 0]
                for j in local_indices:
                    spatial[:, j // stride] = probs[rows, j - start]
        if model == "isotropic":
            max_time = config[f"fidelity_{dimension}d_max_time"]
            count = int(config[f"fidelity_{dimension}d_time_count"])
            fidelity_times = np.linspace(0, max_time, count)
            fidelity = np.empty(count)
            rng = np.random.default_rng(np.random.SeedSequence(
                [int(config["seed"]), dimension, size, rep, 2]))
            coeff_exc = rng.standard_normal(len(onsite) - 1) + 1j * rng.standard_normal(len(onsite) - 1)
            coeff_exc /= np.linalg.norm(coeff_exc)
            psi_initial = eigenvectors[:, 1:] @ coeff_exc
            for start, stop, full_states in _time_evolution(
                    eigenvalues[1:], eigenvectors[:, 1:], coeff_exc, fidelity_times):
                reference_phase = np.exp(1j * onsite[:, None] * fidelity_times[None, start:stop])
                overlap = np.sum(np.conj(psi_initial[:, None]) * reference_phase * full_states, axis=0)
                fidelity[start:stop] = np.abs(overlap) ** 2

    temp = target.with_name(f".{target.name}.{os.getpid()}.tmp.npz")
    try:
        np.savez_compressed(temp, config_hash=digest, dimension=dimension, size=size,
                            model=model, rep=rep, initial_site=i0, times=times,
                            survival=survival, participation=participation,
                            fidelity_times=fidelity_times, fidelity=fidelity,
                            spatial_times=spatial_times, spatial_rows=rows if representative else np.empty(0, dtype=int),
                            spatial=spatial, eigenstate_probability=eigenstate_probability)
        os.replace(temp, target)
    finally:
        temp.unlink(missing_ok=True)
    return target


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE / "config.json")
    parser.add_argument("--root", type=Path, default=HERE)
    parser.add_argument("--dimension", type=int, choices=(1, 2), required=True)
    parser.add_argument("--size", type=int, required=True)
    parser.add_argument("--model", choices=("isotropic", "random"), required=True)
    parser.add_argument("--rep", type=int, required=True)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    config, digest = load_config(args.config)
    if args.size not in config[f"sizes_{args.dimension}d"]:
        raise ValueError("size is not in the config")
    if not 0 <= args.rep < config["realizations"]:
        raise ValueError("rep is out of range")
    print(run_case(config, digest, args.root, args.dimension, args.size,
                   args.model, args.rep, args.overwrite), flush=True)


if __name__ == "__main__":
    main()
