"""Run all realizations in one Slurm allocation, then collect and plot figures."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from compute import HERE, case_path, load_config, run_case


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE / "config.json")
    parser.add_argument("--root", type=Path, default=HERE)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--collect-only", action="store_true")
    args = parser.parse_args()
    config, digest = load_config(args.config)
    if args.workers < 1:
        parser.error("workers must be positive")
    if not args.collect_only:
        cases = [(dimension, size, model, rep)
                 for dimension in (2, 1)
                 for size in reversed(config[f"sizes_{dimension}d"])
                 for rep in range(config["realizations"])
                 for model in ("isotropic", "random")]
        pending = [case for case in cases
                   if not case_path(args.root, digest, *case).exists()]
        print(f"config_hash={digest} cases={len(cases)} pending={len(pending)} workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = {pool.submit(run_case, config, digest, args.root, *case): case for case in pending}
            for count, future in enumerate(as_completed(futures), start=1):
                case = futures[future]
                path = future.result()
                print(f"{count}/{len(pending)} {case} {path}", flush=True)
    from make_figures import FIGURES, collect_figure, plot_figure
    for number in FIGURES:
        print(collect_figure(config, digest, args.root, number), flush=True)
        print(plot_figure(config, args.root, number), flush=True)


if __name__ == "__main__":
    main()
