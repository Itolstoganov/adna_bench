#!/usr/bin/env python3
"""Run the vc_bench workflow (vc_bench/Snakefile) from the repository root.

  vc_bench/run.py --cores 64                # everything (rule all)
  vc_bench/run.py --cores 64 prepare        # inputs only: downloads, indexes, masks, truth, test reads
  vc_bench/run.py --test --cores 32         # small end-to-end run (config_test.yaml)
  vc_bench/run.py --slurm                   # SLURM (edit vc_bench/profiles/slurm/config.yaml first)
  vc_bench/run.py -n                        # dry run
  vc_bench/run.py --cores 64 -- --rerun-incomplete   # extra snakemake arguments after --
"""
import argparse
import os
import subprocess
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    argv = sys.argv[1:]
    extra = []
    if "--" in argv:
        i = argv.index("--")
        argv, extra = argv[:i], argv[i + 1:]
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", nargs="*", help="rules or files to build (default: all)")
    ap.add_argument("--test", action="store_true", help="use vc_bench/config/config_test.yaml")
    ap.add_argument("--config", help="config file (default: vc_bench/config/config.yaml)")
    ap.add_argument("--cores", type=int, default=8, help="cores (ignored with --slurm)")
    ap.add_argument("--mem-gb", type=int, help="limit the summed memory of concurrent local jobs")
    ap.add_argument("--slurm", action="store_true", help="use the SLURM profile")
    ap.add_argument("-n", "--dry-run", action="store_true")
    args = ap.parse_args(argv)

    os.chdir(REPO_ROOT)
    config = args.config or ("vc_bench/config/config_test.yaml" if args.test else "vc_bench/config/config.yaml")
    import yaml
    with open(config) as f:
        downloads = yaml.safe_load(f)["pool"].get("parallel_downloads", 2)

    resources = [f"ena_downloads={downloads}"]
    if args.mem_gb:
        resources.append(f"mem_mb={args.mem_gb * 1000}")
    cmd = ["snakemake", "-s", "vc_bench/Snakefile", "--configfile", config,
           "--use-conda", "--resources", *resources]
    if args.slurm:
        cmd += ["--profile", "vc_bench/profiles/slurm"]
    else:
        cmd += ["--cores", str(args.cores)]
    if args.dry_run:
        cmd.append("--dry-run")
    cmd += extra + args.targets

    print("Running:", " ".join(cmd), flush=True)
    sys.exit(subprocess.run(cmd).returncode)


if __name__ == "__main__":
    main()
