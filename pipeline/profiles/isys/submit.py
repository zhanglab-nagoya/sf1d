#!/usr/bin/env python3
"""Submit cmd for Snakemake's cluster-generic executor, targeting ISYS's
SLURM scheduler directly via `sbatch`.

Written as a separate script (not inlined as profiles/isys/config.yaml's
cluster-generic-submit-cmd value) deliberately -- 2026-12-15, after this
exact repo's snakemake 9.16.3 + snakemake-executor-plugin-cluster-generic
1.0.9 install was confirmed LIVE (on isln01 itself, and independently
reproduced against ../../../2026-10-28-generate-aa-pama's own
historically-working profile) to mis-parse a MULTI-LINE
cluster-generic-submit-cmd value: the YAML-profile-to-argv translator
appears to lose track of argument boundaries across the embedded
newlines, so later profile keys end up fed to Snakemake as bogus
positional targets ("MissingRuleException: No rule to produce
--local-cores=1", etc., a different downstream key failing each time
depending on exactly where the corruption lands). profiles/flow2-ai's own
submit.py already sidesteps this the same way (a single-line
`python .../submit.py` command); this does the same for SLURM.
"""

import sys
import subprocess
from pathlib import Path

from snakemake.utils import read_job_properties


def main():
    if len(sys.argv) < 2:
        sys.exit("Usage: submit.py <jobscript>")

    jobscript = Path(sys.argv[1])
    props = read_job_properties(str(jobscript))
    resources = props.get("resources", {})
    rule = props.get("rule", "unknown")
    jobid = props.get("jobid", "unknown")
    wildcards = props.get("wildcards", {})
    wc_str = ".".join(f"{k}={v}" for k, v in wildcards.items()) if wildcards else str(jobid)

    def res(name, default=None):
        return resources.get(name, default)

    partition = res("partition", "is-parallel")
    nodes = res("nodes", 1)
    ompthreads = res("ompthreads", 1)
    time = res("time", "24:00:00")

    logdir = Path(f"logs/{rule}")
    logdir.mkdir(parents=True, exist_ok=True)

    cmd = [
        "sbatch",
        "--partition", str(partition),
        "--nodes", str(nodes),
        "--cpus-per-task", str(ompthreads),
        "--ntasks-per-node", "1",
        "--hint=nomultithread",
        "--time", str(time),
        "--job-name", f"smk-{rule}-{wc_str}",
        "--output", f"logs/{rule}/{rule}-{wc_str}-%j.out",
        "--parsable",
        str(jobscript),
    ]

    print("Submitting:", " ".join(cmd), file=sys.stderr)

    # sbatch --parsable prints just the new job ID to stdout on success --
    # Snakemake reads that directly, so stdout must not be captured/altered.
    result = subprocess.run(cmd)
    sys.exit(result.returncode)


if __name__ == "__main__":
    main()
