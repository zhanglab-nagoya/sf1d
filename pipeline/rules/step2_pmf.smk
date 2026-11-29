"""Step 2 chis stage 6b: umbrella-sampling PMF fallback for chis_A/chis_B
(forcefield/chi_chis_from_md.md step 2's "cross-check" bullet), via
LAMMPS's Colvars package. See config.yaml's slab.pmf_* block and the
"Umbrella-sampling PMF fallback for chis_A / chis_B" plan for the full
design history and rationale -- this exists because compute_chis's
direct contact/bulk density ratio needs the single adsorbing fragment to
spontaneously revisit both regions, which MMA's real production run
(job 1996626) shows it does not (phi_bulk_fragment == 0.0 exactly across
all 200 production windows -- it adsorbs within the first ~50 ps of 20
ns and never desorbs).

Only needs relaxed.data (built by lmp_insert_relax, BEFORE the expensive
20 ns lmp_production stage) for the scan itself -- lmp_pmf_scan does NOT
depend on lmp_production having run at all. compute_pmf_chis (the final
combination step) DOES still depend on that SAME species' own
hexadecane_density.profile (only produced by lmp_production), but
deliberately NOT on compute_chis's bundled results/chis_diagnostics.yaml
-- see scripts/compute_pmf_chis.py's module docstring for why: that
file requires BOTH species' production to be done (compute_chis's rule
bundles them via expand()), which would defeat the whole point of this
route being runnable for one species independently of the other.

One continuous LAMMPS run per species: Colvars' harmonic bias steps its
own restraint center through slab.pmf_n_windows discrete stages
internally (lmp/pmf_colvars.inp.template's targetNumStages/
targetNumSteps), so there is no per-window Snakemake rule here, unlike a
hand-rolled design would need.

STATUS: not yet run for real -- config.yaml's slab.pmf_* values are
starting guesses, and scripts/compute_pmf_chis.py's pymbar usage is not
yet confirmed live (see its own module/function docstrings). Run a
short pilot scan first (see the plan's Verification section) before
trusting the full scan's output.
"""

import os
import sys

# `__file__` isn't reliable inside a Snakemake `include:`d file (it's
# exec'd, not imported as a normal module) -- use `workflow.basedir`
# (the Snakefile's own directory, injected by Snakemake into every
# included file's namespace) instead.
sys.path.insert(0, os.path.join(workflow.basedir, "scripts"))
from chis_geometry import read_data_header_and_substrate_z  # noqa: E402


def relaxed_data_path(species):
    return f"{SLAB_RES}/{species}/relaxed.data"


def pmf_z0_bounds(species):
    """(z0_start, z0_end) for the PMF scan.

    z0_start is the fragment's own CURRENT position in relaxed.data --
    deliberately, not a geometric target: insert_fragment.py places the
    fragment at the bulk liquid arc's midpoint, and the short
    lmp_insert_relax only lets it drift locally, so relaxed.data's
    fragment sits somewhere around/near the bulk region (confirmed live
    2026-11-18 for MMA: s ~= 32.7 A, just past the bulk midpoint
    s=arc_length/2 ~= 28.5 A -- NOT near the contact face at all).
    Starting the harmonic bias exactly there means the very first
    window needs zero initial pull, unlike starting from a geometric
    target the fragment may be tens of Angstrom away from.

    z0_end is the center of the contact zone (chis_contact_width_a/2
    from the substrate's upper face) -- the direction the unbiased
    production run shows the fragment actually migrates to and gets
    stuck at. A single scan from z0_start down to z0_end this way
    necessarily sweeps through the whole bulk region on the way, since
    z0_start already sits inside or past it.

    Uses the SAME substrate-geometry reader compute_chis.py uses
    (chis_geometry.read_data_header_and_substrate_z) and the same
    a_angstrom (results/segment_volume.yaml) chis_contact_width_a is
    defined in multiples of, so the scan's endpoints stay consistent
    with how "contact"/"bulk" are defined there."""
    import yaml

    data_path = relaxed_data_path(species)
    lz, sub_zmin, sub_zmax = read_data_header_and_substrate_z(data_path, N_SUB_TYPES)
    _, frag_lo, frag_hi = insert_molid_info(inserted_data_path(species))
    z0_start = fragment_com_z(data_path, frag_lo, frag_hi)

    with open("results/segment_volume.yaml") as fh:
        seg_vol = yaml.safe_load(fh)
    a_angstrom = seg_vol["a3_nm3"] ** (1.0 / 3.0) * 10.0
    contact_width = config["slab"]["chis_contact_width_a"] * a_angstrom
    z0_end = sub_zmax + contact_width / 2.0
    return z0_start, z0_end


def pmf_orientation_params(species):
    """(backbone_atom_ids_str, sidechain_atom_ids_str, orient_start) for
    the PMF scan's second ("orient") colvar -- see the "Fix the PMF scan's
    contact-region sampling failure via a driven orientation collective
    variable" plan. Atom ID sets come from
    rules/step2_equilibrate.smk's fragment_backbone_sidechain_split();
    orient_start is that same split's side-chain-COM-z minus backbone-
    COM-z in relaxed.data's starting geometry (atom_ids_com_z), the same
    "read off the starting structure, don't pre-equilibrate" convention
    pmf_z0_bounds() already uses for z0_start."""
    data_path = relaxed_data_path(species)
    _, frag_lo, frag_hi = insert_molid_info(inserted_data_path(species))
    backbone_ids, sidechain_ids = fragment_backbone_sidechain_split(data_path, frag_lo, frag_hi)
    orient_start = atom_ids_com_z(data_path, sidechain_ids) - atom_ids_com_z(data_path, backbone_ids)
    backbone_ids_str = " ".join(str(i) for i in backbone_ids)
    sidechain_ids_str = " ".join(str(i) for i in sidechain_ids)
    return backbone_ids_str, sidechain_ids_str, orient_start


rule render_pmf_colvars_config:
    input:
        "lmp/pmf_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/pmf_colvars.inp",
    params:
        frag_atom_lo=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[0],
        frag_atom_hi=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[1],
        z0_start=lambda wc, input: pmf_z0_bounds(wc.species)[0],
        z0_end=lambda wc, input: pmf_z0_bounds(wc.species)[1],
        backbone_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[0],
        sidechain_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[1],
        orient_start=lambda wc, input: pmf_orientation_params(wc.species)[2],
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        steps_per_window=config["slab"]["pmf_steps_per_window"],
        n_windows=config["slab"]["pmf_n_windows"],
        sample_every_steps=config["slab"]["pmf_sample_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_scan_lmp:
    input:
        "lmp/pmf_scan.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/pmf_scan.lmp",
    params:
        n_org_types=lambda wc, input: n_org_types(inserted_data_path(wc.species)),
        max_org_molid=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[0],
        frag_molid_lo=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[1],
        frag_molid_hi=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[2],
        cutoff=config["slab"]["merge_cutoff_angstrom"],
        kspace_accuracy=config["slab"]["merge_kspace_accuracy"],
        timestep_fs=config["slab"]["merge_nvt_timestep_fs"],
        temperature_K=config["temperature_K"],
        read_data="relaxed.data",
        colvars_config="pmf_colvars.inp",
        output_prefix="pmf",
        total_steps=lambda wc: config["slab"]["pmf_steps_per_window"] * config["slab"]["pmf_n_windows"],
        write_prefix="pmf_final",
        dump_every_steps=config["slab"]["pmf_dump_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_scan:
    input:
        lmp=f"{SLAB_RES}/{{species}}/pmf_scan.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/pmf_colvars.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/pmf.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/pmf_final.data",
        restart=f"{SLAB_RES}/{{species}}/pmf_final.restart",
        nc_traj=f"{SLAB_RES}/{{species}}/pmf.nc",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
    shell:
        'cd "$(dirname {input.lmp})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule compute_pmf_chis:
    input:
        traj=f"{SLAB_RES}/{{species}}/pmf.colvars.traj",
        box_data=f"{SLAB_RES}/{{species}}/relaxed.data",
        hexadecane_density=f"{SLAB_RES}/{{species}}/hexadecane_density.profile",
        segment_volume="results/segment_volume.yaml",
    output:
        chis=f"{SLAB_RES}/{{species}}/chis_pmf.yaml",
        diagnostics=f"{SLAB_RES}/{{species}}/chis_pmf_diagnostics.yaml",
    params:
        n_sub_types=N_SUB_TYPES,
        contact_width_a=config["slab"]["chis_contact_width_a"],
        bulk_margin_a=config["slab"]["chis_bulk_margin_a"],
        chis_discard_fraction=config["slab"]["chis_discard_fraction"],
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        temperature_K=config["temperature_K"],
    wildcard_constraints:
        species="ST|MMA",
    conda:
        "../envs/analysis.yaml"
    localrule: True
    script:
        "../scripts/compute_pmf_chis.py"


rule combine_chis_pmf:
    """Merges both species' independently-computed PMF results
    (rule compute_pmf_chis, each runnable as soon as that SAME species'
    own data is ready) into one results/chis_pmf.yaml, matching
    compute_chis's own {"A": ..., "B": ...} output shape -- this rule is
    the only place both species are required together, deliberately
    kept as a trivial merge so it never becomes a bottleneck."""
    input:
        chis=expand(f"{SLAB_RES}/{{species}}/chis_pmf.yaml", species=["ST", "MMA"]),
        diagnostics=expand(f"{SLAB_RES}/{{species}}/chis_pmf_diagnostics.yaml", species=["ST", "MMA"]),
    output:
        chis="results/chis_pmf.yaml",
        diagnostics="results/chis_pmf_diagnostics.yaml",
    params:
        species=["ST", "MMA"],
    localrule: True
    run:
        import yaml

        label = {"ST": "A", "MMA": "B"}
        chis = {}
        diagnostics = {}
        for species, chis_path, diag_path in zip(params.species, input.chis, input.diagnostics):
            with open(chis_path) as fh:
                chis[label[species]] = yaml.safe_load(fh)["chis_x_pmf"]
            with open(diag_path) as fh:
                diagnostics[species] = yaml.safe_load(fh)
        with open(output.chis, "w") as fh:
            yaml.safe_dump(chis, fh, sort_keys=False)
        with open(output.diagnostics, "w") as fh:
            yaml.safe_dump(diagnostics, fh, sort_keys=False)
