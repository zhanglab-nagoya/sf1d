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


def pmf_grid_window_params(species, window):
    """(z_center, orient_center) for replica window index `window`
    (0..pmf_n_windows-1) -- the SAME linear grid the baseline single-sweep
    scan's `targetNumStages`/`targetNumSteps` already steps through
    (confirmed live this session: adjacent-window center spacing is
    exactly constant), so Pathway B's 120 independent windows land on
    identical (z, orient) targets to the baseline/longdwell/jarzynski
    pathways for direct comparability."""
    n_windows = config["slab"]["pmf_n_windows"]
    z0_start, z0_end = pmf_z0_bounds(species)
    _, _, orient_start = pmf_orientation_params(species)
    frac = window / (n_windows - 1)
    z_center = z0_start + (z0_end - z0_start) * frac
    orient_center = orient_start + (0.0 - orient_start) * frac
    return z_center, orient_center


def pmf_z0_bounds_bb(species):
    """Like pmf_z0_bounds, but z0_start is the fragment's BACKBONE-only
    center of mass (not the whole-fragment COM) in relaxed.data's starting
    geometry -- for the backbone-anchored replica_free_bb pathway, where
    the z_frag colvar restrains the backbone atom group only. Starting the
    scan at the backbone's own current position (rather than the whole
    molecule's COM, which for a bulky, asymmetric fragment like ST can sit
    meaningfully apart from its backbone) keeps window 0's initial pull at
    ~zero, same rationale as pmf_z0_bounds(). z0_end is unchanged (the
    contact-zone target doesn't depend on which atom group anchors the
    scan)."""
    import yaml

    data_path = relaxed_data_path(species)
    lz, sub_zmin, sub_zmax = read_data_header_and_substrate_z(data_path, N_SUB_TYPES)
    _, frag_lo, frag_hi = insert_molid_info(inserted_data_path(species))
    backbone_ids, _sidechain_ids = fragment_backbone_sidechain_split(data_path, frag_lo, frag_hi)
    z0_start = atom_ids_com_z(data_path, backbone_ids)

    with open("results/segment_volume.yaml") as fh:
        seg_vol = yaml.safe_load(fh)
    a_angstrom = seg_vol["a3_nm3"] ** (1.0 / 3.0) * 10.0
    contact_width = config["slab"]["chis_contact_width_a"] * a_angstrom
    z0_end = sub_zmax + contact_width / 2.0
    return z0_start, z0_end


def pmf_grid_window_params_bb(species, window):
    """z_center for replica_free_bb window index `window` -- same linear
    grid construction as pmf_grid_window_params(), but over
    pmf_z0_bounds_bb()'s backbone-anchored endpoints. No orient_center:
    like replica_free, this pathway leaves `orient` completely unbiased."""
    n_windows = config["slab"]["pmf_n_windows"]
    z0_start, z0_end = pmf_z0_bounds_bb(species)
    frac = window / (n_windows - 1)
    return z0_start + (z0_end - z0_start) * frac


# ---------------------------------------------------------------------------
# Pathway A ("longdwell"): identical single-sweep scan, just a much longer
# dwell per window (config.yaml's slab.pmf_longdwell_steps_per_window) --
# see the "Three parallel PMF-route fixes" plan. Pure reuse of the same
# templates/scripts as the baseline rules above, only params/output paths
# differ.
# ---------------------------------------------------------------------------


rule render_pmf_colvars_config_longdwell:
    input:
        "lmp/pmf_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/pmf_colvars_longdwell.inp",
    params:
        frag_atom_lo=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[0],
        frag_atom_hi=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[1],
        z0_start=lambda wc, input: pmf_z0_bounds(wc.species)[0],
        z0_end=lambda wc, input: pmf_z0_bounds(wc.species)[1],
        backbone_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[0],
        sidechain_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[1],
        orient_start=lambda wc, input: pmf_orientation_params(wc.species)[2],
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        steps_per_window=config["slab"]["pmf_longdwell_steps_per_window"],
        n_windows=config["slab"]["pmf_n_windows"],
        sample_every_steps=config["slab"]["pmf_sample_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_scan_lmp_longdwell:
    input:
        "lmp/pmf_scan.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/pmf_scan_longdwell.lmp",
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
        colvars_config="pmf_colvars_longdwell.inp",
        output_prefix="pmf_longdwell",
        total_steps=lambda wc: config["slab"]["pmf_longdwell_steps_per_window"] * config["slab"]["pmf_n_windows"],
        write_prefix="pmf_longdwell_final",
        dump_every_steps=config["slab"]["pmf_dump_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_scan_longdwell:
    input:
        lmp=f"{SLAB_RES}/{{species}}/pmf_scan_longdwell.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/pmf_colvars_longdwell.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/pmf_longdwell.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/pmf_longdwell_final.data",
        restart=f"{SLAB_RES}/{{species}}/pmf_longdwell_final.restart",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
    shell:
        'cd "$(dirname {input.lmp})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule compute_pmf_chis_longdwell:
    input:
        traj=f"{SLAB_RES}/{{species}}/pmf_longdwell.colvars.traj",
        box_data=f"{SLAB_RES}/{{species}}/relaxed.data",
        hexadecane_density=f"{SLAB_RES}/{{species}}/hexadecane_density.profile",
        segment_volume="results/segment_volume.yaml",
    output:
        chis=f"{SLAB_RES}/{{species}}/chis_pmf_longdwell.yaml",
        diagnostics=f"{SLAB_RES}/{{species}}/chis_pmf_longdwell_diagnostics.yaml",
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


# ---------------------------------------------------------------------------
# Pathway B ("replica"): pmf_n_windows INDEPENDENT per-window LAMMPS runs
# (re-randomized velocities, fixed harmonic restraint, no inter-window
# memory), aggregated into one trajectory that compute_pmf_chis.py's
# EXISTING parse_colvars_traj/mbar_reweight_density consume unchanged.
# ---------------------------------------------------------------------------


rule render_pmf_replica_colvars_config:
    input:
        "lmp/pmf_replica_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_colvars.inp",
    params:
        frag_atom_lo=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[0],
        frag_atom_hi=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[1],
        backbone_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[0],
        sidechain_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[1],
        z_center=lambda wc, input: pmf_grid_window_params(wc.species, int(wc.window))[0],
        orient_center=lambda wc, input: pmf_grid_window_params(wc.species, int(wc.window))[1],
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        sample_every_steps=config["slab"]["pmf_sample_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_replica_window_lmp:
    input:
        "lmp/pmf_replica_window.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_window.lmp",
    params:
        n_org_types=lambda wc, input: n_org_types(inserted_data_path(wc.species)),
        max_org_molid=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[0],
        frag_molid_lo=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[1],
        frag_molid_hi=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[2],
        cutoff=config["slab"]["merge_cutoff_angstrom"],
        kspace_accuracy=config["slab"]["merge_kspace_accuracy"],
        timestep_fs=config["slab"]["merge_nvt_timestep_fs"],
        temperature_K=config["temperature_K"],
        # Distinct, deterministic per-window seed -- offset well clear of
        # the jarzynski pathway's own per-replicate seeds below so the two
        # pathways never accidentally share a velocity realization.
        velocity_seed=lambda wc: 100000 + int(wc.window),
        read_data="relaxed.data",
        colvars_config="pmf_replica_colvars.inp",
        output_prefix="pmf_replica_window",
        equilibration_steps=config["slab"]["pmf_replica_equilibration_steps"],
        production_steps=config["slab"]["pmf_replica_production_steps"],
        write_prefix="pmf_replica_window_final",
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_replica_window:
    input:
        lmp=f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_window.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_colvars.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_window.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_window_final.data",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    shell:
        # _common_setup.lmp.template's `read_data`/`include merged_coeffs.lmp`
        # are bare filenames, correct only when CWD == the species directory
        # (true for lmp_pmf_scan/lmp_pmf_scan_longdwell's flat layout, but
        # this rule's per-window subdirectory is two levels below that) --
        # symlink both real files in locally rather than touch the shared
        # template, which flat stages still rely on being bare.
        'cd "$(dirname {input.lmp})" && '
        'ln -sf "../../$(basename {input.data})" "$(basename {input.data})" && '
        'ln -sf "../../$(basename {input.coeffs})" "$(basename {input.coeffs})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule collect_pmf_replica_traj:
    """Concatenates all pmf_n_windows independent replica windows'
    .colvars.traj into one file, after discarding each window's own
    equilibration-phase rows (config.yaml's slab.pmf_replica_equilibration_steps)
    -- the ONLY place Pathway B needs script logic beyond the shared
    parse_colvars_traj/mbar_reweight_density compute_pmf_chis.py already
    has. `step` numbers are NOT globally monotonic across the concatenated
    file (each window's LAMMPS run restarts its own step count from 0) --
    confirmed safe: parse_colvars_traj only groups rows by the `x0_*`
    center columns, never sorts/diffs on `step`."""
    input:
        trajs=lambda wc: expand(
            f"{SLAB_RES}/{{species}}/replica/{{window}}/pmf_replica_window.colvars.traj",
            species=[wc.species],
            window=range(config["slab"]["pmf_n_windows"]),
        ),
    output:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica.colvars.traj",
    params:
        equilibration_steps=config["slab"]["pmf_replica_equilibration_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    run:
        header = None
        with open(output.traj, "w") as out_fh:
            for traj_path in input.trajs:
                with open(traj_path) as fh:
                    for line in fh:
                        if line.startswith("#"):
                            if header is None:
                                header = line
                                out_fh.write(line)
                            continue
                        if not line.strip():
                            continue
                        step = int(line.split()[0])
                        if step < params.equilibration_steps:
                            continue
                        out_fh.write(line)


rule compute_pmf_chis_replica:
    input:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica.colvars.traj",
        box_data=f"{SLAB_RES}/{{species}}/relaxed.data",
        hexadecane_density=f"{SLAB_RES}/{{species}}/hexadecane_density.profile",
        segment_volume="results/segment_volume.yaml",
    output:
        chis=f"{SLAB_RES}/{{species}}/chis_pmf_replica.yaml",
        diagnostics=f"{SLAB_RES}/{{species}}/chis_pmf_replica_diagnostics.yaml",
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


# ---------------------------------------------------------------------------
# "orientfree" diagnostic: pmf_n_windows INDEPENDENT per-window LAMMPS runs,
# IDENTICAL to Pathway B's setup, except the harmonic restrains z_frag
# only -- orient is left unbiased so its own equilibrium at each z can be
# read off directly, with no assumption about how it depends on z. Not a
# 4th chis_x_pmf candidate (no compute_pmf_chis_* rule here); feeds
# analyze_orientfree_vs_coupling.py's comparison against
# pmf_grid_window_params()'s assumed straight-line coupling instead.
# ---------------------------------------------------------------------------


rule render_pmf_replica_orientfree_colvars_config:
    input:
        "lmp/pmf_replica_orientfree_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_colvars.inp",
    params:
        frag_atom_lo=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[0],
        frag_atom_hi=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[1],
        backbone_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[0],
        sidechain_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[1],
        z_center=lambda wc, input: pmf_grid_window_params(wc.species, int(wc.window))[0],
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        sample_every_steps=config["slab"]["pmf_sample_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_replica_orientfree_window_lmp:
    input:
        "lmp/pmf_replica_window.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_window.lmp",
    params:
        n_org_types=lambda wc, input: n_org_types(inserted_data_path(wc.species)),
        max_org_molid=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[0],
        frag_molid_lo=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[1],
        frag_molid_hi=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[2],
        cutoff=config["slab"]["merge_cutoff_angstrom"],
        kspace_accuracy=config["slab"]["merge_kspace_accuracy"],
        timestep_fs=config["slab"]["merge_nvt_timestep_fs"],
        temperature_K=config["temperature_K"],
        # Distinct seed range -- clear of both the replica pathway's
        # (100000+) and the jarzynski pathway's own per-replicate seeds,
        # so no pathway accidentally shares a velocity realization.
        velocity_seed=lambda wc: 300000 + int(wc.window),
        read_data="relaxed.data",
        colvars_config="pmf_replica_orientfree_colvars.inp",
        output_prefix="pmf_replica_orientfree_window",
        equilibration_steps=config["slab"]["pmf_orientfree_equilibration_steps"],
        production_steps=config["slab"]["pmf_orientfree_production_steps"],
        write_prefix="pmf_replica_orientfree_window_final",
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_replica_orientfree_window:
    input:
        lmp=f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_window.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_colvars.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_window.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_window_final.data",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    shell:
        # see lmp_pmf_replica_window's shell comment -- same bare-filename
        # fix, needed for the same reason.
        'cd "$(dirname {input.lmp})" && '
        'ln -sf "../../$(basename {input.data})" "$(basename {input.data})" && '
        'ln -sf "../../$(basename {input.coeffs})" "$(basename {input.coeffs})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule collect_pmf_replica_orientfree_traj:
    """Concatenates all pmf_n_windows orientfree windows' .colvars.traj
    into one file, after discarding each window's own equilibration-phase
    rows (pmf_orientfree_equilibration_steps) -- same convention as
    collect_pmf_replica_traj. Each window's x0_z_frag column (constant
    within that window, unique across windows) is enough to regroup rows
    by window downstream; there's no x0_orient column here since orient
    isn't under any bias (outputCenters only covers colvars actually
    restrained)."""
    input:
        trajs=lambda wc: expand(
            f"{SLAB_RES}/{{species}}/replica_orientfree/{{window}}/pmf_replica_orientfree_window.colvars.traj",
            species=[wc.species],
            window=range(config["slab"]["pmf_n_windows"]),
        ),
    output:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica_orientfree.colvars.traj",
    params:
        equilibration_steps=config["slab"]["pmf_orientfree_equilibration_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    run:
        header = None
        with open(output.traj, "w") as out_fh:
            for traj_path in input.trajs:
                with open(traj_path) as fh:
                    for line in fh:
                        if line.startswith("#"):
                            if header is None:
                                header = line
                                out_fh.write(line)
                            continue
                        if not line.strip():
                            continue
                        step = int(line.split()[0])
                        if step < params.equilibration_steps:
                            continue
                        out_fh.write(line)


rule analyze_orientfree_vs_coupling:
    """Per-window mean/std of the UNBIASED orient colvar, vs. what
    pmf_grid_window_params()'s assumed straight-line z<->orient coupling
    would have forced at that same z -- the actual answer to "does
    orientation relax independently of z." No MBAR here: this is a
    descriptive comparison, not a free-energy estimate."""
    input:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica_orientfree.colvars.traj",
    output:
        yaml=f"{SLAB_RES}/{{species}}/orient_independent_vs_coupling.yaml",
    params:
        n_windows=config["slab"]["pmf_n_windows"],
        orient_start=lambda wc, input: pmf_orientation_params(wc.species)[2],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    run:
        import numpy as np
        import yaml as _yaml

        data = np.loadtxt(input.traj, comments="#")
        _, z_frag, orient, x0_z = data[:, 0], data[:, 1], data[:, 2], data[:, 3]
        z0_start, z0_end = pmf_z0_bounds(wildcards.species)

        windows = []
        for target_z in np.unique(x0_z):
            mask = x0_z == target_z
            frac = (target_z - z0_start) / (z0_end - z0_start)
            orient_assumed = params.orient_start + (0.0 - params.orient_start) * frac
            orient_mean = float(orient[mask].mean())
            windows.append(dict(
                z_center=float(target_z),
                frac=float(frac),
                orient_mean_unbiased=orient_mean,
                orient_std_unbiased=float(orient[mask].std()),
                orient_assumed_coupling=float(orient_assumed),
                deviation=float(orient_mean - orient_assumed),
                n_samples=int(mask.sum()),
            ))
        windows.sort(key=lambda w: w["frac"])

        deviations = np.array([w["deviation"] for w in windows])
        summary = dict(
            n_windows=len(windows),
            mean_abs_deviation=float(np.abs(deviations).mean()),
            max_abs_deviation=float(np.abs(deviations).max()),
            rms_deviation=float(np.sqrt((deviations**2).mean())),
        )
        with open(output.yaml, "w") as fh:
            _yaml.safe_dump(dict(summary=summary, windows=windows), fh, sort_keys=False)


# ---------------------------------------------------------------------------
# "replica_free": the 4th chis_x_pmf candidate. Identical architecture to
# the orientfree diagnostic above (pmf_n_windows independent per-window
# runs, z_frag restrained only, orient left unbiased) but with its own,
# much longer dwell budget (pmf_replica_free_*, see config.yaml's comment)
# and -- unlike orientfree -- an actual compute_pmf_chis_* rule, since this
# pathway combines both fixes the "replica" vs. "orientfree" diagnosis
# this session called for: no wrong z<->orient coupling tax, AND enough
# per-window time for orient to actually equilibrate. Kept as a separate
# output tree (replica_free/, not replica_orientfree/) so the orientfree
# diagnostic's own short-dwell evidence stays untouched.
# ---------------------------------------------------------------------------


rule render_pmf_replica_free_colvars_config:
    input:
        "lmp/pmf_replica_orientfree_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_colvars.inp",
    params:
        frag_atom_lo=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[0],
        frag_atom_hi=lambda wc, input: fragment_atom_id_range(inserted_data_path(wc.species))[1],
        backbone_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[0],
        sidechain_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[1],
        z_center=lambda wc, input: pmf_grid_window_params(wc.species, int(wc.window))[0],
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        sample_every_steps=config["slab"]["pmf_sample_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_replica_free_window_lmp:
    input:
        "lmp/pmf_replica_window.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_window.lmp",
    params:
        n_org_types=lambda wc, input: n_org_types(inserted_data_path(wc.species)),
        max_org_molid=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[0],
        frag_molid_lo=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[1],
        frag_molid_hi=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[2],
        cutoff=config["slab"]["merge_cutoff_angstrom"],
        kspace_accuracy=config["slab"]["merge_kspace_accuracy"],
        timestep_fs=config["slab"]["merge_nvt_timestep_fs"],
        temperature_K=config["temperature_K"],
        # Distinct seed range -- clear of replica's (100000+), jarzynski's
        # (200000+), and orientfree's (300000+) per-window/replicate seeds,
        # so no pathway accidentally shares a velocity realization.
        velocity_seed=lambda wc: 400000 + int(wc.window),
        read_data="relaxed.data",
        colvars_config="pmf_replica_free_colvars.inp",
        output_prefix="pmf_replica_free_window",
        equilibration_steps=config["slab"]["pmf_replica_free_equilibration_steps"],
        production_steps=config["slab"]["pmf_replica_free_production_steps"],
        write_prefix="pmf_replica_free_window_final",
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_replica_free_window:
    input:
        lmp=f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_window.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_colvars.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_window.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_window_final.data",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    shell:
        # see lmp_pmf_replica_window's shell comment -- same bare-filename
        # fix, needed for the same reason.
        'cd "$(dirname {input.lmp})" && '
        'ln -sf "../../$(basename {input.data})" "$(basename {input.data})" && '
        'ln -sf "../../$(basename {input.coeffs})" "$(basename {input.coeffs})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule collect_pmf_replica_free_traj:
    """Concatenates all pmf_n_windows replica_free windows' .colvars.traj
    into one file, after discarding each window's own equilibration-phase
    rows -- same convention as collect_pmf_replica_orientfree_traj."""
    input:
        trajs=lambda wc: expand(
            f"{SLAB_RES}/{{species}}/replica_free/{{window}}/pmf_replica_free_window.colvars.traj",
            species=[wc.species],
            window=range(config["slab"]["pmf_n_windows"]),
        ),
    output:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica_free.colvars.traj",
    params:
        equilibration_steps=config["slab"]["pmf_replica_free_equilibration_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    run:
        header = None
        with open(output.traj, "w") as out_fh:
            for traj_path in input.trajs:
                with open(traj_path) as fh:
                    for line in fh:
                        if line.startswith("#"):
                            if header is None:
                                header = line
                                out_fh.write(line)
                            continue
                        if not line.strip():
                            continue
                        step = int(line.split()[0])
                        if step < params.equilibration_steps:
                            continue
                        out_fh.write(line)


rule compute_pmf_chis_replica_free:
    """Unlike the orientfree diagnostic, this pathway gets a real MBAR-based
    chis_x_pmf -- see scripts/compute_pmf_chis_replica_free.py for why it
    can't reuse compute_pmf_chis.py's parse_colvars_traj() (that helper
    requires an x0_orient center column whenever orient is logged at all,
    which doesn't exist here since orient carries no bias)."""
    input:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica_free.colvars.traj",
        box_data=f"{SLAB_RES}/{{species}}/relaxed.data",
        hexadecane_density=f"{SLAB_RES}/{{species}}/hexadecane_density.profile",
        segment_volume="results/segment_volume.yaml",
    output:
        chis=f"{SLAB_RES}/{{species}}/chis_pmf_replica_free.yaml",
        diagnostics=f"{SLAB_RES}/{{species}}/chis_pmf_replica_free_diagnostics.yaml",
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
        "../scripts/compute_pmf_chis_replica_free.py"


# ---------------------------------------------------------------------------
# "replica_free_bb": same independent-window, no-orientation-bias
# architecture and dwell budget as replica_free (pmf_replica_free_*
# equilibration/production steps, reused unchanged -- same protocol, only
# the anchor differs), but z_frag restrains the fragment's BACKBONE atoms
# only instead of the whole fragment. Added because replica_free's own
# MBAR diagnostics (healthy adjacent-window overlap 0.17-0.30, smooth
# monotonic free-energy profile 0 -> 65.1 kT for PAMA ST, no discontinuity
# at the window-111 convergence anomaly) ruled out sampling failure as the
# explanation for ST's still-implausible chis_x_pmf there (-25.56), leaving
# the z_frag colvar's definition itself (whole-fragment COM, including
# ST's bulky ~55-atom C18 side chain) as the leading suspect: forcing that
# whole floppy group's COM into the contact zone likely forces the side
# chain to compress toward the wall too, a steric penalty specific to this
# choice of reaction coordinate. Restraining the backbone COM only removes
# that coupling. Run for BOTH species (not just ST) to keep the two
# pathways' results directly comparable -- MMA's small, rigid side chain
# means it shouldn't matter much there, which is itself a useful check.
# ---------------------------------------------------------------------------


rule render_pmf_replica_free_bb_colvars_config:
    input:
        "lmp/pmf_replica_free_bb_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_colvars.inp",
    params:
        backbone_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[0],
        sidechain_atom_ids=lambda wc, input: pmf_orientation_params(wc.species)[1],
        z_center=lambda wc, input: pmf_grid_window_params_bb(wc.species, int(wc.window)),
        spring_k=config["slab"]["pmf_spring_k_kcal_per_mol_A2"],
        sample_every_steps=config["slab"]["pmf_sample_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_replica_free_bb_window_lmp:
    input:
        "lmp/pmf_replica_window.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_window.lmp",
    params:
        n_org_types=lambda wc, input: n_org_types(inserted_data_path(wc.species)),
        max_org_molid=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[0],
        frag_molid_lo=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[1],
        frag_molid_hi=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[2],
        cutoff=config["slab"]["merge_cutoff_angstrom"],
        kspace_accuracy=config["slab"]["merge_kspace_accuracy"],
        timestep_fs=config["slab"]["merge_nvt_timestep_fs"],
        temperature_K=config["temperature_K"],
        # Distinct seed range -- clear of replica_free's (400000+), and
        # every other pathway's per-window/replicate seeds.
        velocity_seed=lambda wc: 500000 + int(wc.window),
        read_data="relaxed.data",
        colvars_config="pmf_replica_free_bb_colvars.inp",
        output_prefix="pmf_replica_free_bb_window",
        equilibration_steps=config["slab"]["pmf_replica_free_equilibration_steps"],
        production_steps=config["slab"]["pmf_replica_free_production_steps"],
        write_prefix="pmf_replica_free_bb_window_final",
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_replica_free_bb_window:
    input:
        lmp=f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_window.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_colvars.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_window.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_window_final.data",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
        window=r"\d+",
    shell:
        # see lmp_pmf_replica_window's shell comment -- same bare-filename
        # fix, needed for the same reason. Confirmed live 2026-12-16: every
        # ST window of this rule failed with "Cannot open file relaxed.data"
        # before this fix (LAMMPS' CWD was the per-window dir, two levels
        # below where relaxed.data/merged_coeffs.lmp actually live).
        'cd "$(dirname {input.lmp})" && '
        'ln -sf "../../$(basename {input.data})" "$(basename {input.data})" && '
        'ln -sf "../../$(basename {input.coeffs})" "$(basename {input.coeffs})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule collect_pmf_replica_free_bb_traj:
    """Concatenates all pmf_n_windows replica_free_bb windows' .colvars.traj
    into one file, after discarding each window's own equilibration-phase
    rows -- same convention as collect_pmf_replica_free_traj."""
    input:
        trajs=lambda wc: expand(
            f"{SLAB_RES}/{{species}}/replica_free_bb/{{window}}/pmf_replica_free_bb_window.colvars.traj",
            species=[wc.species],
            window=range(config["slab"]["pmf_n_windows"]),
        ),
    output:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica_free_bb.colvars.traj",
    params:
        equilibration_steps=config["slab"]["pmf_replica_free_equilibration_steps"],
    wildcard_constraints:
        species="ST|MMA",
    localrule: True
    run:
        header = None
        with open(output.traj, "w") as out_fh:
            for traj_path in input.trajs:
                with open(traj_path) as fh:
                    for line in fh:
                        if line.startswith("#"):
                            if header is None:
                                header = line
                                out_fh.write(line)
                            continue
                        if not line.strip():
                            continue
                        step = int(line.split()[0])
                        if step < params.equilibration_steps:
                            continue
                        out_fh.write(line)


rule compute_pmf_chis_replica_free_bb:
    """Reuses compute_pmf_chis_replica_free.py UNCHANGED: that script's MBAR
    1D reweight over z_frag doesn't care what atom group z_frag physically
    is, only that it's a z-coordinate restrained by a harmonic bias with a
    logged center -- exactly true here too, just with z_frag now the
    backbone-only COM instead of the whole-fragment COM."""
    input:
        traj=f"{SLAB_RES}/{{species}}/pmf_replica_free_bb.colvars.traj",
        box_data=f"{SLAB_RES}/{{species}}/relaxed.data",
        hexadecane_density=f"{SLAB_RES}/{{species}}/hexadecane_density.profile",
        segment_volume="results/segment_volume.yaml",
    output:
        chis=f"{SLAB_RES}/{{species}}/chis_pmf_replica_free_bb.yaml",
        diagnostics=f"{SLAB_RES}/{{species}}/chis_pmf_replica_free_bb_diagnostics.yaml",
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
        "../scripts/compute_pmf_chis_replica_free.py"


# ---------------------------------------------------------------------------
# Pathway C ("jarzynski"): pmf_jarzynski_n_replicates INDEPENDENT reruns of
# the SAME cheap single-sweep scan (different velocity seeds), analyzed
# with pymbar.other_estimators.exp() on each replicate's total accumulated
# restraint work -- scripts/compute_pmf_chis_jarzynski.py.
# ---------------------------------------------------------------------------


rule render_pmf_colvars_config_jarzynski:
    input:
        "lmp/pmf_colvars.inp.template",
        inserted_data_path("{species}"),
        relaxed_data_path("{species}"),
        "results/segment_volume.yaml",
    output:
        f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_colvars_jarzynski.inp",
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
        replicate=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule render_pmf_scan_lmp_jarzynski:
    input:
        "lmp/pmf_scan.lmp.template",
        LMP_COMMON_TEMPLATE,
        inserted_data_path("{species}"),
    output:
        f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_scan_jarzynski.lmp",
    params:
        n_org_types=lambda wc, input: n_org_types(inserted_data_path(wc.species)),
        max_org_molid=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[0],
        frag_molid_lo=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[1],
        frag_molid_hi=lambda wc, input: insert_molid_info(inserted_data_path(wc.species))[2],
        cutoff=config["slab"]["merge_cutoff_angstrom"],
        kspace_accuracy=config["slab"]["merge_kspace_accuracy"],
        timestep_fs=config["slab"]["merge_nvt_timestep_fs"],
        temperature_K=config["temperature_K"],
        # Distinct per-replicate seed -- offset well clear of the replica
        # pathway's per-window seeds above.
        velocity_seed=lambda wc: 200000 + int(wc.replicate),
        read_data="relaxed.data",
        colvars_config="pmf_colvars_jarzynski.inp",
        output_prefix="pmf_jarzynski",
        total_steps=lambda wc: config["slab"]["pmf_steps_per_window"] * config["slab"]["pmf_n_windows"],
        write_prefix="pmf_jarzynski_final",
        dump_every_steps=config["slab"]["pmf_dump_every_steps"],
    wildcard_constraints:
        species="ST|MMA",
        replicate=r"\d+",
    localrule: True
    script:
        "../scripts/render_template.py"


rule lmp_pmf_scan_jarzynski:
    input:
        lmp=f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_scan_jarzynski.lmp",
        colvars_config=f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_colvars_jarzynski.inp",
        data=f"{SLAB_RES}/{{species}}/relaxed.data",
        coeffs=f"{SLAB_RES}/{{species}}/merged_coeffs.lmp",
    output:
        traj=f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_jarzynski.colvars.traj",
        data_out=f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_jarzynski_final.data",
    params:
        omp_threads=lambda wc, resources: resources.get("ompthreads", 1),
    wildcard_constraints:
        species="ST|MMA",
        replicate=r"\d+",
    shell:
        # see lmp_pmf_replica_window's shell comment -- same bare-filename
        # fix, needed for the same reason.
        'cd "$(dirname {input.lmp})" && '
        'ln -sf "../../$(basename {input.data})" "$(basename {input.data})" && '
        'ln -sf "../../$(basename {input.coeffs})" "$(basename {input.coeffs})" && '
        'LMP_BIN="$(command -v lmp_mpi || command -v lmp || command -v lmp_rccs)" && '
        '"$LMP_BIN" -sf omp -pk omp {params.omp_threads} -in "$(basename {input.lmp})"'


rule compute_pmf_chis_jarzynski:
    input:
        trajs=lambda wc: expand(
            f"{SLAB_RES}/{{species}}/jarzynski/{{replicate}}/pmf_jarzynski.colvars.traj",
            species=[wc.species],
            replicate=range(config["slab"]["pmf_jarzynski_n_replicates"]),
        ),
        box_data=f"{SLAB_RES}/{{species}}/relaxed.data",
        hexadecane_density=f"{SLAB_RES}/{{species}}/hexadecane_density.profile",
        segment_volume="results/segment_volume.yaml",
    output:
        chis=f"{SLAB_RES}/{{species}}/chis_pmf_jarzynski.yaml",
        diagnostics=f"{SLAB_RES}/{{species}}/chis_pmf_jarzynski_diagnostics.yaml",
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
        "../scripts/compute_pmf_chis_jarzynski.py"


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


rule combine_chis_pmf_variants:
    """Side-by-side comparison of the baseline single-sweep PMF route
    against all 5 alternative pathways (see the "Three parallel PMF-route
    fixes" plan and its successors, "New PMF-route pathway: independent-
    window replica dynamics with NO orientation restraint" and the
    backbone-anchored replica_free_bb pathway) --
    results/chis_pmf_comparison.yaml: {"baseline": {"A":.., "B":..},
    "longdwell": {...}, "replica": {...}, "jarzynski": {...},
    "replica_free": {...}, "replica_free_bb": {...}}. Deliberately separate
    from combine_chis_pmf (which stays untouched as the single already-
    wired-up baseline result) so this comparison rule can be added/removed
    without disturbing anything that already depends on
    results/chis_pmf.yaml."""
    input:
        baseline=expand(f"{SLAB_RES}/{{species}}/chis_pmf.yaml", species=["ST", "MMA"]),
        longdwell=expand(f"{SLAB_RES}/{{species}}/chis_pmf_longdwell.yaml", species=["ST", "MMA"]),
        replica=expand(f"{SLAB_RES}/{{species}}/chis_pmf_replica.yaml", species=["ST", "MMA"]),
        jarzynski=expand(f"{SLAB_RES}/{{species}}/chis_pmf_jarzynski.yaml", species=["ST", "MMA"]),
        replica_free=expand(f"{SLAB_RES}/{{species}}/chis_pmf_replica_free.yaml", species=["ST", "MMA"]),
        replica_free_bb=expand(f"{SLAB_RES}/{{species}}/chis_pmf_replica_free_bb.yaml", species=["ST", "MMA"]),
    output:
        comparison="results/chis_pmf_comparison.yaml",
    params:
        species=["ST", "MMA"],
    localrule: True
    run:
        import yaml

        label = {"ST": "A", "MMA": "B"}
        comparison = {}
        for variant in ["baseline", "longdwell", "replica", "jarzynski", "replica_free", "replica_free_bb"]:
            paths = getattr(input, variant)
            values = {}
            for species, chis_path in zip(params.species, paths):
                with open(chis_path) as fh:
                    values[label[species]] = yaml.safe_load(fh)["chis_x_pmf"]
            comparison[variant] = values
        with open(output.comparison, "w") as fh:
            yaml.safe_dump(comparison, fh, sort_keys=False)
