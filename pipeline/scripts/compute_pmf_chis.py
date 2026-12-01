"""Step 2 chis stage 6b: umbrella-sampling PMF fallback for chis_A/chis_B
(forcefield/chi_chis_from_md.md step 2's "cross-check" bullet), per
species -- see config.yaml's slab.pmf_* block and the "Umbrella-sampling
PMF fallback for chis_A / chis_B" plan for the full design/rationale.

    chis_x = -dG_ads(x)/kT - ln(phi_contact_hexadecane / phi_bulk_hexadecane)

with dG_ads(x)/kT := -ln[phi_contact(x)/phi_bulk(x)] (standard convention,
negative = favorable). The leading minus on dG_ads(x)/kT is required to
match compute_chis.py's own, already-validated direct-density formula
(chis_x = ln[phi_contact,x/phi_bulk,x] - ln[phi_contact,S/phi_bulk,S],
tested against sf1d's own dilute-limit Langmuir relation
phi(wall)/phi_bulk ~= exp(chis)) -- an earlier version of this line
omitted it, which silently flipped the sign of the fragment's
contribution to chis_x (a strongly, favorably adsorbing fragment would
have come out with chis_x strongly NEGATIVE instead of POSITIVE).

dG_ads(x)/kT comes from MBAR-reweighting the Colvars harmonic-umbrella
scan (rules/step2_pmf.smk's lmp_pmf_scan, one species' fragment only --
see config.yaml's slab.pmf_* comment for why the fragment alone needs
this and hexadecane doesn't). The hexadecane term is recomputed HERE,
independently, from that SAME species' own ordinary unbiased production
output (results/slab/{species}/hexadecane_density.profile) -- not read
from results/chis_diagnostics.yaml, deliberately: that file is produced
by compute_chis's single rule bundling BOTH species via expand(), so
depending on it here would make this (per-species, meant to run before
the other species' own production is even done -- see the plan's
"Practical note on sequencing") block on BOTH species' production
finishing. Re-deriving the hexadecane term from this species' own
profile (same classify_bins/discard_fraction logic as compute_chis.py,
imported from chis_geometry.py) keeps this script's dependencies scoped
to exactly this species, at the cost of a little duplicated arithmetic
(not duplicated logic -- the shared helpers live in chis_geometry.py).

Run as a snakemake `script:` -- `snakemake` is injected (input/output/params).
"""

import numpy as np
import yaml
import pymbar

from chis_geometry import read_data_header_and_substrate_z, classify_bins, parse_density_profile


def hexadecane_contact_bulk_ratio(hexadecane_path, lz, sub_zmin, sub_zmax, contact_width, bulk_margin, discard_fraction):
    """Same windowed-average + discard-fraction treatment compute_chis.py's
    compute_species_chis() uses for hexadecane -- hexadecane has hundreds
    of molecules per box, so (unlike the fragment) this is already
    well-sampled by the ordinary unbiased production run; no PMF needed
    for this term.

    hexadecane_density.profile's own bins (from the ordinary unbiased
    production run's `fix ave/chunk`, spanning the whole box at ~1 A
    resolution) are NOT the same array as the PMF's own fine 0.5 A
    bin_centers (spanning only the scanned z range, built fresh in
    main() for MBAR-reweighting the fragment's biased samples) -- these
    were never meant to coincide, so classify_bins is called here again,
    directly on hex_coords, instead of reusing a mask built for a
    different bin array."""
    ts, hex_coords, hex_dens = parse_density_profile(hexadecane_path)
    upper_contact, lower_contact, bulk = classify_bins(hex_coords, lz, sub_zmin, sub_zmax, contact_width, bulk_margin)
    contact_mask = upper_contact | lower_contact
    n_windows = len(ts)
    n_discard = int(round(discard_fraction * n_windows))
    hex_dens = hex_dens[n_discard:]
    hex_contact = hex_dens[:, contact_mask].mean(axis=1).mean()
    hex_bulk = hex_dens[:, bulk].mean(axis=1).mean()
    return float(hex_contact), float(hex_bulk)


def parse_colvars_traj(traj_path):
    """Colvars' plain-text trajectory output (`colvarsTrajFrequency` in
    lmp/pmf_colvars.inp.template): a `#`-commented header naming each
    column, then one row per logged step. Returns
    (steps, z_frag, z_frag_center, orient, orient_center) -- the last two
    are None when the trajectory has only the single `z_frag` colvar (the
    original, already-validated single-colvar scans), and the actual
    `orient`/`x0_orient` arrays when it's one of the two-colvar
    orientation-fix scans (lmp/pmf_colvars.inp.template's second colvar,
    per the "Fix the PMF scan's contact-region sampling failure via a
    driven orientation collective variable" plan) -- both cases are
    handled by the same mbar_reweight_density() below.

    NOT YET CONFIRMED LIVE: the exact column name Colvars uses for
    `outputCenters on` on a `harmonic` bias (the restraint center active
    at each step) -- the refman documents `outputCenters` as a keyword
    but not its exact trajectory column header. This parser is written
    defensively: it reports every column name it actually finds if the
    expected ones ("z_frag" for the colvar value, something containing
    "z_frag" and differing from it for the center) aren't present, so the
    first real run immediately reveals the right name to hardcode here
    rather than silently misparsing."""
    with open(traj_path) as fh:
        lines = fh.readlines()
    header = None
    rows = []
    for line in lines:
        if line.startswith("#"):
            header = line.lstrip("#").split()
            continue
        if not line.strip():
            continue
        rows.append(line.split())
    if header is None:
        raise ValueError(f"{traj_path}: no header line found")
    data = np.array(rows, dtype=float)
    columns = {name: data[:, i] for i, name in enumerate(header)}

    if "step" not in columns:
        raise ValueError(f"{traj_path}: expected a 'step' column, got {header}")
    if "z_frag" not in columns:
        raise ValueError(f"{traj_path}: expected a 'z_frag' column (the colvar value), got {header}")

    def center_column(value_name):
        candidates = [
            name for name in header
            if name != value_name and value_name in name
        ]
        if len(candidates) != 1:
            raise ValueError(
                f"{traj_path}: expected exactly one restraint-center column alongside "
                f"'{value_name}' (from `outputCenters on`), found candidates {candidates} "
                f"in header {header} -- confirm the real column name against a live run "
                "and hardcode it here."
            )
        return columns[candidates[0]]

    z_center = center_column("z_frag")

    if "orient" in columns:
        orient = columns["orient"]
        orient_center = center_column("orient")
    else:
        orient, orient_center = None, None

    return columns["step"], columns["z_frag"], z_center, orient, orient_center


def mbar_reweight_density(
    z_values, centers, spring_k_kcal_per_mol_A2, temperature_K, bin_edges,
    orient_values=None, orient_centers=None, orient_spring_k_kcal_per_mol_A2=None,
):
    """MBAR over the harmonic-umbrella windows (grouped by distinct
    `centers` values, Colvars' targetNumStages already enumerates these
    as the trajectory's own recorded restraint center -- see
    parse_colvars_traj), via pymbar's `FES` (free-energy-surface) class.
    Returns p(z) normalized over bin_edges (a probability density,
    integrates to 1 over the full scanned range).

    When `orient_values`/`orient_centers` are given (the two-colvar
    orientation-fix scans), each window's reduced potential gains the
    SECOND quadratic bias term for `orient` vs. its own per-window target
    -- the harmonic multi-colvar form (Colvars refman sec_colvarbias.html
    eq. 46): V = (k/2) sum_i [(xi_i - xi0_i)/w_i]^2, one shared spring
    constant, width=1 for both colvars (confirmed by the smoke test's
    "force constant ... rescaled to 10 according to the specified width
    (1)" log line) -- so `orient_spring_k_kcal_per_mol_A2` defaults to the
    SAME `spring_k_kcal_per_mol_A2` unless overridden. Grouping windows by
    `centers` (z_frag's own center) alone is still correct here: both
    colvars' targets move together, once per stage, so z_frag's center is
    already a unique per-window index regardless of orient's target. The
    marginal density returned is still over z_frag only -- orient is
    integrated out, not binned -- since that's the only coordinate
    compute_chis's contact/bulk regions are defined on.

    NOT YET CONFIRMED LIVE: this targets pymbar 4.x's `FES` API
    (`generate_fes`/`get_fes`, histogram estimator) -- envs/analysis.yaml
    pins pymbar from conda-forge without a version floor, so confirm this
    API still matches whatever version actually resolves (pymbar 3.x's
    PMF class has a similar but not identical interface) as part of the
    plan's pilot-scan verification step, before trusting the full scan.
    """
    kB_kcal_per_mol_K = 0.0019872041
    kT = kB_kcal_per_mol_K * temperature_K

    unique_centers = np.unique(centers)
    n_windows = len(unique_centers)
    window_mask = [centers == c for c in unique_centers]
    window_z = [z_values[m] for m in window_mask]
    n_k = np.array([len(w) for w in window_z])
    all_z = np.concatenate(window_z)
    sample_window = np.repeat(np.arange(n_windows), n_k)

    has_orient = orient_values is not None
    if has_orient:
        all_orient = np.concatenate([orient_values[m] for m in window_mask])
        # one orient target per window -- constant within a window by
        # construction (the harmonic bias only moves it between stages),
        # so the first sample's recorded target represents the whole window.
        window_orient_center = np.array([orient_centers[m][0] for m in window_mask])
        if orient_spring_k_kcal_per_mol_A2 is None:
            orient_spring_k_kcal_per_mol_A2 = spring_k_kcal_per_mol_A2

    # u_kn[i, n]: reduced potential of window i's harmonic bias,
    # evaluated on every sample n pooled across all windows (MBAR's
    # standard input shape) -- recovered analytically from the known
    # spring constant/center(s), no extra Colvars output needed for this.
    u_kn = np.zeros((n_windows, len(all_z)))
    for i, c in enumerate(unique_centers):
        u_kn[i, :] = 0.5 * spring_k_kcal_per_mol_A2 * (all_z - c) ** 2 / kT
        if has_orient:
            u_kn[i, :] += (
                0.5 * orient_spring_k_kcal_per_mol_A2
                * (all_orient - window_orient_center[i]) ** 2 / kT
            )
    # u_n: the bias each sample was actually generated under (its own
    # window's row of u_kn) -- what FES.generate_fes needs to know which
    # energy to subtract per sample.
    u_n = u_kn[sample_window, np.arange(len(all_z))]

    fes = pymbar.FES(u_kn, n_k, verbose=False)
    fes.generate_fes(u_n, all_z, fes_type="histogram", histogram_parameters={"bin_edges": bin_edges})

    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    result = fes.get_fes(bin_centers, reference_point="from-lowest", uncertainty_method=None)
    f_i = np.asarray(result["f_i"])  # dimensionless (kT) free energy per bin, NaN where unsampled

    with np.errstate(over="ignore", invalid="ignore"):
        p = np.exp(-f_i)
    p = np.nan_to_num(p, nan=0.0)
    total = p.sum()
    if total <= 0:
        raise ValueError("mbar_reweight_density: reweighted density is all zero/NaN -- check window overlap")
    return p / total


def main():
    params = snakemake.params
    species = snakemake.wildcards.species

    with open(snakemake.input.segment_volume) as fh:
        seg_vol = yaml.safe_load(fh)

    lz, sub_zmin, sub_zmax = read_data_header_and_substrate_z(
        snakemake.input.box_data, params.n_sub_types
    )
    a_angstrom = seg_vol["a3_nm3"] ** (1.0 / 3.0) * 10.0
    contact_width = params.contact_width_a * a_angstrom
    bulk_margin = params.bulk_margin_a * a_angstrom

    steps, z_frag, centers, orient, orient_centers = parse_colvars_traj(snakemake.input.traj)

    # Fine bins spanning the scanned range, for the MBAR-reweighted
    # density -- NOT the same bins as compute_chis.py's 1 A density
    # profile (that's an independent, coarser discretization choice; the
    # contact/bulk REGION definitions below are shared, the bin width
    # used to resolve the PMF within those regions doesn't need to be).
    bin_edges = np.arange(z_frag.min(), z_frag.max() + 0.5, 0.5)

    density = mbar_reweight_density(
        z_frag, centers, params.spring_k, params.temperature_K, bin_edges,
        orient_values=orient, orient_centers=orient_centers,
    )
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    upper_contact, lower_contact, bulk = classify_bins(
        bin_centers, lz, sub_zmin, sub_zmax, contact_width, bulk_margin
    )
    contact_mask = upper_contact | lower_contact
    if not contact_mask.any() or not bulk.any():
        raise ValueError(
            f"{species}: PMF scan's range doesn't reach both a contact bin and a bulk "
            "bin -- the scan likely didn't run long/stiff enough per window to actually "
            "reach its targets (check the .colvars.traj's sampled z_frag range against "
            "its targetCenters), not a z0_start/z0_end placement issue"
        )

    phi_contact_frag = float(density[contact_mask].mean())
    phi_bulk_frag = float(density[bulk].mean())
    dG_ads_over_kT = -float(np.log(phi_contact_frag / phi_bulk_frag))

    hex_contact, hex_bulk = hexadecane_contact_bulk_ratio(
        snakemake.input.hexadecane_density, lz, sub_zmin, sub_zmax, contact_width, bulk_margin,
        params.chis_discard_fraction,
    )
    chis_x = -dG_ads_over_kT - float(np.log(hex_contact / hex_bulk))

    with open(snakemake.output.chis, "w") as fh:
        yaml.safe_dump({"chis_x_pmf": chis_x}, fh, sort_keys=False)
    with open(snakemake.output.diagnostics, "w") as fh:
        yaml.safe_dump(
            {
                "species": species,
                "substrate_zmin_A": sub_zmin,
                "substrate_zmax_A": sub_zmax,
                "box_lz_A": lz,
                "n_windows": int(len(np.unique(centers))),
                "phi_contact_fragment_pmf": phi_contact_frag,
                "phi_bulk_fragment_pmf": phi_bulk_frag,
                "dG_ads_over_kT": dG_ads_over_kT,
                "phi_contact_hexadecane": hex_contact,
                "phi_bulk_hexadecane": hex_bulk,
                "chis_x_pmf": chis_x,
            },
            fh,
            sort_keys=False,
        )


if __name__ == "__main__":
    main()
