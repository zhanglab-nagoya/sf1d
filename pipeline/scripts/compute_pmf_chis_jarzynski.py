"""Pathway C ("jarzynski") of the "Three parallel PMF-route fixes" plan:
chis_A/chis_B from the SAME single-sweep scan as compute_pmf_chis.py's
baseline, but analyzed as a nonequilibrium-work (Jarzynski-equality)
problem instead of MBAR -- pmf_jarzynski_n_replicates INDEPENDENT reruns
(config.yaml's slab.pmf_jarzynski_n_replicates, different velocity seeds,
rules/step2_pmf.smk's render_pmf_scan_lmp_jarzynski/lmp_pmf_scan_jarzynski),
each one forward work value w_F, combined via
pymbar.other_estimators.exp() (one-sided exponential averaging, valid for
independent nonequilibrium trajectories -- unlike re-analyzing ONE
existing swept trajectory with Jarzynski/BAR, which would reuse the exact
same non-equilibrated per-window samples MBAR already used and could not
escape the same violated assumption; see the plan's Context section).

Per-replicate forward work: Colvars' harmonic bias jumps its (z_frag,
orient) centers discretely between stages (confirmed this session --
LAMMPS logs "Moving restraint ... stage N : setting centers to {...} at
step M", not a smooth ramp), so this is a staged/instantaneous-switching
work accumulation, not a continuous force-times-velocity integral: at
each logged stage transition, W += V_new(x) - V_old(x), evaluated at the
first sample recorded under the NEW centers (the configuration barely
moves across one `colvarsTrajFrequency` interval, so this is the
standard discrete-switching work estimator).

Run as a snakemake `script:` -- `snakemake` is injected (input/output/params).
"""

import numpy as np
import yaml
import pymbar.other_estimators as other_estimators

from chis_geometry import read_data_header_and_substrate_z
from compute_pmf_chis import parse_colvars_traj, hexadecane_contact_bulk_ratio


def replicate_forward_work(traj_path, spring_k_kcal_per_mol_A2, temperature_K):
    """Total forward work (kT units) for one replicate's full sweep from
    its first window (bulk-ish) to its last (contact), per this module's
    docstring."""
    kB_kcal_per_mol_K = 0.0019872041
    kT = kB_kcal_per_mol_K * temperature_K

    _, z_frag, z_center, orient, orient_center = parse_colvars_traj(traj_path)
    has_orient = orient is not None

    def bias_energy(z, z0, o, o0):
        e = 0.5 * spring_k_kcal_per_mol_A2 * (z - z0) ** 2
        if has_orient:
            e += 0.5 * spring_k_kcal_per_mol_A2 * (o - o0) ** 2
        return e / kT

    transitions = np.flatnonzero(np.diff(z_center) != 0) + 1  # index of first sample under each NEW center
    W = 0.0
    for i in transitions:
        z_old0, z_new0 = z_center[i - 1], z_center[i]
        o_old0 = orient_center[i - 1] if has_orient else None
        o_new0 = orient_center[i] if has_orient else None
        z_x, o_x = z_frag[i], (orient[i] if has_orient else None)
        V_old = bias_energy(z_x, z_old0, o_x, o_old0)
        V_new = bias_energy(z_x, z_new0, o_x, o_new0)
        W += V_new - V_old
    return float(W)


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

    w_F = np.array([
        replicate_forward_work(traj_path, params.spring_k, params.temperature_K)
        for traj_path in snakemake.input.trajs
    ])

    result = other_estimators.exp(w_F, compute_uncertainty=True, is_timeseries=False)
    dG_ads_over_kT = float(result["Delta_f"])
    dG_ads_over_kT_uncertainty = float(result["dDelta_f"])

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
                "n_replicates": int(len(w_F)),
                "forward_work_kT": [float(w) for w in w_F],
                "forward_work_mean_kT": float(w_F.mean()),
                "forward_work_std_kT": float(w_F.std()),
                "dG_ads_over_kT": dG_ads_over_kT,
                "dG_ads_over_kT_uncertainty": dG_ads_over_kT_uncertainty,
                "phi_contact_hexadecane": hex_contact,
                "phi_bulk_hexadecane": hex_bulk,
                "chis_x_pmf": chis_x,
            },
            fh,
            sort_keys=False,
        )


if __name__ == "__main__":
    main()
