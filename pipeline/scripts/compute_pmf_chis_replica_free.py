"""chis_x_pmf for the `replica_free` pathway: independently-equilibrated
per-window LAMMPS runs (same architecture as Pathway B's `replica`), but the
harmonic restrains `z_frag` only -- `orient` is left completely unbiased, so
there's no `pmf_grid_window_params()` z<->orient coupling tax to integrate
(see the "New PMF-route pathway: independent-window replica dynamics with NO
orientation restraint" plan for why `replica` alone isn't enough for ST).

Can't reuse compute_pmf_chis.py's parse_colvars_traj() here: it
unconditionally looks for an `x0_orient` restraint-center column whenever an
`orient` VALUE column is present, and raises if it's missing -- correct for
the 2-colvar pathways (`replica`, baseline, longdwell), but this pathway's
trajectories log `orient` as a plain value column with no center at all
(`step z_frag orient x0_z_frag`, no `x0_orient` -- Colvars' `outputCenters`
only emits a column for colvars actually under a `harmonic` bias). So this
script parses the trajectory directly instead, and calls
mbar_reweight_density() with orient_values=None for a plain 1D reweight over
z_frag -- methodologically the right call here anyway, since this pathway's
whole point is NOT conditioning the z-density on any assumed orientation.

Run as a snakemake `script:` -- `snakemake` is injected (input/output/params).
"""

import numpy as np
import yaml

from chis_geometry import read_data_header_and_substrate_z, classify_bins
from compute_pmf_chis import mbar_reweight_density, hexadecane_contact_bulk_ratio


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

    data = np.loadtxt(snakemake.input.traj, comments="#")
    _step, z_frag, _orient, z_center = data[:, 0], data[:, 1], data[:, 2], data[:, 3]

    bin_edges = np.arange(z_frag.min(), z_frag.max() + 0.5, 0.5)
    density, df_i = mbar_reweight_density(
        z_frag, z_center, params.spring_k, params.temperature_K, bin_edges,
        return_uncertainty=True,
    )
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

    upper_contact, lower_contact, bulk = classify_bins(
        bin_centers, lz, sub_zmin, sub_zmax, contact_width, bulk_margin
    )
    contact_mask = upper_contact | lower_contact
    if not contact_mask.any() or not bulk.any():
        raise ValueError(
            f"{species}: PMF scan's range doesn't reach both a contact bin and a bulk "
            "bin -- check the .colvars.traj's sampled z_frag range against its targets"
        )

    phi_contact_frag = float(density[contact_mask].mean())
    phi_bulk_frag = float(density[bulk].mean())
    dG_ads_over_kT = -float(np.log(phi_contact_frag / phi_bulk_frag))

    # See compute_pmf_chis.py's main() for the caveats on this
    # approximation (quadrature mean of MBAR's per-bin analytical SEM
    # within each region, not a rigorous joint-observable propagation).
    dG_ads_over_kT_sem = float(np.sqrt(
        np.mean(df_i[contact_mask] ** 2) + np.mean(df_i[bulk] ** 2)
    ))

    hex_contact, hex_bulk, hex_contact_sem, hex_bulk_sem = hexadecane_contact_bulk_ratio(
        snakemake.input.hexadecane_density, lz, sub_zmin, sub_zmax, contact_width, bulk_margin,
        params.chis_discard_fraction,
    )
    chis_x = -dG_ads_over_kT - float(np.log(hex_contact / hex_bulk))

    hex_term_sem = float(np.sqrt(
        (hex_contact_sem / hex_contact) ** 2 + (hex_bulk_sem / hex_bulk) ** 2
    ))
    chis_x_sem = float(np.sqrt(dG_ads_over_kT_sem ** 2 + hex_term_sem ** 2))

    with open(snakemake.output.chis, "w") as fh:
        yaml.safe_dump({"chis_x_pmf": chis_x, "chis_x_pmf_sem": chis_x_sem}, fh, sort_keys=False)
    with open(snakemake.output.diagnostics, "w") as fh:
        yaml.safe_dump(
            {
                "species": species,
                "substrate_zmin_A": sub_zmin,
                "substrate_zmax_A": sub_zmax,
                "box_lz_A": lz,
                "n_windows": int(len(np.unique(z_center))),
                "phi_contact_fragment_pmf": phi_contact_frag,
                "phi_bulk_fragment_pmf": phi_bulk_frag,
                "dG_ads_over_kT": dG_ads_over_kT,
                "dG_ads_over_kT_sem": dG_ads_over_kT_sem,
                "phi_contact_hexadecane": hex_contact,
                "phi_bulk_hexadecane": hex_bulk,
                "phi_contact_hexadecane_sem": hex_contact_sem,
                "phi_bulk_hexadecane_sem": hex_bulk_sem,
                "chis_x_pmf": chis_x,
                "chis_x_pmf_sem": chis_x_sem,
            },
            fh,
            sort_keys=False,
        )


if __name__ == "__main__":
    main()
