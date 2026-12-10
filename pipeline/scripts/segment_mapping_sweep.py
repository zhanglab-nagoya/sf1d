"""Does segment_volume.py's segments_per_repeat_unit mapping itself drift
with oligomer length, the same way delta_x(n) does (chi_oligomer_length_sweep)?

segment_volume.py's own docstring already flags the risk: it approximates a
repeat unit's molar volume with the WHOLE oligomer's melt density, "which
gets worse for shorter oligomer_length" -- end-cap atoms are a shrinking
fraction of total mass as n grows, so this approximation should only get
*better* with n, making this exactly the kind of n-dependence the chi_xS
sweep already checks for delta_x worth checking here too, rather than
trusting the production n=N_OLIGO point's mapping unexamined.

One point (one species, one oligomer length) at a time -- same split as
solubility_chi_sweep/combine_chi_oligomer_length_sweep, reusing the SAME
density.xvg those rules already require (no new MD beyond the chi_xS
sweep's own).

Run as a snakemake `script:` -- `snakemake` is injected (input/output/params).
"""

import yaml

from segment_volume import N_A, itp_molar_mass, read_xvg_density


def main():
    ff_dir = snakemake.config["forcefield_dir"]
    species = snakemake.params.species
    n_oligo = snakemake.params.n_oligo

    with open(snakemake.input.segment_volume) as fh:
        a3_nm3 = yaml.safe_load(fh)["a3_nm3"]

    density = read_xvg_density(snakemake.input.density)
    m_monomer = itp_molar_mass(f"{ff_dir}/monomers/PAMA_{species}.oplsaa.LigParGen.ff")
    v_repeat_nm3 = (m_monomer / N_A) / density * 1e24

    result = {
        "species": species,
        "n_oligo": n_oligo,
        "oligomer_density_kg_per_m3": density,
        "monomer_molar_mass_g_per_mol": m_monomer,
        "segments_per_repeat_unit": v_repeat_nm3 / a3_nm3,
    }
    with open(snakemake.output[0], "w") as fh:
        yaml.safe_dump(result, fh, sort_keys=False)


if __name__ == "__main__":
    main()
