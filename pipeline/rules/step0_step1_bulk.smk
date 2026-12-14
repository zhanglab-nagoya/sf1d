"""Step 0 (segment size) + Step 1 (chi_AS, chi_BS): bulk hexadecane and
capped ST/MMA oligomer "melt" boxes, GROMACS em -> nvt -> squeeze -> npt,
then read off density (step0) and cohesive energy density / solubility
parameter (step1).

STATUS: runs end-to-end through both segment_volume (step0) and chi.yaml
(step1) targets. The nvt->squeeze->npt chain and run lengths were
validated via standalone gmx_mpi benchmarking (not yet re-confirmed
through this exact rule chain) on 2026-11-05: HEX and ST10 both
reach/overshoot their real liquid density within the squeeze phase and
relax to a stable plateau within ~30 ps of switching back to ref_p=1 bar
(HEX: ~748 kg/m^3 vs. a ~770 kg/m^3 literature reference -- a normal
few-percent OPLS/L-OPLS deviation, not a red flag).

solubility_chi's cohesive-energy-density numbers, current as of the
2026-11-16 fix below: delta_HEX=15.10, delta_ST=11.22, delta_MMA=13.04
MPa^0.5, chi_AS=1.83, chi_BS=0.51. These predate this branch's own
2026-11-12-PAMA-parameters monomer update (0c95c99/b3fca9f) -- they're
carried over from the companion 2026-10-29-sf1d checkout purely as the
pre-update reference point; this repo's own results/chi.yaml needs
regenerating from scratch through the rule chain below (ported from
2026-10-29-sf1d on 2026-12-07) before trusting a number here.

**2026-11-05 run was methodologically broken, not just noisy:**
delta_HEX=14.06, delta_ST=11.44, delta_MMA=14.12, chi_AS=0.83, chi_BS~0.
chi_BS coming out ~0 (MMA's melt looking exactly as cohesive as plain
hexadecane) turned out to be a real artifact, confirmed live 2026-11-16
via energy decomposition (gmx energy LJ-14/Coulomb-14/LJ-(SR)/
Coulomb-(SR)/Coul.-recip.): an UNRESTRAINED floppy 10-mer collapses onto
itself over vacuum_nvt's 100 ps, self-solvating its own polar groups
intramolecularly almost as effectively as the real liquid phase does
intermolecularly -- MMA10's vacuum Coulomb(SR) (-1304 kJ/mol) nearly
equaled the liquid's per-molecule Coulomb(SR) (-1319 kJ/mol), collapsing
the vacuum/liquid energy gap the whole CED method depends on. ST10 showed
the same mechanism, just diluted by its large nonpolar C18 side chain
(LJ(SR) only ~50% cancelled, vs. MMA's near-total Coulomb(SR)
cancellation). Fixed by adding a one-sided pull restraint (see
vacuum_nvt's docstring and mdp/vacuum_nvt.mdp) that stops the chain
folding below roughly an extended conformation without rigidly freezing
it. Two bugs surfaced getting this restraint to actually work, both
confirmed live: grompp's `-n` suppresses its own auto-generated "System"
index group (had to be written explicitly into the custom .ndx), and
GROMACS's `flat-bottom` pull type restrains ABOVE the target distance,
not below it -- `flat-bottom-high` is the one-sided-below type actually
wanted here.

chi_AS still coming out noticeably larger than chi_BS (the polar-ester
MMA binding hexadecane better than the alkyl-rich ST does) remains the
opposite of naive "like dissolves like" intuition, and the fix above
didn't change that ordering (if anything, sharpened it). Not yet
resolved -- directionally plausible (ST10's comb architecture, a C18 side
chain hanging off every backbone unit, packs less efficiently than linear
hexadecane than naive "alkyl similarity" reasoning would suggest) but
could also still be under-sampling (bulk_npt's 200 ps production window
may be too short for ST10's floppier chains to reach a conformationally
representative ensemble even though density itself plateaus much
faster). This is exactly the known limitation forcefield/chi_chis_from_md.md's
step 1 already calls out ("primary, cheap" solubility-parameter route,
with alchemical TI/BAR and single-chain R_g matching as listed
refinements) -- not a reason to block on this before moving on, but a
reason to sanity-check these specific numbers again at step 3's
full-chain MD comparison before trusting them in isolation.
"""

RES = "results/bulk"


def itp_molar_mass(itp_path):
    """Sum of [ atoms ] masses (column 8) from a GROMACS .itp -- used by
    bulk_pack/bulk_pack_hex to size each species' melt box from
    n_chains x molar_mass / target_density."""
    mass = 0.0
    in_atoms = False
    with open(itp_path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("["):
                in_atoms = s.lower().startswith("[ atoms")
                continue
            if not in_atoms or not s or s.startswith(";"):
                continue
            fields = s.split()
            if len(fields) >= 8:
                mass += float(fields[7])
    return mass


rule build_itp_oligomer:
    """Capped ST/MMA oligomer topology via polyply gen_params. n_oligo
    wildcard added 2026-12-07 for the oligomer-length sweep (see
    solubility_chi_sweep below); the production target still just pins
    n_oligo=N_OLIGO wherever it's requested (segment_volume, solubility_chi)."""
    input:
        ff=[
            f"{FF_DIR}/monomers/PAMA_{{species}}.oplsaa.LigParGen.ff",
            f"{FF_DIR}/monomers/CH3.ff",
            f"{FF_DIR}/monomers/CH3n.ff",
            f"{FF_DIR}/PAMA_ST_MMA.oplsaa.LigParGen_links.ff",
        ],
    output:
        itp=f"{RES}/{{species}}/{{n_oligo}}/{{species}}{{n_oligo}}.itp",
    wildcard_constraints:
        species="ST|MMA",
        n_oligo=r"\d+",
    conda:
        "../envs/polyply.yaml"
    localrule: True
    params:
        # polyply's -seq takes "resname:n_blocks" tokens (current PyPI
        # release, 1.8.0) -- not a flat space-repeated list of names.
        # CH3n on BOTH ends, not CH3 -- confirmed live 2026-11-12: CH3.ff's
        # plain literature OPLS charges (C -0.3029, H 0.0694 x3) sum to
        # -0.0947, while CH3n.ff's are the same values uniformly shifted by
        # +0.023675/atom to sum to exactly 0 (PAMA_ST_MMA.oplsaa.LigParGen_
        # links.ff bonds CH3 and CH3n identically to either backbone
        # attachment carbon, so they're structurally interchangeable -- CH3
        # itself is never used again, kept only as the other half of that
        # now-unused correction pair). This is why every oligomer/fragment
        # built here carried a net charge of exactly -0.0947 e and every
        # LAMMPS run warned "System is not charge neutral" regardless of
        # species.
        seq=lambda wc: f"CH3n:1 {wc.species}:{wc.n_oligo} CH3n:1",
        name=lambda wc: f"{wc.species}{wc.n_oligo}",
    shell:
        "polyply gen_params -name {params.name} -f {input.ff} "
        "-o {output.itp} -seq {params.seq}"


rule bulk_itp_hex:
    """Hexadecane is already a complete itp (forcefield/solvent/hexadecane.itp).
    n_oligo wildcard added 2026-12-07 only so HEX's path shape matches
    ST/MMA's generic downstream rules -- HEX has no oligomer-length concept
    and is only ever actually requested at n_oligo=N_OLIGO (10), so this
    rule only ever produces that one (otherwise-redundant) copy."""
    input:
        f"{FF_DIR}/solvent/hexadecane.itp",
    output:
        f"{RES}/HEX/{{n_oligo}}/HEX.itp",
    wildcard_constraints:
        n_oligo=r"\d+",
    localrule: True
    shell:
        "cp {input} {output}"


rule bulk_top:
    """Written BEFORE bulk_pack (reordered 2026-12-07, was after): bulk_pack
    now builds the melt box via polyply's own -dens/-box system generation,
    which needs this topology's [ molecules ] count as an input rather than
    the other way around. This drops the old safety net that derived
    n_chains from box0.gro's real atom count -- that existed because gmx
    insert-molecules' (later packmol's) placement success was non-
    deterministic (confirmed live 2026-11-04: the exact same settings placed
    all 40 ST10 copies once, only 39 the next time). polyply's system
    generation instead grows exactly the molecule count this file specifies
    (bulk_n_chains(species, n_oligo)) -- if it can't fit them within its own
    -mi/-mir budget it fails loudly (gen_coords error) rather than silently
    writing a short box, so there is no analogous silent-mismatch risk to
    guard against here; verify this holds once the polyply-based bulk_pack
    is actually run (see its docstring's verification note)."""
    input:
        itp=lambda wc: f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
        ff_itp=f"{FF_DIR}/oplsaa.ff/forcefield.itp",
        nb=f"{FF_DIR}/custom-ffnonbonded.itp",
    output:
        top=f"{RES}/{{species}}/{{n_oligo}}/topol.top",
    wildcard_constraints:
        n_oligo=r"\d+",
    localrule: True
    params:
        n_chains=lambda wc: bulk_n_chains(wc.species, wc.n_oligo),
        mol=lambda wc: molname(wc.species, wc.n_oligo),
    run:
        import os

        ff_itp_rel = os.path.relpath(input.ff_itp, os.path.dirname(output.top))
        nb_rel = os.path.relpath(input.nb, os.path.dirname(output.top))
        itp_rel = os.path.basename(input.itp)
        with open(output.top, "w") as fh:
            fh.write(f'#include "{ff_itp_rel}"\n')
            fh.write(f'#include "{nb_rel}"\n')
            fh.write(f'#include "{itp_rel}"\n\n')
            fh.write("[ system ]\n")
            fh.write(f"{params.mol} bulk box\n\n")
            fh.write("[ molecules ]\n")
            fh.write(f"{params.mol}    {params.n_chains}\n")


rule single_top:
    """n=1 topology, for resolving one molecule's real geometry before
    replicating it (see single_mol_em / bulk_pack below)."""
    input:
        itp=lambda wc: f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
        ff_itp=f"{FF_DIR}/oplsaa.ff/forcefield.itp",
        nb=f"{FF_DIR}/custom-ffnonbonded.itp",
    output:
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
    wildcard_constraints:
        n_oligo=r"\d+",
    localrule: True
    params:
        mol=lambda wc: molname(wc.species, wc.n_oligo),
    run:
        import os

        ff_itp_rel = os.path.relpath(input.ff_itp, os.path.dirname(output.top))
        nb_rel = os.path.relpath(input.nb, os.path.dirname(output.top))
        itp_rel = os.path.basename(input.itp)
        with open(output.top, "w") as fh:
            fh.write(f'#include "{ff_itp_rel}"\n')
            fh.write(f'#include "{nb_rel}"\n')
            fh.write(f'#include "{itp_rel}"\n\n')
            fh.write("[ system ]\n")
            fh.write(f"single {params.mol}\n\n")
            fh.write("[ molecules ]\n")
            fh.write(f"{params.mol}    1\n")


rule single_mol_raw:
    """One isolated ST10/MMA10 molecule via polyply gen_coords, in a big
    empty box. See single_mol_em below for why this needs fixing up before
    it's usable."""
    input:
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
        itp=lambda wc: f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/single0.gro",
    wildcard_constraints:
        species="ST|MMA",
        n_oligo=r"\d+",
    conda:
        "../envs/polyply.yaml"
    localrule: True
    shell:
        "polyply gen_coords -p {input.top} -o {output.gro} -box 5.0 5.0 5.0"


rule single_mol_raw_hex:
    """HEX already has a correctly-built single-molecule structure
    (forcefield/solvent/hexadecane.itp's companion .gro, from LigParGen) --
    center it in a box instead of asking polyply to invent one. n_oligo
    wildcard (2026-12-07) only for path-shape uniformity with ST/MMA --
    see bulk_itp_hex's docstring."""
    input:
        gro=f"{FF_DIR}/solvent/hexadecane.gro",
    output:
        gro=f"{RES}/HEX/{{n_oligo}}/single0.gro",
    wildcard_constraints:
        n_oligo=r"\d+",
    shell:
        "gmx_mpi editconf -f {input.gro} -o {output.gro} -c -box 5.0 5.0 5.0"


rule single_mol_em:
    """Resolve the single molecule's real geometry before replicating it.
    confirmed live 2026-11-04: polyply's gen_coords (both the PyPI release
    and the jotelha/polyply_1.0 "2026-10-28-PAMA-parameters" fork) builds de
    novo 3D structure for these all-atom OPLS oligomers/hexadecane with
    severely wrong local geometry -- bond-length-scale distances off by
    2-3x, hundreds of sub-0.05 nm atom clashes per molecule -- regardless of
    whether it's one isolated molecule or many packed together. Plain
    unconstrained steepest descent with a small step (mdp/em.mdp) resolves
    a single molecule cleanly (verified: ST10 -> 4.4e3 kJ/mol, MMA10 ->
    3.2e3 kJ/mol, both physically sane). This EM'd single molecule, not the
    raw single0.gro, is what bulk_pack replicates via gmx insert-molecules."""
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/single0.gro",
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
        mdp="mdp/em.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/single_em.gro",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/single_em.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/single_em",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/single_em.rendered.mdp",
    threads: 8
    run:
        render_mdp(input.mdp, params.mdp_rendered, em_nsteps=config["bulk"]["em_nsteps"])
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.gro} -p {input.top} "
            "-o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule bulk_pack:
    """Melt box initial configuration via polyply's own -box system
    generation (2026-12-07, replacing packmol), built straight from
    bulk_top's topol.top (which already carries the real [ molecules ]
    count) -- grows each molecule by its own per-residue random walk +
    backmapping rather than packing rigid whole-molecule copies, which is
    what polyply is actually meant for and should handle comb/branched side
    chains (ST's C18 tail) without the packmol box-margin tuning that
    turned out to be needed per n_oligo.

    -box only, NOT -dens too: confirmed live 2026-12-07 that polyply's CLI
    treats them as mutually exclusive ("argument -dens: not allowed with
    argument -box", exit code 2) -- they're two alternative ways to size
    the SAME box, not independent controls.

    Box size computed PER SPECIES from n_chains x molar mass /
    target_density_kg_per_m3 x bulk_pack_volume_margin (2026-12-07, fix #2;
    replaces a single shared, deliberately oversized box_nm=[10,10,10] used
    for every species/length) -- confirmed live that the oversized-box
    version does NOT reach a stable, packmol-consistent density within the
    squeeze/NPT budget even for the already-validated n_oligo=10 case: ST10
    plateaued at only ~799 kg/m^3 (vs. 862.9 kg/m^3 packmol-built) with NPT
    pressure still drifting more negative block over block (-0.27 -> -6.8
    -> -7.2 bar across three 100 ps windows, not stabilizing), confirmed
    visually too (OVITO: large persistent holes in the melt that never
    close). Diagnosis: polyply's random-walk placement starts from
    something much closer to a disconnected, gas-like arrangement than
    packmol's optimization-packed one -- the bigger the box relative to the
    true liquid volume, the more room there is for the random walk to leave
    molecules in topologically separate pockets that a bulk pressure
    squeeze can't efficiently merge (collapsing a void means moving
    molecules PAST each other, not just compressing everything inward).
    Starting from a box only bulk_pack_volume_margin (1.3x) above the
    literal target-density volume, instead of ~4x oversized, should leave
    far less room for that failure mode. config.yaml's squeeze_pressure_bar/
    squeeze_ps/npt_ps/npt_discard_ps were also all raised alongside this
    (fix #2's other half) as extra margin in case a tighter starting box
    alone isn't sufficient.

    VERIFY before trusting this on untested oligomer lengths (same gate as
    before, now applied to THIS fix): re-check that n_oligo=N_OLIGO (10)
    reaches a stable density/potential energy consistent with the old
    packmol-built result before relying on this for n_oligo in
    oligomer_length_sweep's other lengths (5, 15, 20, 25, 30) -- the previous,
    oversized-box version of this rule failed exactly this check once
    already, so this is not a formality.

    Historical notes (superseded by the above):
    - 2026-11-04: a bare `polyply gen_coords` on the full multi-molecule
      system, without -dens/-box/-mi/-mir random-walk controls, compounded
      its own per-molecule distortion across hundreds of copies into
      catastrophic overlaps (potential energies up to ~1e19 kJ/mol);
      packmol (optimization-based packing of a rigid, pre-EM'd
      single-molecule conformer, via a PDB round-trip) was adopted instead.
    - 2026-11-16 (this branch only, b3fca9f): with the updated
      2026-11-12-PAMA-parameters ST monomer, packmol's GENCAN optimizer
      twice failed to reach a zero-overlap solution within nloop=1000
      (STOP 173, "ended without perfect packing", residual ~215 across
      26720 atoms) -- tolerated there by falling back to packmol's own
      box-constraint-forced best-effort output and letting bulk_em resolve
      the rest. That packmol-specific fallback is dropped here along with
      packmol itself; if polyply's per-residue growth has an analogous
      failure mode on this monomer set, it will need its own, unrelated
      fix -- not a reason to assume the STOP-173 fix still applies.

    ST/MMA only (2026-12-08): confirmed live on flow2-ai that HEX fails
    this exact VERIFY gate -- bulk_em's plain SD on HEX's polyply-packed
    box0.gro (500 molecules, margin 1.3x) stalled at machine precision in
    11 steps with Fmax=inf (atoms overlapping badly enough SD can't make
    any progress, potential energy 4.6e19 kJ/mol), which bulk_em's exit
    code doesn't catch (GROMACS treats stalled-but-terminated SD as a
    normal run) -- the garbage em.gro then correctly aborted bulk_nvt's own
    sanity check (1.1e19 kJ/mol at step 0). ST10/MMA10 did NOT hit this
    with the same margin, so it's specific to HEX's own packing, not a
    general problem with the margin value -- reverted to the packmol path
    (see bulk_pack_hex below) for HEX only rather than chase a margin that
    works for all three.

    margin now per-species (2026-12-10): the oligomer-length sweep hit the
    exact same Fmax=inf/machine-precision-in-11-steps overlap for ST (not
    MMA) once n_oligo reached 20/25 -- confirmed live on flow2-ai, same
    failure signature as HEX above. Bumped ST's own
    bulk_pack_volume_margin (MMA stays at 1.3x, still fine at every swept
    length) rather than falling back to packmol for ST too, since packmol
    packs rigid copies of one pre-EM'd conformer and that fit HEX's small,
    rigid alkane much better than it would ST's own long, floppy, branched
    oligomers. Verified locally by rebuilding ST/20 and ST/25's box+EM at
    each candidate margin directly: 2.0x still overlapped (same Fmax=inf
    signature, just a lower PE); 4.0x fixed it, and also needed em_nsteps
    raised to 60000 (20000 wasn't enough to actually reach Fmax<100 at the
    larger box, even though the final PE was already physically sane) --
    see config.yaml's own comments for both. bulk_nvt's grompp sanity
    check (excluded-atom distance) passes cleanly at 4.0x/60000 steps."""
    input:
        top=f"{RES}/{{species}}/{{n_oligo}}/topol.top",
        itp=lambda wc: f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/box0.gro",
    wildcard_constraints:
        species="ST|MMA",
        n_oligo=r"\d+",
    conda:
        "../envs/polyply.yaml"
    localrule: True
    params:
        n_chains=lambda wc: bulk_n_chains(wc.species, wc.n_oligo),
        target_density=lambda wc: config["bulk"]["target_density_kg_per_m3"][wc.species],
        margin=lambda wc: config["bulk"]["bulk_pack_volume_margin"][wc.species],
        mi=config["bulk"]["polyply_max_iter"],
        mir=config["bulk"]["polyply_max_iter_random"],
    run:
        N_A = 6.02214076e23  # 1/mol

        molar_mass_g_per_mol = itp_molar_mass(input.itp)
        mass_kg = params.n_chains * molar_mass_g_per_mol * 1e-3 / N_A
        volume_nm3 = mass_kg / params.target_density * 1e27
        edge_nm = (volume_nm3 * params.margin) ** (1 / 3)

        shell(
            "polyply gen_coords -p {input.top} -o {output.gro} "
            "-box {edge_nm} {edge_nm} {edge_nm} "
            "-mi {params.mi} -mir {params.mir}"
        )


rule bulk_pack_hex:
    """HEX-only fallback to packmol (2026-12-08), reinstating the pre-
    2026-12-07 approach for this one species -- see bulk_pack's own
    "ST/MMA only" note above for why: polyply's -box random-walk placement
    leaves HEX's 500-molecule box too overlapped for plain SD-EM to
    resolve, even though the same margin works fine for ST10/MMA10.
    packmol instead optimization-packs copies of single_mol_em's already-
    EM'd, non-overlapping single-molecule conformer, via a PDB round-trip
    (packmol doesn't read/write .gro).

    Box margin here (bulk_pack_packmol_volume_margin, ~4x the literal
    target-density volume) deliberately mirrors the old shared
    box_nm=[10,10,10] this pipeline used everywhere before 2026-12-07's
    polyply switch -- that size is what packmol was actually proven
    against (see the pre-2026-12-07 git history), not
    bulk_pack_volume_margin's 1.3x, which is tuned for polyply's different
    (and, for HEX, apparently worse) placement algorithm.

    Tolerates packmol's own STOP 173 ("ended without perfect packing"),
    same as the b3fca9f fix bulk_pack's docstring describes -- GENCAN's
    starting point is random and unseeded, so this can recur for any
    species/box, not just ST10 under the updated PAMA parameters."""
    input:
        gro=f"{RES}/HEX/{{n_oligo}}/single_em.gro",
        itp=f"{RES}/HEX/{{n_oligo}}/HEX.itp",
    output:
        gro=f"{RES}/HEX/{{n_oligo}}/box0.gro",
    wildcard_constraints:
        n_oligo=r"\d+",
    # NOT localrule (unlike bulk_pack/single_mol_raw_hex), for the same reason
    # bulk_density/bulk_potential/vacuum_box aren't: it calls gmx_mpi, which is
    # only on PATH via pbs-jobscript.sh's module load, not in the login shell
    # that runs localrules directly. Confirmed live on flow2-ai (2026-12-08):
    # "gmx_mpi: command not found" when this was still localrule: True.
    conda:
        "../envs/packmol.yaml"
    params:
        n_chains=lambda wc: bulk_n_chains("HEX", wc.n_oligo),
        target_density=config["bulk"]["target_density_kg_per_m3"]["HEX"],
        margin=config["bulk"]["bulk_pack_packmol_volume_margin"],
        pdb_in=f"{RES}/HEX/{{n_oligo}}/single_em.pdb",
        packed_pdb=f"{RES}/HEX/{{n_oligo}}/packed.pdb",
        inp_file=f"{RES}/HEX/{{n_oligo}}/packmol.inp",
    run:
        import subprocess
        import sys
        import shutil

        N_A = 6.02214076e23  # 1/mol

        molar_mass_g_per_mol = itp_molar_mass(input.itp)
        mass_kg = params.n_chains * molar_mass_g_per_mol * 1e-3 / N_A
        volume_nm3 = mass_kg / params.target_density * 1e27
        edge_nm = (volume_nm3 * params.margin) ** (1 / 3)
        box_ang = edge_nm * 10  # nm -> Angstrom (packmol/PDB units)

        shell("gmx_mpi editconf -f {input.gro} -o {params.pdb_in}")

        with open(params.inp_file, "w") as fh:
            fh.write("tolerance 2.0\nfiletype pdb\n")
            fh.write(f"output {params.packed_pdb}\n")
            fh.write(f"structure {params.pdb_in}\n")
            fh.write(f"  number {params.n_chains}\n")
            fh.write(
                f"  inside box 0. 0. 0. {box_ang:.4f} {box_ang:.4f} {box_ang:.4f}\n"
            )
            fh.write("end structure\n")

        pdb_for_editconf = params.packed_pdb
        try:
            # shell() (not subprocess.run) so snakemake's own conda-env
            # activation for this rule actually applies to packmol -- a bare
            # subprocess.run call bypasses it and picks up whatever's on
            # PATH outside the env (confirmed live on flow2-ai: "packmol: No
            # such file or directory" with the subprocess.run version, even
            # though packmol was installed into the right conda env).
            shell("packmol < {params.inp_file}")
        except subprocess.CalledProcessError as e:
            if e.returncode == 173:
                forced_pdb_raw = str(params.packed_pdb) + "_FORCED"
                forced_pdb = str(params.packed_pdb).replace(".pdb", "_forced.pdb")
                shutil.copyfile(forced_pdb_raw, forced_pdb)
                print(
                    f"bulk_pack_hex: packmol ended without perfect packing "
                    f"(STOP 173) -- using its box-constraint-forced "
                    f"best-effort solution {forced_pdb_raw} (copied to "
                    f"{forced_pdb} for gmx) instead of {params.packed_pdb}; "
                    "bulk_em resolves the residual overlaps from here.",
                    file=sys.stderr,
                )
                pdb_for_editconf = forced_pdb
            else:
                raise RuntimeError(
                    f"packmol failed with exit code {e.returncode} (not the "
                    f"tolerated STOP-173 'imperfect packing' case) -- see "
                    f"{params.inp_file} and the console output above."
                ) from e

        shell(
            "gmx_mpi editconf -f {pdb_for_editconf} -o {output.gro} "
            "-box {edge_nm} {edge_nm} {edge_nm}"
        )


rule bulk_em:
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/box0.gro",
        top=f"{RES}/{{species}}/{{n_oligo}}/topol.top",
        mdp="mdp/em.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/em.gro",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/em.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/em",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/em.rendered.mdp",
    threads: 8
    run:
        render_mdp(input.mdp, params.mdp_rendered, em_nsteps=config["bulk"]["em_nsteps"])
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.gro} -p {input.top} "
            "-o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule bulk_nvt:
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/em.gro",
        top=f"{RES}/{{species}}/{{n_oligo}}/topol.top",
        mdp="mdp/nvt.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/nvt.gro",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/nvt.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/nvt",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/nvt.rendered.mdp",
        nsteps=lambda wc: int(config["bulk"]["nvt_ps"] / 0.002),
    threads: 8
    run:
        render_mdp(
            input.mdp,
            params.mdp_rendered,
            nvt_nsteps=params.nsteps,
            temperature_K=config["temperature_K"],
        )
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.gro} -r {input.gro} "
            "-p {input.top} -o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule bulk_squeeze:
    """High-pressure pre-compression, between NVT and the real NPT -- see
    config.yaml's bulk.squeeze_pressure_bar/squeeze_ps comment for why this
    step exists (going straight from the loosely-packed box0.gro to a
    normal ref_p=1 bar NPT doesn't work: confirmed live 2026-11-05, density
    only crept up linearly and nowhere near the real target over 500 ps)."""
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/nvt.gro",
        top=f"{RES}/{{species}}/{{n_oligo}}/topol.top",
        mdp="mdp/squeeze.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/squeeze.gro",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/squeeze.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/squeeze",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/squeeze.rendered.mdp",
        nsteps=lambda wc: int(config["bulk"]["squeeze_ps"] / 0.002),
    threads: 8
    run:
        render_mdp(
            input.mdp,
            params.mdp_rendered,
            squeeze_nsteps=params.nsteps,
            temperature_K=config["temperature_K"],
            squeeze_pressure_bar=config["bulk"]["squeeze_pressure_bar"],
        )
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.gro} -r {input.gro} "
            "-p {input.top} -o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule bulk_npt:
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/squeeze.gro",
        top=f"{RES}/{{species}}/{{n_oligo}}/topol.top",
        mdp="mdp/npt.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/npt.gro",
        edr=f"{RES}/{{species}}/{{n_oligo}}/npt.edr",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/npt.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/npt",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/npt.rendered.mdp",
        nsteps=lambda wc: int(config["bulk"]["npt_ps"] / 0.002),
    threads: 8
    run:
        render_mdp(
            input.mdp,
            params.mdp_rendered,
            npt_nsteps=params.nsteps,
            temperature_K=config["temperature_K"],
            pressure_bar=config["pressure_bar"],
        )
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.gro} -r {input.gro} "
            "-p {input.top} -o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule bulk_density:
    """Step 0 input: average mass density -> a^3 (segment volume mapping).
    -b skips bulk_npt's own equilibration window (relaxing the squeeze
    phase's overshoot back down to the real ref_p) -- see config.yaml's
    bulk.npt_discard_ps comment."""
    input:
        edr=f"{RES}/{{species}}/{{n_oligo}}/npt.edr",
    output:
        xvg=f"{RES}/{{species}}/{{n_oligo}}/density.xvg",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        discard_ps=config["bulk"]["npt_discard_ps"],
    shell:
        'echo "Density" | gmx_mpi energy -f {input.edr} -b {params.discard_ps} -o {output.xvg}'


rule bulk_potential:
    """Step 1 input: average liquid-phase potential energy (same production
    window as bulk_density) -- U_total/n_chains feeds the cohesive-energy-
    density split in scripts/solubility_chi.py."""
    input:
        edr=f"{RES}/{{species}}/{{n_oligo}}/npt.edr",
    output:
        xvg=f"{RES}/{{species}}/{{n_oligo}}/liquid_potential.xvg",
    wildcard_constraints:
        n_oligo=r"\d+",
    params:
        discard_ps=config["bulk"]["npt_discard_ps"],
    shell:
        'echo "Potential" | gmx_mpi energy -f {input.edr} -b {params.discard_ps} -o {output.xvg}'


rule segment_volume:
    """Step 0: a^3 from HEX density, and ST/MMA-per-lattice-segment ratio
    from the oligomer melt densities + known molar masses. Pinned to
    n_oligo=N_OLIGO (the production chain length) -- see the 2026-12-07
    oligomer-length-sweep plan's scope boundary: this mapping is NOT part
    of the sweep, only chi_AS/chi_BS (solubility_chi) is."""
    input:
        density=expand(f"{RES}/{{species}}/{N_OLIGO}/density.xvg", species=BULK_SPECIES),
    output:
        "results/segment_volume.yaml",
    params:
        species=BULK_SPECIES,
        n_oligo=N_OLIGO,
    conda:
        "../envs/analysis.yaml"
    localrule: True
    script:
        "../scripts/segment_volume.py"


rule vacuum_single_raw:
    """Fresh, independent polyply gen_coords build for each vacuum-ensemble
    replicate (2026-12-07, Part B of the oligomer-length-sweep plan) --
    deliberately NOT a shared structure reused across replicates with only
    a different MD velocity seed. polyply's gen_coords produces a distinct,
    locally-distorted 3D structure on every call (confirmed live
    2026-11-04, see single_mol_em's docstring), so calling it once per
    replicate gives genuinely different starting conformations, not just
    different momenta -- the actual suspected failure mode this ensemble
    is testing (one 100 ps vacuum_nvt run from one fixed torsional basin).
    Deliberately separate from single_mol_raw/single_em.gro, which stays
    untouched and keeps feeding bulk_pack's melt box exactly as before.

    polyply exposes no --seed/-seed flag (checked: `polyply gen_coords
    --help` has no seed/random option), so each replicate's divergence
    relies on polyply's own unseeded internal randomness rather than an
    explicit, reproducible seed like every other stochastic step in this
    pipeline -- a forced re-run of one specific replicate index will NOT
    reproduce the same starting conformation. Acceptable here since each
    replicate's role is "one independent draw," not a specific
    reproducible sample, but worth flagging so it doesn't read as a bug
    later."""
    input:
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
        itp=lambda wc: f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single0.gro",
    wildcard_constraints:
        species="ST|MMA",
        n_oligo=r"\d+",
        replicate=r"\d+",
    conda:
        "../envs/polyply.yaml"
    localrule: True
    shell:
        "polyply gen_coords -p {input.top} -o {output.gro} -box 5.0 5.0 5.0"


rule vacuum_single_raw_hex:
    """HEX has no stochastic construction to repeat -- no branching/side-
    chain conformational traps the way ST/MMA's comb architecture does
    (see vacuum_single_raw's docstring for what this ensemble is actually
    testing) -- so every replicate just reuses the one single_mol_raw_hex
    structure; only vacuum_nvt's velocity seed varies across HEX
    replicates."""
    input:
        gro=f"{RES}/HEX/{{n_oligo}}/single0.gro",
    output:
        gro=f"{RES}/HEX/{{n_oligo}}/vacuum/{{replicate}}/single0.gro",
    wildcard_constraints:
        n_oligo=r"\d+",
        replicate=r"\d+",
    localrule: True
    shell:
        "cp {input.gro} {output.gro}"


rule vacuum_single_em:
    """Same plain steepest-descent EM as single_mol_em, applied to each
    vacuum-ensemble replicate's own raw structure (2026-12-07, Part B)."""
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single0.gro",
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
        mdp="mdp/em.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single_em.gro",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single_em.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
        replicate=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single_em",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single_em.rendered.mdp",
    threads: 8
    run:
        render_mdp(input.mdp, params.mdp_rendered, em_nsteps=config["bulk"]["em_nsteps"])
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.gro} -p {input.top} "
            "-o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule vacuum_box:
    """Box-sizing + pull-target/ndx computation, split out of vacuum_nvt
    (2026-12-07) so it can run per-replicate on that replicate's own EM'd
    structure. Target distance and required box size are topology-only
    (backbone_bond_path_length), so identical across replicates of the
    same species/n_oligo -- only the structure being boxed differs.
    pull_target_nm is written to its own small output file since vacuum_nvt
    (which needs it for mdp rendering, alongside per-replicate-only values
    like gen_seed) now runs as a separate rule."""
    input:
        gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/single_em.gro",
        itp=lambda wc: f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
    output:
        box_gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_box.gro",
        ndx=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_pull.ndx",
        pull_target=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_pull_target.txt",
    wildcard_constraints:
        n_oligo=r"\d+",
        replicate=r"\d+",
    params:
        extend_fraction=config["bulk"]["vacuum_extend_fraction"],
        projected_bond_length_nm=0.125,  # tetrahedral sp3 zigzag projection
    run:
        def count_atoms(gro_path):
            with open(gro_path) as fh:
                fh.readline()
                return int(fh.readline())

        n_atoms = count_atoms(input.gro)
        n_bonds = backbone_bond_path_length(input.itp, n_atoms)
        full_extension_nm = n_bonds * params.projected_bond_length_nm
        pull_target_nm = params.extend_fraction * full_extension_nm

        # Box must satisfy grompp's own minimum-image safety check
        # (pull-group distance < 0.49 * box size) for BOTH the restraint
        # target and whatever the starting structure's own end-to-end
        # distance already is -- 1.2x margin on top of the tighter of
        # the two 0.49-scaled requirements, floor at the original 5 nm.
        box_edge_nm = max(5.0, full_extension_nm / 0.49 * 1.2)
        shell(
            "gmx_mpi editconf -f {input.gro} -o {output.box_gro} "
            "-box {box_edge_nm} {box_edge_nm} {box_edge_nm} -c"
        )

        with open(output.ndx, "w") as fh:
            # grompp -n suppresses its own auto-generated default groups
            # (confirmed live 2026-11-16: "System" came back missing for
            # tc-grps once a custom index file was supplied) -- so System
            # must be written here explicitly, not just the two pull groups.
            # Wrapped 15-per-line (2026-12-10, matching gmx's own .ndx
            # convention) -- a single unwrapped line of all n_atoms indices
            # exceeded grompp's 4096-char read buffer for ST at n_oligo>=20
            # ("line length exceeds buffer length... data might be
            # corrupted"), silently truncating/duplicating atoms into the
            # wrong group and surfacing as grompp's own unrelated-looking
            # "Atom 10 in multiple T-Coupling groups" fatal error.
            atom_ids = [str(i) for i in range(1, n_atoms + 1)]
            lines = [
                " ".join(atom_ids[i : i + 15]) for i in range(0, len(atom_ids), 15)
            ]
            fh.write("[ System ]\n" + "\n".join(lines) + "\n\n")
            fh.write(f"[ ChainEnd1 ]\n1\n\n[ ChainEnd2 ]\n{n_atoms}\n")

        with open(output.pull_target, "w") as fh:
            fh.write(f"{pull_target_nm:.6f}\n")


def vacuum_nvt_box_gro(wc):
    """vacuum_nvt's starting structure: vacuum_box's raw (unrestrained-EM,
    naturally collapsed) output for n_oligo<=30 -- every point built
    before 2026-12-11, all already trusted/published, ran fine straight
    off this file -- or vacuum_restrained_em's output above it for larger
    n_oligo, where a cold restraint can explode constrained dynamics (see
    vacuum_restrained_em's and vacuum_nvt's own docstrings). Keeping the
    <=30 path byte-identical to before means Snakemake's mtime rerun
    trigger sees no input change for those points and leaves their
    already-built vacuum_nvt.gro alone."""
    base = f"{RES}/{wc.species}/{wc.n_oligo}/vacuum/{wc.replicate}"
    if int(wc.n_oligo) > 30:
        return f"{base}/vacuum_restrained_em.gro"
    return f"{base}/vacuum_box.gro"


rule vacuum_restrained_em:
    """Absorbs vacuum_nvt's own anti-collapse pull restraint via steepest
    descent (2026-12-11) before any constrained dynamics sees it --
    inserted between vacuum_box (unrestrained single_em's structure,
    naturally collapsed) and vacuum_nvt (same restraint, but as part of
    constrained MD). EM has no inertia, so even a large initial force from
    a cold restraint just produces a large first step, not an explosion;
    vacuum_nvt hitting the same force cold does explode once n_oligo gets
    large enough -- confirmed live, MMA n_oligo=100: single_em's collapsed
    end-to-end distance (4.7 nm) vs. the 85%-extension pull target (21.5
    nm) is a ~17 nm deviation that vacuum_nvt's 500 kJ/mol/nm^2 spring
    applied instantaneously at t=0, cascading to a LINCS failure and
    SIGSEGV within ~1 ps. n<=30's much smaller target/actual gap never hit
    this, so this stage was never needed before. Doesn't change the
    restraint's target/force constant (same pull_target_nm/pull_k as
    vacuum_nvt) or the final physics -- only how the structure gets there
    without exploding. mdp/vacuum_restrained_em.mdp's own docstring has
    the full diagnosis."""
    input:
        box_gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_box.gro",
        ndx=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_pull.ndx",
        pull_target=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_pull_target.txt",
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
        mdp="mdp/vacuum_restrained_em.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_restrained_em.gro",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_restrained_em.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
        replicate=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_restrained_em",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_restrained_em.rendered.mdp",
        pull_k=config["bulk"]["vacuum_pull_k_kj_per_mol_nm2"],
    threads: 4
    run:
        pull_target_nm = float(open(input.pull_target).read().strip())
        render_mdp(
            input.mdp,
            params.mdp_rendered,
            pull_target_nm=f"{pull_target_nm:.4f}",
            pull_k=params.pull_k,
        )
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.box_gro} -r {input.box_gro} "
            "-p {input.top} -n {input.ndx} -o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule vacuum_nvt:
    """Thermal average of the single molecule's intramolecular-only
    potential energy at temperature_K -- the vacuum-reference half of the
    cohesive-energy-density split (bulk_potential is the liquid half).
    Reuses mdp/nvt.mdp's own nonbonded settings VERBATIM (same PME, same
    1.1 nm cutoffs as the liquid-phase runs, via mdp/vacuum_nvt.mdp) on an
    EM'd molecule, not a separate "plain cutoff" vacuum treatment --
    confirmed live 2026-11-05 that mismatch matters: an earlier attempt
    gave ST10/MMA10 *lower* solubility parameters than plain hexadecane,
    physically backwards for ester-containing oligomers, because the
    different nonbonded method biased the subtraction. Single-molecule
    periodic images at this box's separation are negligible, so
    same-method-as-the-liquid is what actually matters, not strict
    non-periodicity.

    mdp/vacuum_nvt.mdp's one-sided (flat-bottom) pull restraint (added
    2026-11-16 after an unrestrained 10-mer was confirmed to fold onto
    itself and self-solvate its own polar groups, corrupting the vacuum
    reference -- see git history for the full diagnosis) still applies
    per-replicate via vacuum_box's pull_target/ndx. Starting structure is
    vacuum_restrained_em's output (2026-12-11), not vacuum_box's raw
    collapsed one directly, for n_oligo>30 -- see that rule's docstring
    for why (a cold restraint can explode constrained dynamics at large
    n_oligo). n_oligo<=30 keeps the original direct vacuum_box.gro input
    deliberately (vacuum_nvt_box_gro below) -- that range already ran
    successfully without this stage (confirmed live, MMA n_oligo=40 too,
    despite being past this threshold -- the boundary isn't sharp, but
    30 is where every already-published/trusted point lives), and
    routing it through vacuum_restrained_em anyway would turn this fix
    into a full, unneeded rebuild of every already-trusted point (new
    required input -> Snakemake's mtime trigger sees vacuum_nvt.gro as
    stale against a vacuum_restrained_em.gro that doesn't exist yet).

    Per-replicate (2026-12-07, Part B): explicit gen_seed = vacuum_seed_base
    + replicate (not GROMACS's auto-random -1 the single production run
    used) keeps velocity draws independent and reproducible across the
    ensemble even though the starting geometry (vacuum_single_raw/
    vacuum_box) isn't -- mirrors rules/step2_pmf.smk's jarzynski
    replicate-seed convention."""
    input:
        box_gro=vacuum_nvt_box_gro,
        ndx=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_pull.ndx",
        pull_target=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_pull_target.txt",
        top=f"{RES}/{{species}}/{{n_oligo}}/single.top",
        mdp="mdp/vacuum_nvt.mdp",
    output:
        gro=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_nvt.gro",
        edr=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_nvt.edr",
        tpr=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_nvt.tpr",
    wildcard_constraints:
        n_oligo=r"\d+",
        replicate=r"\d+",
    params:
        prefix=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_nvt",
        mdp_rendered=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_nvt.rendered.mdp",
        nsteps=lambda wc: int(config["bulk"]["vacuum_nvt_ps"] / 0.002),
        pull_k=config["bulk"]["vacuum_pull_k_kj_per_mol_nm2"],
        seed_base=config["bulk"]["vacuum_seed_base"],
    threads: 4
    run:
        pull_target_nm = float(open(input.pull_target).read().strip())
        gen_seed = params.seed_base + int(wildcards.replicate)
        render_mdp(
            input.mdp,
            params.mdp_rendered,
            nvt_nsteps=params.nsteps,
            temperature_K=config["temperature_K"],
            pull_target_nm=f"{pull_target_nm:.4f}",
            pull_k=params.pull_k,
            gen_seed=gen_seed,
        )
        shell(
            "gmx_mpi grompp -f {params.mdp_rendered} -c {input.box_gro} -r {input.box_gro} "
            "-p {input.top} -n {input.ndx} -o {output.tpr} -maxwarn 2"
        )
        shell("gmx_mpi mdrun -deffnm {params.prefix} -ntomp {threads}")


rule vacuum_potential:
    """The vacuum-side half of the cohesive-energy-density split -- see
    bulk_potential for the liquid-side half. Per-replicate (2026-12-07)."""
    input:
        edr=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_nvt.edr",
    output:
        xvg=f"{RES}/{{species}}/{{n_oligo}}/vacuum/{{replicate}}/vacuum_potential.xvg",
    wildcard_constraints:
        n_oligo=r"\d+",
        replicate=r"\d+",
    params:
        discard_ps=config["bulk"]["vacuum_discard_ps"],
    shell:
        'echo "Potential" | gmx_mpi energy -f {input.edr} -b {params.discard_ps} -o {output.xvg}'


rule vacuum_potential_ensemble:
    """Aggregates the vacuum-reference ensemble's independent
    vacuum_potential.xvg averages into one mean/SEM per species/n_oligo
    (2026-12-07, Part B) -- see vacuum_single_raw's docstring for why
    independent builds, not just independent seeds, are needed here.
    Ensemble size is vacuum_n_replicates(n_oligo): bulk.vacuum_replicates at
    the production n_oligo=N_OLIGO, bulk.oligomer_length_sweep.replicates
    everywhere else -- both now 10 (2026-12-10), so every sweep point gets
    the same full ensemble size as production, not a cheaper one."""
    input:
        xvg=lambda wc: expand(
            f"{RES}/{wc.species}/{wc.n_oligo}/vacuum/{{replicate}}/vacuum_potential.xvg",
            replicate=range(vacuum_n_replicates(wc.n_oligo)),
        ),
    output:
        yaml=f"{RES}/{{species}}/{{n_oligo}}/vacuum_potential_ensemble.yaml",
    wildcard_constraints:
        n_oligo=r"\d+",
    localrule: True
    run:
        import numpy as np
        import yaml as _yaml

        def read_xvg_avg(path):
            vals = []
            with open(path) as fh:
                for line in fh:
                    if line.startswith(("#", "@")):
                        continue
                    vals.append(float(line.split()[1]))
            return float(np.mean(vals))

        values = [read_xvg_avg(p) for p in input.xvg]
        n = len(values)
        mean = float(np.mean(values))
        std = float(np.std(values, ddof=1)) if n > 1 else 0.0
        sem = std / n**0.5 if n > 1 else 0.0
        with open(output.yaml, "w") as fh:
            _yaml.safe_dump(
                {
                    "mean_kJ_per_mol": mean,
                    "std_kJ_per_mol": std,
                    "sem_kJ_per_mol": sem,
                    "n": n,
                    "values_kJ_per_mol": values,
                },
                fh,
                sort_keys=False,
            )


rule solubility_chi:
    """Step 1: cohesive energy density -> Hildebrand solubility parameters
    -> chi_AS, chi_BS. Pinned to n_oligo=N_OLIGO (the production chain
    length) -- today's results/chi.yaml, same shape as before 2026-12-07's
    n_oligo-wildcard refactor. Consumes vacuum_potential_ensemble.yaml
    (Part B's ensemble mean, not a single vacuum_potential.xvg) and
    propagates its SEM into chi.yaml's per-species details."""
    input:
        segment_volume="results/segment_volume.yaml",
        density=expand(f"{RES}/{{species}}/{N_OLIGO}/density.xvg", species=BULK_SPECIES),
        liquid_potential=expand(
            f"{RES}/{{species}}/{N_OLIGO}/liquid_potential.xvg", species=BULK_SPECIES
        ),
        vacuum_potential_ensemble=expand(
            f"{RES}/{{species}}/{N_OLIGO}/vacuum_potential_ensemble.yaml", species=BULK_SPECIES
        ),
        topol=expand(f"{RES}/{{species}}/{N_OLIGO}/topol.top", species=BULK_SPECIES),
        itp=expand(
            f"{RES}/{{species}}/{N_OLIGO}/{{molname}}.itp",
            zip,
            species=BULK_SPECIES,
            molname=[molname(sp) for sp in BULK_SPECIES],
        ),
    output:
        "results/chi.yaml",
    params:
        species=BULK_SPECIES,
    conda:
        "../envs/analysis.yaml"
    localrule: True
    script:
        "../scripts/solubility_chi.py"


rule solubility_chi_sweep:
    """Oligomer-length sweep (2026-12-07, Part C): same CED math as
    solubility_chi, but for one sweep length at a time, to test whether
    chi_AS/chi_BS are still drifting with chain length at n=10 or have
    converged. HEX's delta is NOT swept (no oligomer-length concept for
    the solvent) -- always read from the production n_oligo=N_OLIGO point
    and reused across every swept ST/MMA length, per the plan's scope
    boundary (segment_volume's a3_nm3/segments_per_repeat_unit also stay
    pinned to N_OLIGO, untouched by this rule)."""
    input:
        segment_volume="results/segment_volume.yaml",
        density=lambda wc: [
            f"{RES}/HEX/{N_OLIGO}/density.xvg",
            f"{RES}/{wc.species}/{wc.n_oligo}/density.xvg",
        ],
        liquid_potential=lambda wc: [
            f"{RES}/HEX/{N_OLIGO}/liquid_potential.xvg",
            f"{RES}/{wc.species}/{wc.n_oligo}/liquid_potential.xvg",
        ],
        vacuum_potential_ensemble=lambda wc: [
            f"{RES}/HEX/{N_OLIGO}/vacuum_potential_ensemble.yaml",
            f"{RES}/{wc.species}/{wc.n_oligo}/vacuum_potential_ensemble.yaml",
        ],
        topol=lambda wc: [
            f"{RES}/HEX/{N_OLIGO}/topol.top",
            f"{RES}/{wc.species}/{wc.n_oligo}/topol.top",
        ],
        itp=lambda wc: [
            f"{RES}/HEX/{N_OLIGO}/HEX.itp",
            f"{RES}/{wc.species}/{wc.n_oligo}/{molname(wc.species, wc.n_oligo)}.itp",
        ],
    output:
        f"results/chi_oligomer_length_sweep/{{species}}_{{n_oligo}}.yaml",
    wildcard_constraints:
        species="ST|MMA",
        n_oligo=r"\d+",
    params:
        species=lambda wc: ["HEX", wc.species],
    conda:
        "../envs/analysis.yaml"
    localrule: True
    script:
        "../scripts/solubility_chi.py"


rule combine_chi_oligomer_length_sweep:
    """Trivial merge of every solubility_chi_sweep point (both species,
    every length in THAT species' own oligomer_length_sweep.lengths entry
    -- lengths is keyed per-species (2026-12-10) precisely so that
    extending one species' range (MMA, toward its own real target chain
    length) doesn't also force the other (ST, already converged) to
    rebuild at lengths it was never asked for) into one comparison file,
    same style as rules/step2_pmf.smk's combine_chis_pmf_variants."""
    input:
        [
            f"results/chi_oligomer_length_sweep/{sp}_{n_oligo}.yaml"
            for sp in ["ST", "MMA"]
            for n_oligo in config["bulk"]["oligomer_length_sweep"]["lengths"][sp]
        ],
    output:
        "results/chi_oligomer_length_sweep.yaml",
    params:
        lengths=config["bulk"]["oligomer_length_sweep"]["lengths"],
    localrule: True
    run:
        import yaml

        result = {}
        for sp, lengths in params.lengths.items():
            result[sp] = {}
            for n_oligo in lengths:
                with open(f"results/chi_oligomer_length_sweep/{sp}_{n_oligo}.yaml") as fh:
                    data = yaml.safe_load(fh)
                result[sp][n_oligo] = {
                    "chi": data["chi"][sp],
                    "delta_MPa0.5": data["species"][sp]["delta_MPa0.5"],
                }
        with open(output[0], "w") as fh:
            yaml.safe_dump(result, fh, sort_keys=False)


rule segment_mapping_sweep:
    """One (species, n_oligo) point of the segments_per_repeat_unit-vs-n
    check (2026-12-10) -- see scripts/segment_mapping_sweep.py's docstring
    for why this is worth checking at all: segment_volume.py's own mapping
    approximates a repeat unit's molar volume with the whole oligomer's
    melt density, an approximation that should improve (not worsen) with
    n, same direction as chi_xS's own n-dependence. Reuses the SAME
    density.xvg solubility_chi_sweep already requires at every swept
    length -- no new MD."""
    input:
        segment_volume="results/segment_volume.yaml",
        density=f"{RES}/{{species}}/{{n_oligo}}/density.xvg",
    output:
        f"results/segment_mapping_sweep/{{species}}_{{n_oligo}}.yaml",
    wildcard_constraints:
        species="ST|MMA",
        n_oligo=r"\d+",
    params:
        species=lambda wc: wc.species,
        n_oligo=lambda wc: wc.n_oligo,
    conda:
        "../envs/analysis.yaml"
    localrule: True
    script:
        "../scripts/segment_mapping_sweep.py"


rule combine_segment_mapping_sweep:
    """Trivial merge of every segment_mapping_sweep point into one
    comparison file, same style/scope-per-species as
    combine_chi_oligomer_length_sweep above."""
    input:
        [
            f"results/segment_mapping_sweep/{sp}_{n_oligo}.yaml"
            for sp in ["ST", "MMA"]
            for n_oligo in config["bulk"]["oligomer_length_sweep"]["lengths"][sp]
        ],
    output:
        "results/segment_mapping_sweep.yaml",
    params:
        lengths=config["bulk"]["oligomer_length_sweep"]["lengths"],
    localrule: True
    run:
        import yaml

        result = {}
        for sp, lengths in params.lengths.items():
            result[sp] = {}
            for n_oligo in lengths:
                with open(f"results/segment_mapping_sweep/{sp}_{n_oligo}.yaml") as fh:
                    data = yaml.safe_load(fh)
                result[sp][n_oligo] = {
                    "segments_per_repeat_unit": data["segments_per_repeat_unit"],
                    "oligomer_density_kg_per_m3": data["oligomer_density_kg_per_m3"],
                }
        with open(output[0], "w") as fh:
            yaml.safe_dump(result, fh, sort_keys=False)
