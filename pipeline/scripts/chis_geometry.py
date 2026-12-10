"""Shared substrate/box geometry helpers for both chis routes (direct
density-ratio: scripts/compute_chis.py, and umbrella-sampling PMF:
scripts/compute_pmf_chis.py) -- kept in one place so the contact/bulk
region definitions can never drift apart between the two methods, which
is the whole point of being able to compare them directly (see the
"Umbrella-sampling PMF fallback for chis_A / chis_B" plan).
"""


def read_data_header_and_substrate_z(data_path, n_sub_types):
    """box (xlo,xhi,ylo,yhi,zlo,zhi) and the substrate's own [zmin,zmax],
    reading relaxed.data directly (atom_style full: id mol type q x y z) --
    NOT merged.data, see compute_chis.py's module docstring's Geometry
    paragraph. The substrate always has the LAST n_sub_types atom types,
    still true after insert_fragment.py's insertion (scripts/
    insert_fragment.py places the fragment's own new types BETWEEN
    hexadecane's and substrate's, shifting only substrate's type numbers
    up, never past the end)."""
    box = {}
    n_atom_types = None
    atoms = []
    in_atoms = False
    with open(data_path) as fh:
        for line in fh:
            stripped = line.split("#")[0].strip()
            if not in_atoms:
                if stripped.endswith("atom types"):
                    n_atom_types = int(stripped.split()[0])
                for key in ("xlo xhi", "ylo yhi", "zlo zhi"):
                    if stripped.endswith(key):
                        lo, hi = stripped.split()[:2]
                        box[key.split()[0]] = (float(lo), float(hi))
                if stripped == "Atoms" or stripped.startswith("Atoms "):
                    in_atoms = True
                continue
            fields = stripped.split()
            if not fields:
                continue
            if not fields[0].isdigit():
                break
            atoms.append(fields)
    if n_atom_types is None or len(box) != 3:
        raise ValueError(f"missing header fields in {data_path}")

    n_org_types = n_atom_types - n_sub_types
    sub_zs = [float(f[6]) for f in atoms if int(f[2]) > n_org_types]
    if not sub_zs:
        raise ValueError(f"no substrate atoms (type > {n_org_types}) found in {data_path}")

    lz = box["zlo"][1] - box["zlo"][0]
    if abs(box["zlo"][0]) > 1e-6:
        raise ValueError(f"{data_path}: expected zlo==0, got {box['zlo'][0]} -- the arc-length math below assumes it")
    return lz, min(sub_zs), max(sub_zs)


def parse_density_profile(path):
    """fix ave/chunk density/number output -> (timesteps, coords, dens),
    dens shape (n_windows, n_bins), coords shape (n_bins,) -- bin centers,
    identical across windows (one shared `compute chunk/atom` for both
    species' fixes, lmp/production.lmp.template)."""
    import numpy as np

    with open(path) as fh:
        lines = fh.readlines()
    timesteps, coords, dens = [], None, []
    i, n = 0, len(lines)
    while i < n:
        line = lines[i].strip()
        if not line or line.startswith("#"):
            i += 1
            continue
        ts, nchunks, _total = line.split()
        nchunks = int(nchunks)
        block = lines[i + 1 : i + 1 + nchunks]
        c = np.array([float(l.split()[1]) for l in block])
        d = np.array([float(l.split()[3]) for l in block])
        if coords is None:
            coords = c
        timesteps.append(int(ts))
        dens.append(d)
        i += 1 + nchunks
    return np.array(timesteps), coords, np.array(dens)


def block_sem(time_series, n_blocks=5):
    """SEM of time_series's own mean via simple contiguous-block averaging,
    instead of treating every frame as an independent sample (which badly
    underestimates it for any time-correlated MD quantity). Not a full
    statistical-inefficiency analysis (e.g. pymbar.timeseries.statistical
    InefficiencyMultiple) -- just enough to report a real, if approximate,
    error bar instead of none at all (2026-12-10, chis_x uncertainty
    reporting -- see compute_pmf_chis.py's main() for where this is used
    for the hexadecane term, and mbar_reweight_density's own
    uncertainty_method="analytical" for the fragment/PMF term)."""
    import numpy as np

    n = len(time_series)
    n_blocks = min(n_blocks, n)
    block_size = n // n_blocks
    block_means = [
        np.mean(time_series[i * block_size : (i + 1) * block_size])
        for i in range(n_blocks)
    ]
    return float(np.std(block_means, ddof=1) / np.sqrt(n_blocks))


def classify_bins(coords, lz, sub_zmin, sub_zmax, contact_width, bulk_margin):
    """Returns (upper_contact, lower_contact, bulk) boolean masks over
    coords, per compute_chis.py's module docstring's arc-length
    parameterization (s = (z - sub_zmax) % Lz).

    numpy is imported locally (not at module level): read_data_header_
    and_substrate_z above is imported directly by rules/step2_pmf.smk at
    Snakefile-parse time (to compute PMF scan window bounds), which runs
    under the plain `snakemake` conda env -- no numpy there. Only
    classify_bins/parse_density_profile, used from the `analysis` conda
    env's scripts (compute_chis.py, compute_pmf_chis.py), need it."""
    import numpy as np

    in_substrate = (coords >= sub_zmin) & (coords <= sub_zmax)
    s = np.mod(coords - sub_zmax, lz)  # 0 at the upper face, arc_length at the lower
    arc_length = lz - (sub_zmax - sub_zmin)

    upper_contact = (~in_substrate) & (s <= contact_width)
    lower_contact = (~in_substrate) & (s >= arc_length - contact_width)
    bulk = (~in_substrate) & (s > bulk_margin) & (s < arc_length - bulk_margin)
    return upper_contact, lower_contact, bulk
