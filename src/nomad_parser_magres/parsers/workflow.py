from __future__ import annotations

import itertools
import os
from collections import Counter
from typing import TYPE_CHECKING, Any

import numpy as np
from nomad.metainfo import Quantity, Reference, SubSection
from nomad_simulations.schema_packages.model_method import ModelMethod
from nomad_simulations.schema_packages.workflow import SerialWorkflow
from nomad_simulations.schema_packages.workflow.general import (
    SimulationWorkflowMethod,
    SimulationWorkflowResults,
)
from scipy.optimize import linear_sum_assignment

if TYPE_CHECKING:
    from nomad.datamodel import EntryArchive


class NMRMagResResults(SimulationWorkflowResults):
    """
    Groups the NMR magres outputs.
    """

    pass


class NMRMagResMethod(SimulationWorkflowMethod):
    """
    References the NMR (first principles) input methodology.
    """

    nmr_method_ref = Quantity(
        type=Reference(ModelMethod),
        description="""
        Reference to the NMR (first principles) methodology.
        """,
    )


class NMRMagRes(SerialWorkflow):
    """
    The NMR MagRes workflow links a `.magres` entry with its companion
    first-principles NMR calculation (CASTEP / Quantum ESPRESSO) and, when
    present in the upload, the preceding GeometryOptimization calculation.
    """

    method = SubSection(sub_section=NMRMagResMethod)

    results = SubSection(sub_section=NMRMagResResults)

    def normalize(self, archive, logger):
        super().normalize(archive, logger)


# ---------------------------------------------------------------------------
# Companion archive classification & structure matching helpers
# ---------------------------------------------------------------------------


def get_archive_program_name(entry_archive: EntryArchive) -> str:
    """Extract program name from `archive.data` (nomad-simulations) or legacy `archive.run`."""
    data = getattr(entry_archive, 'data', None)
    if data is not None:
        program = getattr(data, 'program', None)
        if program is not None and getattr(program, 'name', None):
            return str(program.name)
    runs = getattr(entry_archive, 'run', None) or []
    if runs:
        program = getattr(runs[-1], 'program', None)
        if program is not None and getattr(program, 'name', None):
            return str(program.name)
    return 'DFT'


def is_nmr_first_principles_archive(
    entry_archive: EntryArchive, mainfile: str = ''
) -> bool:
    """Return True if `entry_archive` is a first-principles NMR calculation
    (CASTEP MagRes or QE-GIPAW), excluding `.magres` entries themselves."""
    if mainfile and mainfile.lower().endswith('.magres'):
        return False

    data = getattr(entry_archive, 'data', None)
    if data is not None:
        # Exclude CCPNCSimulation or magres-sourced entries
        m_def_name = getattr(getattr(data, 'm_def', None), 'name', '')
        if m_def_name == 'CCPNCSimulation':
            return False

        # Check model_method type/name (e.g., CASTEP NMR parser sets type='NMR')
        methods = getattr(data, 'model_method', None) or []
        for method in methods:
            for attr in ('type', 'name'):
                val = getattr(method, attr, None)
                if isinstance(val, str) and val.strip().upper() == 'NMR':
                    return True

        # Check workflow2 name (e.g., SinglePoint(name='NMR'))
        wf = getattr(entry_archive, 'workflow2', None)
        wf_name = getattr(wf, 'name', None) if wf is not None else None
        if isinstance(wf_name, str) and wf_name.strip().upper() == 'NMR':
            return True

        # Check NMR schema outputs (e.g., QE-GIPAW in nomad-simulation-parsers)
        outputs = getattr(data, 'outputs', None) or []
        for out in outputs:
            for nmr_attr in (
                'magnetic_shieldings',
                'electric_field_gradients',
                'indirect_spin_spin_couplings',
                'magnetic_susceptibilities',
            ):
                if getattr(out, nmr_attr, None):
                    return True

    # Legacy runschema fallback
    runs = getattr(entry_archive, 'run', None) or []
    if runs:
        run_methods = getattr(runs[-1], 'method', None) or []
        if run_methods and getattr(run_methods[-1], 'label', None) == 'NMR':
            return True

    return False


def is_geometry_optimization_archive(entry_archive: EntryArchive) -> bool:
    """Return True if `entry_archive` is a GeometryOptimization entry with structures."""
    wf = getattr(entry_archive, 'workflow2', None)
    if wf is None:
        return False
    wf_def_name = getattr(getattr(wf, 'm_def', None), 'name', '')
    if wf_def_name != 'GeometryOptimization':
        return False
    data = getattr(entry_archive, 'data', None)
    if data is None:
        return False
    systems = getattr(data, 'model_system', None) or []
    return len(systems) > 0


def _extract_symbols(simulation: Any) -> list[str]:
    systems = getattr(simulation, 'model_system', None) or []
    if not systems:
        return []
    # Topology frame (index 0) holds particle_states in nomad-simulations
    for sys_frame in systems:
        states = getattr(sys_frame, 'particle_states', None) or []
        if states:
            return [
                str(getattr(ps, 'chemical_symbol', None) or getattr(ps, 'label', ''))
                for ps in states
            ]
    return []


def _extract_lattice_angstrom(model_system: Any) -> np.ndarray | None:
    lv = getattr(model_system, 'lattice_vectors', None)
    if lv is None:
        reps = getattr(model_system, 'representations', None) or []
        for rep in reps:
            lv = getattr(rep, 'lattice_vectors', None)
            if lv is not None:
                break
    if lv is None:
        return None
    try:
        arr = np.asarray(lv.to('angstrom').magnitude, dtype=float)
    except AttributeError:
        arr = np.asarray(lv, dtype=float)
    return arr if arr.shape == (3, 3) else None


def _extract_positions_angstrom(model_system: Any) -> np.ndarray | None:
    pos = getattr(model_system, 'positions', None)
    if pos is None:
        return None
    try:
        arr = np.asarray(pos.to('angstrom').magnitude, dtype=float)
    except AttributeError:
        arr = np.asarray(pos, dtype=float)
    return arr if arr.ndim == 2 and arr.shape[1] == 3 else None


def _cell_parameters(lattice: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    lengths = np.linalg.norm(lattice, axis=1)
    cos_alpha = np.dot(lattice[1], lattice[2]) / (lengths[1] * lengths[2])
    cos_beta = np.dot(lattice[0], lattice[2]) / (lengths[0] * lengths[2])
    cos_gamma = np.dot(lattice[0], lattice[1]) / (lengths[0] * lengths[1])
    angles = np.degrees(np.arccos(np.clip([cos_alpha, cos_beta, cos_gamma], -1.0, 1.0)))
    volume = float(abs(np.linalg.det(lattice)))
    return lengths, angles, volume


_IMAGE_SHIFTS = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)


def _min_image_distances(frac_diff: np.ndarray, lattice: np.ndarray) -> np.ndarray:
    """Minimum-image Cartesian norms of fractional differences shaped (..., 3).

    Each difference is wrapped into [-0.5, 0.5) and then the 27 neighbouring images
    are checked, so the result is the true minimum image on skewed cells too.
    """
    wrapped = frac_diff - np.round(frac_diff)
    images = wrapped[..., None, :] + _IMAGE_SHIFTS
    cart = images @ lattice
    return np.linalg.norm(cart, axis=-1).min(axis=-1)


def _species_indices(symbols: list[str]) -> dict[str, np.ndarray]:
    return {
        elem: np.array([i for i, s in enumerate(symbols) if s == elem])
        for elem in sorted(set(symbols))
    }


def _assign_species(
    frac_a: np.ndarray,
    frac_b: np.ndarray,
    lattice: np.ndarray,
    idx_a: dict[str, np.ndarray],
    idx_b: dict[str, np.ndarray],
    *,
    pos_tol: float,
) -> np.ndarray | None:
    perm = np.empty(len(frac_b), dtype=int)
    for elem, ia in idx_a.items():
        ib = idx_b[elem]
        cost = _min_image_distances(
            frac_a[ia][:, None, :] - frac_b[ib][None, :, :], lattice
        )
        rows, cols = linear_sum_assignment(cost)
        if np.any(cost[rows, cols] > pos_tol):
            return None
        perm[ib[cols]] = ia[rows]
    return perm


def _match_periodic(
    frac_a: np.ndarray,
    frac_b: np.ndarray,
    lattice: np.ndarray,
    symbols_a: list[str],
    symbols_b: list[str],
    *,
    pos_tol: float,
) -> np.ndarray | None:
    """Match atoms of B onto A under periodic boundary conditions.

    Returns `perm` with `perm[j]` the index in A matched to atom `j` of B, or None.
    Zero origin shift is tried first; then B is translated so that each atom of B
    of the rarest species lands on the first atom of that species in A.
    """
    idx_a = _species_indices(symbols_a)
    idx_b = _species_indices(symbols_b)
    if idx_a.keys() != idx_b.keys() or any(
        len(idx_a[e]) != len(idx_b[e]) for e in idx_a
    ):
        return None

    rarest = min(idx_a, key=lambda e: len(idx_a[e]))
    anchor = frac_a[idx_a[rarest][0]]
    shifts = [np.zeros(3)] + [anchor - frac_b[j] for j in idx_b[rarest]]
    for shift in shifts:
        perm = _assign_species(
            frac_a, frac_b + shift, lattice, idx_a, idx_b, pos_tol=pos_tol
        )
        if perm is not None:
            return perm
    return None


def _pair_spectra(
    frac: np.ndarray, lattice: np.ndarray, symbols: list[str]
) -> dict[tuple[str, str], np.ndarray]:
    """Sorted minimum-image distances per unordered element pair."""
    if len(symbols) < 2:
        return {}
    iu, ju = np.triu_indices(len(symbols), k=1)
    dists = _min_image_distances(frac[iu] - frac[ju], lattice)
    spectra: dict[tuple[str, str], list[float]] = {}
    for i, j, d in zip(iu, ju, dists, strict=True):
        key = tuple(sorted((symbols[i], symbols[j])))
        spectra.setdefault(key, []).append(float(d))
    return {key: np.sort(np.asarray(vals)) for key, vals in spectra.items()}


def structures_match(
    sim_a: Any,
    frame_idx_a: int,
    sim_b: Any,
    frame_idx_b: int,
    *,
    pos_tol: float = 0.05,
    cell_tol: float = 0.05,
) -> bool:
    """Return True if frame `frame_idx_a` of `sim_a` matches frame `frame_idx_b` of
    `sim_b` in composition, unit cell, and periodic atomic coordinates."""
    systems_a = getattr(sim_a, 'model_system', None) or []
    systems_b = getattr(sim_b, 'model_system', None) or []
    if not systems_a or not systems_b:
        return False

    symbols_a = _extract_symbols(sim_a)
    symbols_b = _extract_symbols(sim_b)
    if not symbols_a or not symbols_b:
        return False
    if len(symbols_a) != len(symbols_b) or Counter(symbols_a) != Counter(symbols_b):
        return False

    sys_a = systems_a[frame_idx_a]
    sys_b = systems_b[frame_idx_b]
    pos_a = _extract_positions_angstrom(sys_a)
    pos_b = _extract_positions_angstrom(sys_b)
    if pos_a is None or pos_b is None or pos_a.shape != pos_b.shape:
        return False

    lat_a = _extract_lattice_angstrom(sys_a)
    lat_b = _extract_lattice_angstrom(sys_b)
    if lat_a is not None and lat_b is not None:
        len_a, ang_a, vol_a = _cell_parameters(lat_a)
        len_b, ang_b, vol_b = _cell_parameters(lat_b)
        if not (
            np.allclose(np.sort(len_a), np.sort(len_b), atol=cell_tol)
            and np.allclose(np.sort(ang_a), np.sort(ang_b), atol=0.5)
            and abs(vol_a - vol_b) <= max(1.0, 0.02 * max(vol_a, vol_b))
        ):
            return False

        # Compare fractional coordinates when lattices are similarly oriented
        if np.allclose(lat_a, lat_b, atol=cell_tol):
            try:
                inv_a = np.linalg.inv(lat_a)
                inv_b = np.linalg.inv(lat_b)
            except np.linalg.LinAlgError:
                return False
            frac_a = pos_a @ inv_a
            frac_b = pos_b @ inv_b
            return (
                _match_periodic(
                    frac_a, frac_b, lat_a, symbols_a, symbols_b, pos_tol=pos_tol
                )
                is not None
            )

        # Fallback for rotated equivalent lattices: compare minimum-image distance
        # spectra stratified by element pair, so distances of unlike species are
        # never compared against each other
        try:
            inv_a = np.linalg.inv(lat_a)
            inv_b = np.linalg.inv(lat_b)
        except np.linalg.LinAlgError:
            return False
        spec_a = _pair_spectra(pos_a @ inv_a, lat_a, symbols_a)
        spec_b = _pair_spectra(pos_b @ inv_b, lat_b, symbols_b)
        if spec_a.keys() != spec_b.keys():
            return False
        return all(
            spec_a[key].shape == spec_b[key].shape
            and bool(np.allclose(spec_a[key], spec_b[key], atol=pos_tol))
            for key in spec_a
        )

    # Non-periodic fallback: direct Cartesian distance matching
    return bool(np.allclose(pos_a, pos_b, atol=pos_tol))


def align_atom_indices(
    sim_src: Any,
    frame_src: int,
    sim_dst: Any,
    frame_dst: int,
    *,
    pos_tol: float = 0.05,
    cell_tol: float = 0.05,
) -> list[int] | None:
    """Map atoms of `sim_dst` frame onto the same atoms of `sim_src` frame.

    Returns `perm` of length n_atoms such that `dst_atom[i]` corresponds to
    `src_atom[perm[i]]`, or None when the frames do not match within tolerance
    (composition, periodic positions, or a shared cell).
    """
    systems_src = getattr(sim_src, 'model_system', None) or []
    systems_dst = getattr(sim_dst, 'model_system', None) or []
    try:
        sys_src = systems_src[frame_src]
        sys_dst = systems_dst[frame_dst]
    except IndexError:
        return None

    symbols_src = _extract_symbols(sim_src)
    symbols_dst = _extract_symbols(sim_dst)
    if not symbols_src or Counter(symbols_src) != Counter(symbols_dst):
        return None

    pos_src = _extract_positions_angstrom(sys_src)
    pos_dst = _extract_positions_angstrom(sys_dst)
    if (
        pos_src is None
        or pos_dst is None
        or pos_src.shape != pos_dst.shape
        or len(symbols_src) != len(pos_src)
    ):
        return None

    lat_src = _extract_lattice_angstrom(sys_src)
    lat_dst = _extract_lattice_angstrom(sys_dst)
    if (
        lat_src is None
        or lat_dst is None
        or not np.allclose(lat_src, lat_dst, atol=cell_tol)
    ):
        return None

    try:
        frac_src = pos_src @ np.linalg.inv(lat_src)
        frac_dst = pos_dst @ np.linalg.inv(lat_dst)
    except np.linalg.LinAlgError:
        return None

    perm = _match_periodic(
        frac_src, frac_dst, lat_src, symbols_src, symbols_dst, pos_tol=pos_tol
    )
    return None if perm is None else [int(i) for i in perm]


def _norm_relpath(path: str) -> str:
    return os.path.normpath(path).replace('\\', '/') if path else ''


def _path_proximity_score(path_a: str, path_b: str) -> tuple[int, int, int]:
    """Return a comparable tuple (same_dir, same_parent_dir, stem_match_score)
    where larger tuples indicate closer files within an upload."""
    pa = _norm_relpath(path_a)
    pb = _norm_relpath(path_b)
    dir_a = os.path.dirname(pa)
    dir_b = os.path.dirname(pb)
    parent_a = os.path.dirname(dir_a) if dir_a else ''
    parent_b = os.path.dirname(dir_b) if dir_b else ''

    stem_a = os.path.splitext(os.path.basename(pa))[0].lower()
    stem_b = os.path.splitext(os.path.basename(pb))[0].lower()

    same_dir = int(dir_a == dir_b)
    same_parent = int(
        same_dir or (bool(dir_a) and bool(dir_b) and parent_a == parent_b)
    )
    if stem_a == stem_b:
        stem_score = 3
    elif stem_a and stem_b and (stem_a in stem_b or stem_b in stem_a):
        stem_score = 2
    else:
        # Common prefix length (e.g., glycine_opt vs glycine_nmr)
        prefix_len = len(os.path.commonprefix([stem_a, stem_b]))
        stem_score = 1 if prefix_len >= 3 else 0

    return (same_dir, same_parent, stem_score)


def _has_model_system(sim: Any) -> bool:
    return bool(getattr(sim, 'model_system', None))


def _compositions_compatible(sim_a: Any, sim_b: Any) -> bool:
    syms_a = _extract_symbols(sim_a)
    syms_b = _extract_symbols(sim_b)
    if not syms_a or not syms_b:
        return True
    return Counter(syms_a) == Counter(syms_b)


def select_companion_archives(
    magres_mainfile: str,
    magres_archive: EntryArchive,
    candidates: list[tuple[str, EntryArchive]],
) -> tuple[EntryArchive | None, EntryArchive | None]:
    """Select the best matching `(nmr_first_principles_archive, geom_opt_archive)`
    from upload `candidates` for `magres_archive`.

    Supports single-step, multi-step (GeomOpt -> NMR -> magres), and
    multi-compound uploads without mis-linking across unrelated structures.
    """
    magres_norm = _norm_relpath(magres_mainfile)
    magres_sim = getattr(magres_archive, 'data', None)

    # 1. Select companion NMR first-principles archive (.castep / QE-GIPAW)
    nmr_scored: list[tuple[tuple[int, int, int, int], str, EntryArchive]] = []
    for cand_path, cand_archive in candidates:
        cand_norm = _norm_relpath(cand_path)
        if cand_norm == magres_norm:
            continue
        if not is_nmr_first_principles_archive(cand_archive, cand_norm):
            continue

        cand_sim = getattr(cand_archive, 'data', None)
        same_dir, same_parent, stem_score = _path_proximity_score(
            magres_norm, cand_norm
        )
        struct_match = (
            structures_match(cand_sim, 0, magres_sim, 0)
            if (cand_sim is not None and magres_sim is not None)
            else False
        )

        # Tier 1: exact same directory & same stem (with compatible composition)
        if same_dir and stem_score == 3:
            if (
                cand_sim is not None
                and magres_sim is not None
                and not _compositions_compatible(cand_sim, magres_sim)
            ):
                continue
            # Same stem alone is not enough: a different polymorph or volume with
            # the same name must not be linked.
            if _has_model_system(cand_sim) and _has_model_system(magres_sim):
                if not struct_match:
                    continue
            tier = 3
        # Tier 2: same directory & structure match
        elif same_dir and struct_match:
            tier = 2
        # Tier 3: structure match elsewhere in upload (prefers same parent / stem)
        elif struct_match:
            tier = 1
        else:
            continue

        nmr_scored.append(
            ((tier, same_dir, same_parent, stem_score), cand_norm, cand_archive)
        )

    nmr_archive: EntryArchive | None = None
    nmr_path: str = magres_norm
    if nmr_scored:
        nmr_scored.sort(key=lambda item: item[0], reverse=True)
        _, nmr_path, nmr_archive = nmr_scored[0]

    # 2. Select preceding GeometryOptimization archive whose converged final frame
    #    matches the NMR initial structure (or magres structure if no NMR .castep)
    target_sim = (
        getattr(nmr_archive, 'data', None)
        if nmr_archive is not None
        and getattr(getattr(nmr_archive, 'data', None), 'model_system', None)
        else magres_sim
    )
    geom_archive: EntryArchive | None = None
    if target_sim is not None:
        geom_scored: list[tuple[tuple[int, int, int], str, EntryArchive]] = []
        for cand_path, cand_archive in candidates:
            cand_norm = _norm_relpath(cand_path)
            if cand_norm in {magres_norm, nmr_path}:
                continue
            if not is_geometry_optimization_archive(cand_archive):
                continue
            cand_sim = getattr(cand_archive, 'data', None)
            if cand_sim is None:
                continue
            if not structures_match(cand_sim, -1, target_sim, 0):
                continue
            prox = _path_proximity_score(nmr_path, cand_norm)
            geom_scored.append((prox, cand_norm, cand_archive))

        if geom_scored:
            geom_scored.sort(key=lambda item: item[0], reverse=True)
            _, _, geom_archive = geom_scored[0]

    return nmr_archive, geom_archive
