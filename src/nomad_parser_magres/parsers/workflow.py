from __future__ import annotations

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


def _periodic_species_match(
    frac_a: np.ndarray,
    frac_b: np.ndarray,
    lattice: np.ndarray,
    *,
    symbols_a: list[str],
    symbols_b: list[str],
    pos_tol: float,
) -> bool:
    """Verify every atom of each species in `frac_a` has a unique match in `frac_b`
    under periodic boundary conditions within `pos_tol` Angstrom."""
    species_set = sorted(set(symbols_a))
    for elem in species_set:
        idx_a = [i for i, s in enumerate(symbols_a) if s == elem]
        idx_b = [i for i, s in enumerate(symbols_b) if s == elem]
        if len(idx_a) != len(idx_b):
            return False
        fa = frac_a[idx_a]
        fb = frac_b[idx_b]
        # Pairwise fractional differences wrapped into [-0.5, 0.5)
        diff = fa[:, None, :] - fb[None, :, :]
        diff -= np.round(diff)
        cart_diff = np.einsum('ijk,kl->ijl', diff, lattice)
        dists = np.linalg.norm(cart_diff, axis=-1)

        used_b: set[int] = set()
        for row in range(len(idx_a)):
            best_j = None
            best_d = pos_tol + 1.0
            for col in range(len(idx_b)):
                if col in used_b:
                    continue
                d = float(dists[row, col])
                if d < best_d:
                    best_d = d
                    best_j = col
            if best_j is None or best_d > pos_tol:
                return False
            used_b.add(best_j)
    return True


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
            return _periodic_species_match(
                frac_a,
                frac_b,
                lat_a,
                symbols_a=symbols_a,
                symbols_b=symbols_b,
                pos_tol=pos_tol,
            )

        # Fallback for rotated equivalent lattices: compare sorted interatomic
        # minimum-image distance spectra
        try:
            inv_a = np.linalg.inv(lat_a)
            inv_b = np.linalg.inv(lat_b)
        except np.linalg.LinAlgError:
            return False
        frac_a = pos_a @ inv_a
        frac_b = pos_b @ inv_b
        da = frac_a[:, None, :] - frac_a[None, :, :]
        da -= np.round(da)
        db = frac_b[:, None, :] - frac_b[None, :, :]
        db -= np.round(db)
        dist_a = np.sort(np.linalg.norm(np.einsum('ijk,kl->ijl', da, lat_a), axis=-1).ravel())
        dist_b = np.sort(np.linalg.norm(np.einsum('ijk,kl->ijl', db, lat_b), axis=-1).ravel())
        return bool(np.allclose(dist_a, dist_b, atol=pos_tol))

    # Non-periodic fallback: direct Cartesian distance matching
    return bool(np.allclose(pos_a, pos_b, atol=pos_tol))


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
