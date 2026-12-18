from types import SimpleNamespace

import numpy as np
import pytest
from nomad.client import normalize_all
from nomad.datamodel import EntryArchive, EntryMetadata
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_nmr_schema.schema_packages.schema_package import (
    MagneticShielding,
)
from nomad_nmr_schema.schema_packages.schema_package import (
    Outputs as NMROutputs,
)
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.model_method import DFT
from nomad_simulations.schema_packages.model_system import ModelSystem
from nomad_simulations.schema_packages.outputs import Outputs
from nomad_simulations.schema_packages.particle_state import AtomState
from nomad_simulations.schema_packages.workflow import (
    GeometryOptimization,
    SinglePoint,
)

from nomad_parser_magres.parsers.parser import MagresParser
from nomad_parser_magres.parsers.workflow import (
    _min_image_distances,
    align_atom_indices,
    is_geometry_optimization_archive,
    is_nmr_first_principles_archive,
    select_companion_archives,
    structures_match,
)

LOGGER = get_logger(__name__)


def _make_system(
    symbols: list[str],
    frac_positions: list[list[float]],
    lattice_a: float,
    *,
    include_particle_states: bool = True,
    is_representative: bool = True,
) -> ModelSystem:
    lat = np.eye(3) * lattice_a
    cart = np.asarray(frac_positions, dtype=float) @ lat
    ms = ModelSystem(is_representative=is_representative)
    if include_particle_states:
        for sym in symbols:
            ms.particle_states.append(AtomState(chemical_symbol=sym))
    ms.positions = cart * ureg.angstrom
    ms.lattice_vectors = lat * ureg.angstrom
    ms.periodic_boundary_conditions = [True, True, True]
    return ms


def _make_geom_opt_archive(
    mainfile: str,
    symbols: list[str],
    *,
    init_frac: list[list[float]],
    init_a: float,
    final_frac: list[list[float]],
    final_a: float,
    program_name: str = 'CASTEP',
) -> EntryArchive:
    archive = EntryArchive(metadata=EntryMetadata(mainfile=mainfile))
    sim = Simulation(program=Program(name=program_name, version='24.1'))
    ms0 = _make_system(
        symbols,
        init_frac,
        init_a,
        include_particle_states=True,
        is_representative=False,
    )
    # Multi-frame nomad-simulations convention: particle_states only on frame 0
    ms1 = _make_system(
        symbols,
        final_frac,
        final_a,
        include_particle_states=False,
        is_representative=True,
    )
    sim.model_system = [ms0, ms1]
    dft = DFT()
    sim.model_method = [dft]
    sim.outputs = [
        Outputs(model_system_ref=ms0, model_method_ref=dft),
        Outputs(model_system_ref=ms1, model_method_ref=dft),
    ]
    archive.data = sim
    archive.workflow2 = GeometryOptimization()
    return archive


def _make_nmr_fp_archive(
    mainfile: str,
    symbols: list[str],
    frac: list[list[float]],
    lattice_a: float,
    *,
    program_name: str = 'CASTEP',
    use_nmr_outputs: bool = False,
) -> EntryArchive:
    archive = EntryArchive(metadata=EntryMetadata(mainfile=mainfile))
    sim = Simulation(program=Program(name=program_name, version='24.1'))
    ms = _make_system(symbols, frac, lattice_a)
    sim.model_system = [ms]
    dft = DFT(type='NMR', name='NMR') if not use_nmr_outputs else DFT()
    sim.model_method = [dft]
    if use_nmr_outputs:
        out = NMROutputs(model_system_ref=ms, model_method_ref=dft)
        out.magnetic_shieldings.append(
            MagneticShielding(
                value=np.eye(3) * 1e-4 * ureg('dimensionless'),
                entity_ref=ms.particle_states[0],
            )
        )
        sim.outputs = [out]
        archive.workflow2 = SinglePoint()
    else:
        sim.outputs = [Outputs(model_system_ref=ms, model_method_ref=dft)]
        archive.workflow2 = SinglePoint(name='NMR')
    archive.data = sim
    return archive


def _make_magres_archive(
    mainfile: str,
    symbols: list[str],
    frac: list[list[float]],
    lattice_a: float,
    program_name: str = 'CASTEP',
) -> EntryArchive:
    archive = EntryArchive(metadata=EntryMetadata(mainfile=mainfile))
    sim = Simulation(program=Program(name=program_name, version='24.1'))
    ms = _make_system(symbols, frac, lattice_a)
    sim.model_system = [ms]
    dft = DFT()
    sim.model_method = [dft]
    out = NMROutputs(model_system_ref=ms, model_method_ref=dft)
    sim.outputs = [out]
    archive.data = sim
    return archive


def test_archive_classification_helpers():
    geom = _make_geom_opt_archive(
        'si_opt.castep',
        ['Si', 'Si'],
        init_frac=[[0, 0, 0], [0.26, 0.26, 0.26]],
        init_a=5.50,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=5.43,
    )
    nmr_castep = _make_nmr_fp_archive(
        'si_nmr.castep', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )
    nmr_qe = _make_nmr_fp_archive(
        'si_gipaw.out',
        ['Si', 'Si'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        5.43,
        program_name='Quantum Espresso',
        use_nmr_outputs=True,
    )
    magres = _make_magres_archive(
        'si_nmr.magres', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )

    assert is_geometry_optimization_archive(geom) is True
    assert is_nmr_first_principles_archive(geom, 'si_opt.castep') is False

    assert is_nmr_first_principles_archive(nmr_castep, 'si_nmr.castep') is True
    assert is_geometry_optimization_archive(nmr_castep) is False

    assert is_nmr_first_principles_archive(nmr_qe, 'si_gipaw.out') is True
    assert is_nmr_first_principles_archive(magres, 'si_nmr.magres') is False


def test_structures_match_periodic_wrapping_and_multiframe():
    geom = _make_geom_opt_archive(
        'si_opt.castep',
        ['Si', 'Si'],
        init_frac=[[0, 0, 0], [0.26, 0.26, 0.26]],
        init_a=5.50,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=5.43,
    )
    # Slightly wrapped coordinate (0.9999 ≈ 0.0) and different lattice vs initial frame
    nmr = _make_nmr_fp_archive(
        'si_nmr.castep',
        ['Si', 'Si'],
        [[0.9999, 0.0, 0.0], [0.2501, 0.25, 0.25]],
        5.43,
    )
    # Unrelaxed frame 0 should NOT match NMR; converged frame -1 MUST match
    assert structures_match(geom.data, 0, nmr.data, 0) is False
    assert structures_match(geom.data, -1, nmr.data, 0) is True


def test_full_geomopt_to_nmr_to_magres_chain():
    geom = _make_geom_opt_archive(
        '01_opt/si.castep',
        ['Si', 'Si'],
        init_frac=[[0, 0, 0], [0.26, 0.26, 0.26]],
        init_a=5.50,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=5.43,
    )
    nmr = _make_nmr_fp_archive(
        '02_nmr/si.castep', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )
    magres = _make_magres_archive(
        '02_nmr/si.magres', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )

    parser = MagresParser()
    parser.archive = magres
    parser.basename = 'si.magres'

    linked = parser.link_companion_workflows(
        logger=LOGGER,
        candidates=[
            ('01_opt/si.castep', geom),
            ('02_nmr/si.castep', nmr),
            ('02_nmr/si.magres', magres),
        ],
    )
    assert linked is True
    assert magres.workflow2 is not None
    assert magres.workflow2.name == 'NMR Magres'
    assert magres.workflow2.method.nmr_method_ref is nmr.data.model_method[0]
    assert len(magres.workflow2.tasks) == 2
    assert magres.workflow2.tasks[0].name == 'GeometryOptimization CASTEP'
    assert magres.workflow2.tasks[0].task is geom.workflow2
    assert magres.workflow2.tasks[1].name == 'NMR FirstPrinciples CASTEP'
    assert magres.workflow2.tasks[1].task is nmr.workflow2

    normalize_all(magres)
    errors, warnings = magres.m_validate()
    assert errors == []
    assert warnings == []


def test_multi_compound_upload_links_each_compound_independently():
    si_geom = _make_geom_opt_archive(
        'compound_a/opt/si.castep',
        ['Si', 'Si'],
        init_frac=[[0, 0, 0], [0.26, 0.26, 0.26]],
        init_a=5.50,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=5.43,
    )
    si_nmr = _make_nmr_fp_archive(
        'compound_a/nmr/si.castep',
        ['Si', 'Si'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        5.43,
    )
    si_magres = _make_magres_archive(
        'compound_a/nmr/si.magres',
        ['Si', 'Si'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        5.43,
    )

    c_geom = _make_geom_opt_archive(
        'compound_b/opt/diamond.castep',
        ['C', 'C'],
        init_frac=[[0, 0, 0], [0.27, 0.27, 0.27]],
        init_a=3.62,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=3.56,
    )
    c_nmr = _make_nmr_fp_archive(
        'compound_b/nmr/diamond.castep',
        ['C', 'C'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        3.56,
    )
    c_magres = _make_magres_archive(
        'compound_b/nmr/diamond.magres',
        ['C', 'C'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        3.56,
    )

    all_candidates = [
        ('compound_a/opt/si.castep', si_geom),
        ('compound_a/nmr/si.castep', si_nmr),
        ('compound_a/nmr/si.magres', si_magres),
        ('compound_b/opt/diamond.castep', c_geom),
        ('compound_b/nmr/diamond.castep', c_nmr),
        ('compound_b/nmr/diamond.magres', c_magres),
    ]

    nmr_a, geom_a = select_companion_archives(
        'compound_a/nmr/si.magres', si_magres, all_candidates
    )
    assert nmr_a is si_nmr
    assert geom_a is si_geom

    nmr_b, geom_b = select_companion_archives(
        'compound_b/nmr/diamond.magres', c_magres, all_candidates
    )
    assert nmr_b is c_nmr
    assert geom_b is c_geom


def test_generic_qe_gipaw_linking():
    qe_nmr = _make_nmr_fp_archive(
        'si_gipaw.out',
        ['Si', 'Si'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        5.43,
        program_name='Quantum Espresso',
        use_nmr_outputs=True,
    )
    magres = _make_magres_archive(
        'si.magres',
        ['Si', 'Si'],
        [[0, 0, 0], [0.25, 0.25, 0.25]],
        5.43,
        program_name='Quantum Espresso',
    )

    parser = MagresParser()
    parser.archive = magres
    parser.basename = 'si.magres'
    linked = parser.link_companion_workflows(
        logger=LOGGER, candidates=[('si_gipaw.out', qe_nmr)]
    )
    assert linked is True
    assert len(magres.workflow2.tasks) == 1
    assert magres.workflow2.tasks[0].name == 'NMR FirstPrinciples Quantum Espresso'


def test_standalone_magres_returns_false():
    magres = _make_magres_archive(
        'standalone.magres', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )
    parser = MagresParser()
    parser.archive = magres
    parser.basename = 'standalone.magres'
    assert parser.link_companion_workflows(logger=LOGGER, candidates=[]) is False
    assert magres.workflow2 is None


def test_combined_entry_links_preceding_geomopt_with_mproxy_references():
    geom = _make_geom_opt_archive(
        '01_opt/si.castep',
        ['Si', 'Si'],
        init_frac=[[0, 0, 0], [0.26, 0.26, 0.26]],
        init_a=5.50,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=5.43,
    )
    geom.metadata.entry_id = 'geom_entry_123'

    magres = _make_magres_archive(
        '02_nmr/si.magres', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )
    magres.metadata.entry_id = 'magres_entry_456'

    parser = MagresParser()
    parser.archive = magres
    parser.basename = 'si.magres'

    linked = parser.link_companion_workflows(
        logger=LOGGER,
        candidates=[('01_opt/si.castep', geom)],
    )
    assert linked is True
    assert magres.workflow2 is not None
    assert [t.name for t in magres.workflow2.tasks] == [
        'GeometryOptimization CASTEP',
        'NMR CASTEP',
    ]
    # Task 1 must hold an unresolved MProxy so NOMAD indexes metadata.entry_references
    raw_task_ref = magres.workflow2.tasks[0].m_get('task')
    assert getattr(raw_task_ref, 'm_proxy_value', None) == (
        '../upload/archive/geom_entry_123#/workflow2'
    )
    raw_input_ref = magres.workflow2.inputs[0].m_get('section')
    assert getattr(raw_input_ref, 'm_proxy_value', None) == (
        '../upload/archive/geom_entry_123#/data/model_system/0'
    )


def test_min_image_distance_on_skewed_triclinic_cell():
    # Naive per-axis wrapping gives |(0.5, 0.5, 0) . L| = sqrt(20); the image
    # (-0.5, 0.5, 0) reaches sqrt(5), which only the 27-image search finds.
    lattice = np.array([[5.0, 0.0, 0.0], [3.0, 4.0, 0.0], [0.0, 0.0, 5.0]])
    dist = _min_image_distances(np.array([0.5, 0.5, 0.0]), lattice)
    assert float(dist) == pytest.approx(np.sqrt(5.0))


def test_structures_match_skewed_cell_translated_structure():
    lattice_frac = [[0.0, 0.0, 0.0], [0.5, 0.25, 0.1], [0.3, 0.6, 0.8]]
    shifted = [[x + 1.0, y, z] for x, y, z in lattice_frac]
    a = _make_magres_archive('a/si.magres', ['Si', 'Si', 'Si'], lattice_frac, 5.0)
    b = _make_magres_archive('b/si.magres', ['Si', 'Si', 'Si'], shifted, 5.0)
    assert structures_match(a.data, 0, b.data, 0) is True


def test_structures_match_origin_shifted_structure():
    base = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.0, 0.5, 0.5]]
    shift = np.array([0.3, 0.1, 0.2])
    moved = [list((np.array(p) + shift) % 1.0) for p in base]
    a = _make_magres_archive('a/mgo.magres', ['Mg', 'O', 'O'], base, 5.0)
    b = _make_magres_archive('b/mgo.magres', ['Mg', 'O', 'O'], moved, 5.0)
    assert structures_match(a.data, 0, b.data, 0) is True

    broken = [list(p) for p in moved]
    broken[2] = [0.0, 0.2, 0.5]
    c = _make_magres_archive('c/mgo.magres', ['Mg', 'O', 'O'], broken, 5.0)
    assert structures_match(a.data, 0, c.data, 0) is False


def test_structures_match_uses_hungarian_assignment_not_greedy():
    # Along x in a 10 A cube: greedy pairs A0 with B0 and strands A1 beyond the
    # tolerance; the optimal assignment A0->B1, A1->B0 is within 0.05 A.
    a = _make_magres_archive(
        'a/si.magres', ['Si', 'Si'], [[0.502, 0, 0], [0.5, 0, 0]], 10.0
    )
    b = _make_magres_archive(
        'b/si.magres', ['Si', 'Si'], [[0.5, 0, 0], [0.506, 0, 0]], 10.0
    )
    assert structures_match(a.data, 0, b.data, 0) is True


def test_align_atom_indices_maps_reordered_elements():
    src = _make_magres_archive(
        'src/x.magres',
        ['H', 'C', 'O'],
        [[0.1, 0.0, 0.0], [0.5, 0.5, 0.0], [0.2, 0.7, 0.3]],
        10.0,
    )
    dst = _make_magres_archive(
        'dst/x.magres',
        ['C', 'H', 'O'],
        [[0.5, 0.5, 0.0], [0.1, 0.0, 0.0], [0.2, 0.7, 0.3]],
        10.0,
    )
    assert align_atom_indices(src.data, 0, dst.data, 0) == [1, 0, 2]

    moved = _make_magres_archive(
        'moved/x.magres',
        ['C', 'H', 'O'],
        [[0.5, 0.5, 0.0], [0.1, 0.0, 0.0], [0.2, 0.9, 0.3]],
        10.0,
    )
    assert align_atom_indices(src.data, 0, moved.data, 0) is None


def test_tier1_rejects_same_stem_different_polymorph_or_volume():
    magres = _make_magres_archive(
        'dir/si.magres', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )
    other_volume = _make_nmr_fp_archive(
        'dir/si.castep', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 4.0
    )
    other_polymorph = _make_nmr_fp_archive(
        'dir/si.castep', ['Si', 'Si'], [[0, 0, 0], [0.5, 0.5, 0.5]], 5.43
    )
    for candidate in (other_volume, other_polymorph):
        nmr, geom = select_companion_archives(
            'dir/si.magres', magres, [('dir/si.castep', candidate)]
        )
        assert nmr is None
        assert geom is None


def test_combined_geomopt_to_nmr_sets_nmr_method_ref():
    geom = _make_geom_opt_archive(
        '01_opt/si.castep',
        ['Si', 'Si'],
        init_frac=[[0, 0, 0], [0.26, 0.26, 0.26]],
        init_a=5.50,
        final_frac=[[0, 0, 0], [0.25, 0.25, 0.25]],
        final_a=5.43,
    )
    magres = _make_magres_archive(
        '02_nmr/si.magres', ['Si', 'Si'], [[0, 0, 0], [0.25, 0.25, 0.25]], 5.43
    )
    parser = MagresParser()
    parser.archive = magres
    parser.basename = 'si.magres'
    assert parser.link_companion_workflows(
        logger=LOGGER, candidates=[('01_opt/si.castep', geom)]
    )
    assert magres.workflow2.method.nmr_method_ref is magres.data.model_method[-1]


def test_collect_upload_candidates_paginates_beyond_ten_entries(monkeypatch):
    import nomad.search as nomad_search  # noqa: PLC0415

    total = 25
    entries = [
        {'entry_id': f'e{i}', 'mainfile': f'calc_{i}/out.castep'} for i in range(total)
    ]
    calls: list[str | None] = []

    def fake_search(**kwargs):
        pagination = kwargs['pagination']
        start = int(pagination.page_after_value or 0)
        calls.append(pagination.page_after_value)
        page = entries[start : start + 10]
        next_after = str(start + 10) if start + 10 < total else None
        return SimpleNamespace(
            data=page,
            pagination=SimpleNamespace(next_page_after_value=next_after),
        )

    monkeypatch.setattr(nomad_search, 'search', fake_search)

    class FakeContext:
        def load_archive(self, entry_id, upload_id, _):
            return EntryArchive(metadata=EntryMetadata(entry_id=entry_id))

    archive = SimpleNamespace(
        metadata=SimpleNamespace(
            upload_id='upload_1', entry_id='self', main_author=None
        ),
        m_context=FakeContext(),
    )
    parser = MagresParser()
    parser.archive = archive
    candidates = parser._collect_upload_candidates(LOGGER)
    assert len(candidates) == total
    assert {path for path, _ in candidates} == {e['mainfile'] for e in entries}
    assert calls == [None, '10', '20']
