import numpy as np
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
