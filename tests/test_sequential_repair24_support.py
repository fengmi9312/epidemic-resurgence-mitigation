"""Software checks for isolated result transport and plotting helpers."""
import ast
import io
from pathlib import Path
import tarfile

import pytest

from experiments.sequential_vaccination_transition import repair24_sync, repair24_transport
from analysis_pipeline.script_tmp import sequential_repair24_plot_support as support

ROOT = Path(__file__).resolve().parents[1]


def functions(path):
    tree = ast.parse(path.read_text(encoding='utf-8'))
    return {item.name: ast.dump(item, include_attributes=False) for item in tree.body if isinstance(item, ast.FunctionDef)}


def test_transport_helpers_preserve_reviewed_local_behavior_without_old_import():
    old = functions(ROOT / 'experiments/sequential_vaccination_transition/simple_sync.py')
    new = functions(ROOT / 'experiments/sequential_vaccination_transition/repair24_transport.py')
    assert set(new) == {'local', 'file_record', 'read_json', 'wsl_path', 'extract_selected'}
    assert all(value == old[name] for name, value in new.items())
    assert repair24_sync.transport is repair24_transport
    assert not hasattr(repair24_transport, 'main')
    assert not hasattr(repair24_transport, 'REMOTE_ARCHIVE_SCRIPT')


def test_plot_helpers_preserve_values_and_do_not_import_old_plot_or_science():
    from analysis_pipeline.script_tmp import plot_sequential_vaccination_transition_repair24 as plot
    old = functions(ROOT / 'analysis_pipeline/script_tmp/plot_sequential_vaccination_transition_restart.py')
    new = functions(ROOT / 'analysis_pipeline/script_tmp/sequential_repair24_plot_support.py')
    assert set(new) == {'owned', 'read_json', 'record', 'check_record', 'verify_frame', 'colour_scales'}
    assert all(value == old[name] for name, value in new.items())
    assert plot.original is support
    assert not hasattr(support, 'render')
    assert not hasattr(support, 'verify_receipts')
    tree = ast.parse(Path(support.__file__).read_text(encoding='utf-8'))
    names = [item.module or '' for item in ast.walk(tree) if isinstance(item, ast.ImportFrom)]
    assert not any('experiments' in name or 'plot_sequential_vaccination_transition_restart' in name for name in names)


def make_archive(tmp_path, name, payload):
    assert tmp_path.resolve().is_relative_to(ROOT / 'tests')
    path = tmp_path / 'input.tar'
    with path.open('xb') as raw, tarfile.open(fileobj=raw, mode='w') as archive:
        item = tarfile.TarInfo(name)
        item.size = len(payload)
        archive.addfile(item, io.BytesIO(payload))
    return path


def test_isolated_extractor_copies_once_and_reuses_identical_only(tmp_path, monkeypatch):
    monkeypatch.setattr(repair24_transport, 'ROOT', tmp_path)
    archive = make_archive(tmp_path, 'outputs/example.json', b'{"valid":true}')
    result = repair24_transport.extract_selected(archive, ['outputs/example.json'])
    assert result == {'selected_files': 1, 'copied_files': 1, 'identical_files_reused': 0}
    assert repair24_transport.extract_selected(archive, ['outputs/example.json'])['identical_files_reused'] == 1
    assert (tmp_path / 'outputs/example.json').read_bytes() == b'{"valid":true}'


def test_isolated_extractor_rejects_different_existing_bytes(tmp_path, monkeypatch):
    monkeypatch.setattr(repair24_transport, 'ROOT', tmp_path)
    archive = make_archive(tmp_path, 'outputs/value.bin', b'new')
    destination = tmp_path / 'outputs/value.bin'
    destination.parent.mkdir()
    destination.write_bytes(b'old')
    with pytest.raises(ValueError, match='existing local file differs'):
        repair24_transport.extract_selected(archive, ['outputs/value.bin'])
    assert destination.read_bytes() == b'old'


@pytest.mark.parametrize('name', ['../outside.bin', 'AnalysisData/value.bin'])
def test_isolated_extractor_rejects_traversal_and_protected_owners(tmp_path, monkeypatch, name):
    monkeypatch.setattr(repair24_transport, 'ROOT', tmp_path)
    archive = make_archive(tmp_path, name, b'bad')
    with pytest.raises(ValueError):
        repair24_transport.extract_selected(archive, [name])


def test_isolated_colour_scales_keep_negative_improvement_and_shared_objective_range():
    import pandas as pd
    frame = pd.DataFrame({'objective': ['cumulative_infections']*2, 'source_sequential_final': [0.1, 0.4],
                          'sequential_final': [0.3, 0.3], 'sequential_vaccine_preference_pp': [-6, 2],
                          'sequential_npi_preference_pp': [4, -11]})
    scales = support.colour_scales(frame)['cumulative_infections']
    assert scales['burden'] == 30
    assert scales['improvement'] == pytest.approx(20)
    assert scales['preference'] == 15
