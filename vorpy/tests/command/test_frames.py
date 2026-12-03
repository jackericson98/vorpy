from pathlib import Path
from types import SimpleNamespace
import weakref
import io

import pytest

from vorpy.src.command.vpy_cmnd import Command
from vorpy.src.inputs.frames import iter_pdb_frames
from vorpy.src.inputs.pdb import read_pdb
from vorpy.src.output.pdb import write_pdb
from vorpy.src.network.network import Network
from vorpy.src.system import System


def atom(x):
    return (f'ATOM      1  CA  ALA A   1    {x:8.3f}{0.:8.3f}{0.:8.3f}'
            '  1.00  0.00           C\n')


@pytest.mark.parametrize('delimiter', ['ENDMDL', 'END'])
def test_stream_frames_and_cleanup(tmp_path, delimiter):
    source = tmp_path / 'trajectory.pdb'
    source.write_text('TITLE first\nMODEL        1\n' + atom(1) + delimiter + '\n'
                      'TITLE second\nMODEL        2\n' + atom(2))
    frames = iter_pdb_frames(source)
    number, path = next(frames)
    assert number == 1
    assert atom(1) in Path(path).read_text()
    assert atom(2) not in Path(path).read_text()
    number, path = next(frames)
    assert number == 2
    assert 'TITLE second' in Path(path).read_text()
    assert atom(1) not in Path(path).read_text()
    assert atom(2) in Path(path).read_text()
    frames.close()
    assert not Path(path).exists()


def test_empty_trajectory(tmp_path):
    source = tmp_path / 'empty.pdb'
    source.write_text('HEADER empty\nEND\n')
    with pytest.raises(ValueError, match='No atom frames'):
        list(iter_pdb_frames(source))


@pytest.mark.parametrize('delimiter', ['ENDMDL', 'END'])
def test_default_reader_and_export_use_only_frame_one(tmp_path, monkeypatch, delimiter):
    source = tmp_path / 'trajectory.pdb'
    source.write_text('MODEL        1\n' + atom(1) + delimiter + '\n'
                      'MODEL        2\n' + atom(2) + delimiter + '\n')
    system = SimpleNamespace(files={'base_file': str(source), 'vpy_dir': None, 'dir': None},
                             type='mol', sol=None, print_actions=False)
    read_pdb(system)
    assert system.frame_count == 2
    assert system.loaded_frame_count == 1
    assert system.frame_index == 1
    assert len(system.balls) == 1
    assert system.balls.iloc[0]['loc'][0] == 1.
    monkeypatch.chdir(tmp_path)
    write_pdb([0], 'result', system)
    output = (tmp_path / 'result.pdb').read_text()
    assert atom(1) in output
    assert atom(2) not in output


def test_network_progress_identifies_frame():
    events = []
    system = SimpleNamespace(frame_count=11, frame_index=1,
                             update_progress=lambda **kwargs: events.append(kwargs))
    net = SimpleNamespace(sys=system, progress_process_prefix=None,
                          progress_network_name=None, group_name='trajectory')
    Network.update_progress(net, 'Vertices: 27', 0.4)
    assert events[0]['network'] == 'trajectory - Frame 1/11'


def test_system_progress_uses_network_label_not_object_repr():
    system = System(simple=True, make_dir=False)
    network = SimpleNamespace(group_name='full_system')

    system.update_progress('Building interface', 25.0, network=network)

    assert system.run_network == 'full_system'
    assert '<vorpy.' not in str(system.run_network)


def test_tty_progress_redraws_edge_and_vertex_updates_in_place(monkeypatch):
    stream = io.StringIO()
    stream.isatty = lambda: True
    monkeypatch.setattr('sys.stdout', stream)
    monkeypatch.setattr('vorpy.src.system.system.time.perf_counter', lambda: 100.0)
    system = System(simple=True, make_dir=False)

    system.update_progress('Edges: 1 / 2', 50.0, network='source')
    system.update_progress('Vertices: 1 / 2', 50.0, network='source')

    output = stream.getvalue()
    assert '\n' not in output
    assert output.count('\r') == 2
    assert '\r0:00:00.00 - source - Vertices' in output
    assert output.endswith('source - Vertices: 1 / 2 - 50%')


def test_redirected_progress_does_not_emit_carriage_return_fragments(monkeypatch):
    stream = io.StringIO()
    stream.isatty = lambda: False
    monkeypatch.setattr('sys.stdout', stream)
    system = System(simple=True, make_dir=False)

    for count in range(100):
        system.update_progress(f'Edges: {count} / 100', count, network='source')

    assert stream.getvalue() == ''


def test_batch_progress_stream_emits_throttled_in_stage_percentages(monkeypatch):
    stream = io.StringIO()
    stream.isatty = lambda: False
    monkeypatch.setattr('sys.stdout', stream)
    monkeypatch.setenv('VORPY_PROGRESS_STREAM', '1')
    system = System(simple=True, make_dir=False)
    clock = [100.0]
    monkeypatch.setattr('vorpy.src.system.system.time.perf_counter', lambda: clock[0])
    system.update_progress('Vertices', 0, network='water_frontier_1')
    for elapsed, percentage in [(0.1, 5), (0.6, 12), (0.7, 15), (1.2, 50)]:
        clock[0] = 100.0 + elapsed
        system.update_progress('Vertices', percentage, network='water_frontier_1')
    output = stream.getvalue()
    assert 'Vertices - 12.00 %' in output
    assert 'Vertices - 50.00 %' in output
    assert 'Vertices - 5.00 %' not in output
    assert 'Vertices - 15.00 %' not in output
    assert '\r' not in output


@pytest.mark.parametrize('tty', [True, False])
def test_pbc_vertex_progress_respects_terminal_mode(monkeypatch, tty):
    stream = io.StringIO()
    stream.isatty = lambda: tty
    monkeypatch.setattr('sys.stdout', stream)
    monkeypatch.delenv('VORPY_PROGRESS_STREAM', raising=False)
    system = System(simple=True, make_dir=False)
    system.periodic_images = True
    clock = [100.0]
    monkeypatch.setattr('vorpy.src.system.system.time.perf_counter', lambda: clock[0])

    system.update_progress('Vertices | Setup', 0, network='cube')
    system.update_progress('Vertices: 1 / ~20', 5)
    system.update_progress('Vertices: 2 / ~20', 10)
    clock[0] += 1
    system.update_progress('Vertices: 10 / ~20', 50)
    system.update_progress('Vertices: 12 / 12', 100)

    output = stream.getvalue()
    if tty:
        assert '\r0:00:00.00 - cube - Vertices | Setup - 0%' in output
        assert 'Vertices: 10 / ~20 - 50%' in output
        assert '\n' not in output
        return
    assert 'Vertices | Setup - 0.00 %\n' in output
    assert 'Vertices: 1 / ~20 - 5.00 %\n' in output
    assert 'Vertices: 2 / ~20' not in output
    assert 'Vertices: 10 / ~20 - 50.00 %\n' in output
    assert 'Vertices: 12 / 12 - 100.00 %\n' in output
    assert '\r' not in output


def test_progress_payloads_use_stable_labels_and_errors_start_cleanly(monkeypatch):
    stream = io.StringIO()
    stream.isatty = lambda: True
    monkeypatch.setattr('sys.stdout', stream)
    system = System(simple=True, make_dir=False)

    system.update_progress(object(), 25.0, network=SimpleNamespace(group_name='source'))
    system.finish_progress_line()
    print('progress failure', file=stream)

    output = stream.getvalue()
    assert '0x' not in output
    assert output.split('\r')[-1] == 'progress failure\n'


def test_standalone_redirected_progress_is_line_safe(monkeypatch):
    stream = io.StringIO()
    stream.isatty = lambda: False
    monkeypatch.setattr('sys.stdout', stream)
    net = SimpleNamespace(
        sys=None,
        progress_process_prefix=None,
        progress_network_name='source',
        group_name='source',
        settings={'verbose': True},
        metrics={'start': 0.0},
        _progress_line_len=0,
    )

    for count in range(101):
        Network.update_progress(net, 'Edges', count)

    output = stream.getvalue()
    assert '\r' not in output
    assert output.count('\n') == 2


@pytest.mark.parametrize('explicit', [True, False])
def test_batch_uses_independent_systems_and_standard_exports(tmp_path, monkeypatch, capsys, explicit):
    source = tmp_path / 'trajectory.pdb'
    source.write_text('MODEL        1\n' + atom(1) + 'ENDMDL\n'
                      'MODEL        2\n' + atom(2) + 'ENDMDL\n')
    monkeypatch.chdir(tmp_path)
    replies = iter(['y', 'n'])
    monkeypatch.setattr('builtins.input', lambda prompt: pytest.fail('Unexpected prompt') if explicit else next(replies))
    monkeypatch.setattr('sys.argv', ['vorpy', str(source)] + (['--all-frames'] if explicit else []) + [
                                   '-e', 'dir', str(tmp_path / 'results'),
                                   '-e', 'only', 'pdb', '-s', 'nt', 'pow'])
    seen = []
    monkeypatch.setattr(Command, 'create_groups', lambda self: None)
    original_export = Command.run_exports

    def export(command):
        seen.append((command.sys.balls.iloc[0]['loc'][0],
                     command.settings_dict['net_type'], command.sys.files['dir']))
        original_export(command)

    monkeypatch.setattr(Command, 'run_exports', export)
    Command().run()
    output = capsys.readouterr().out
    assert '2 frames found' in output
    assert 'Processing frame 1:' in output
    assert 'Processing frame 2:' in output
    assert '1 frame loaded (frame 1 only)' not in output
    assert '1 frame loaded (frame 2 only)' not in output
    assert [item[:2] for item in seen] == [(1., 'pow'), (2., 'pow')]
    for index, (_, _, directory) in enumerate(seen, 1):
        assert Path(directory) == tmp_path / 'results' / 'trajectory' / 'frames' / f'frame_{index:04d}'
        assert (Path(directory) / 'trajectory.pdb').exists()


@pytest.mark.parametrize('answers, expected', [(['y'], 'all'), (['YES'], 'all'),
                                             ([''], 'all'), (['n', '1'], 'first'),
                                             (['no', '1'], 'first'), (['maybe', 'y'], 'all')])
def test_frame_prompt_routes_answer(tmp_path, monkeypatch, answers, expected):
    source = tmp_path / 'trajectory.pdb'
    source.write_text(atom(1) + 'END\n' + atom(2) + 'END\n')
    monkeypatch.setattr('sys.argv', ['vorpy', str(source)])
    replies = iter(answers + (['n'] if expected == 'all' else []))
    prompts = []
    def respond(prompt):
        prompts.append(prompt)
        return next(replies)
    monkeypatch.setattr('builtins.input', respond)
    command = Command(sys=SimpleNamespace())
    actions = []
    monkeypatch.setattr(command, 'run_all_frames', lambda total_frames: actions.append(('all', total_frames)))
    monkeypatch.setattr(command, 'parse_commands', lambda: None)
    monkeypatch.setattr(command, '_process_system', lambda: actions.append(('first', 1)))
    command.run()
    assert actions == [(expected, 2 if expected == 'all' else 1)]
    all_answers = answers if expected == 'all' else answers[:-1]
    assert prompts == (['2 frames found. Run all? [Y/n] '] * len(all_answers)
                       + (['Parallelize frame runs? [Y/n] '] if expected == 'all' else
                          ['Which frame should be run? [1-2] ']))


def test_frame_prompt_loads_selected_frame(tmp_path, monkeypatch):
    source = tmp_path / 'trajectory.pdb'
    source.write_text(atom(1) + 'END\n' + atom(2) + 'END\n')
    monkeypatch.setattr('sys.argv', ['vorpy', str(source)])
    replies = iter(['n', 'outside', '3', '2'])
    monkeypatch.setattr('builtins.input', lambda prompt: next(replies))
    observed = []
    command = Command()
    monkeypatch.setattr(command, 'parse_commands', lambda: None)
    monkeypatch.setattr(command, '_process_system', lambda: observed.append(
        (command.sys.frame_index, command.sys.frame_count,
         command.sys.balls.iloc[0]['loc'][0], command.sys.files['base_file'])))
    command.run()
    assert observed == [(2, 2, 2., str(source))]
    assert command._selected_frame_tempdir is None


def test_batch_collects_previous_frame_before_loading_next(tmp_path, monkeypatch):
    from vorpy.src.command import vpy_cmnd

    source = tmp_path / 'trajectory.pdb'
    source.write_text(atom(1) + 'END\n' + atom(2) + 'END\n')
    monkeypatch.setattr('sys.argv', ['vorpy', str(source), '--all-frames',
                                   '-e', 'dir', str(tmp_path / 'results')])
    real_system = vpy_cmnd.System
    references = []

    def load_frame(*args, **kwargs):
        # Check before constructing frame 2, not merely after the whole run.
        assert all(ref() is None for ref in references)
        system = real_system(*args, **kwargs)
        references.append(weakref.ref(system))
        return system

    def process(command):
        # Model the cycles retained by groups, networks and their caches.
        command.sys.test_network = SimpleNamespace(system=command.sys, geometry=bytearray(1024))

    monkeypatch.setattr(vpy_cmnd, 'System', load_frame)
    monkeypatch.setattr(Command, '_process_system', process)
    command = Command()
    command.run()
    assert len(references) == 2
    assert all(ref() is None for ref in references)
    assert command.sys is None
