"""The consolidated report is lossless for sample outcomes and old runs still load."""

from bridge.held_split import build_recurrence
from bridge.outcome import OutcomeSettings, outcomes_from_tables, read_csv
from bridge.report_layout import IDENTIFICATION, REPORT, RESISTANCE, input_table, merge_report


def test_merge_keeps_controls_and_repeats_sample_fields():
    outcomes = [{'sample': 'A', 'outcome': 'detected', 'total_read_pairs': '30000'},
                {'sample': 'NEG_1', 'outcome': 'negative_control'},
                {'sample': 'missing', 'outcome': 'not_run'}]
    clinical = [{'sample': 'A', 'organism': 'Example alpha', 'resistance_genes': 'a'},
                {'sample': 'A', 'organism': 'Example beta', 'resistance_genes': 'b'}]
    rows = merge_report(outcomes, clinical)
    assert [(r['sample'], r['organism']) for r in rows] == [
        ('A', 'Example alpha'), ('A', 'Example beta'), ('NEG_1', ''), ('missing', '')]
    assert [r['total_read_pairs'] for r in rows[:2]] == ['30000', '30000']
    assert [r['resistance_genes'] for r in rows[:2]] == ['a', 'b']


def test_tables_and_recurrence_accept_mixed_layouts(tmp_path):
    old, new = tmp_path / 'old', tmp_path / 'new'
    old.mkdir()
    (new / 'evidence').mkdir(parents=True)
    header = 'sample,run_id,organism,genus,status\n'
    (old / 'identification_summary_all.csv').write_text(header + 'A,OLD,Example alpha,Example,report\n')
    (new / IDENTIFICATION).write_text(header + 'B,NEW,Example beta,Example,report\n')
    (new / 'identification_summary_all.csv').write_text(header + 'C,STALE,Stale,Stale,report\n')
    assert input_table(new, IDENTIFICATION) == new / IDENTIFICATION
    out, runs = build_recurrence([old, new], tmp_path / 'recurrence.csv')
    assert runs == 2
    assert {row['run_id'] for row in read_csv(out)} == {'OLD', 'NEW'}
    dest = tmp_path / 'report'
    outcomes_from_tables(new, OutcomeSettings(), dest=dest)
    assert [(row['sample'], row['organism']) for row in read_csv(dest / REPORT)] == [('B', 'Example beta')]
    assert (dest / RESISTANCE).is_file()
    assert not (new / REPORT).exists()


def test_tables_mode_keeps_archived_depth_and_missing_status(tmp_path):
    (tmp_path / REPORT).write_text(
        'sample,run_id,outcome,total_read_pairs\n'
        'low,R,insufficient_reads,125\n'
        'absent,R,not_run,\n'
        'water,R,negative_control,15000\n')
    dest = tmp_path / 'rebuilt'
    outcomes_from_tables(tmp_path, OutcomeSettings(), dest=dest)
    rows = {row['sample']: row for row in read_csv(dest / REPORT)}
    assert (rows['low']['outcome'], rows['low']['total_read_pairs']) == ('insufficient_reads', '125')
    assert rows['absent']['outcome'] == 'not_run'
    assert rows['water']['outcome'] == 'negative_control'
    assert not (dest / 'low').exists()
