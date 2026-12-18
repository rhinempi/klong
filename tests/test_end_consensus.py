import csv
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

CORE = os.environ.get('MEGAHIT_TEST_CORE')


def sam_record(name, sequence, cigar, reference='ref', position=1, flag=0):
    return '{}\t{}\t{}\t{}\t60\t{}\t*\t0\t0\t{}\t*\n'.format(
        name, flag, reference, position, cigar, sequence)


def fasta_sequences(path):
    lines = Path(path).read_text().splitlines()
    return {header[1:].split()[0]: seq for header, seq in zip(lines[::2], lines[1::2])}


@unittest.skipUnless(CORE, 'set MEGAHIT_TEST_CORE to the reference-sort-enabled core')
class ReferenceSortTest(unittest.TestCase):
    def test_total_budget_is_capped_independent_of_sorter_threads(self):
        header = '@SQ\tSN:ref\tLN:10\n'
        for options, ceiling in [([], 61440), (['-t', '128'], 61440),
                                 (['--memory-mib', '128', '-t', '4'], 128)]:
            with self.subTest(options=options):
                result = subprocess.run([CORE, 'refsort', *options], input=header,
                                        capture_output=True, text=True, check=True)
                self.assertRegex(result.stderr, r'threads, \d+ MiB budget')
                budget = int(result.stderr.split()[3])
                self.assertGreaterEqual(budget, 8)
                self.assertLessEqual(budget, ceiling)
        above_cap = subprocess.run([CORE, 'refsort', '--memory-mib', '61441'], input=header,
                                   capture_output=True, text=True)
        self.assertNotEqual(above_cap.returncode, 0)
        self.assertIn('must be between 8 and 61440 MiB', above_cap.stderr)

    def test_header_order_and_unchanged_alignment_records(self):
        header = '@HD\tVN:1.6\tSO:coordinate\tSS:coordinate:test\n@SQ\tSN:z\tLN:10\n@SQ\tSN:a\tLN:10\n'
        rows = [sam_record('one', 'A', '1M', reference='a'),
                sam_record('two', 'T', '1M', reference='z', position=8),
                sam_record('three', 'C', '1M', reference='z', position=1),
                sam_record('unmapped', 'C', '*', reference='*', position=0, flag=4)]
        result = subprocess.run([CORE, 'refsort', '-t', '4'], input=header + ''.join(rows),
                                capture_output=True, text=True, check=True)
        lines = result.stdout.splitlines()
        self.assertEqual(lines[:3], ['@HD\tVN:1.6\tSO:unsorted\tGO:reference', *header.splitlines()[1:]])
        self.assertEqual([line.split('\t')[2] for line in lines[3:]], ['z', 'z', 'a', '*'])
        self.assertCountEqual(lines[3:], [line.rstrip('\n') for line in rows])

    def test_spill_matches_in_memory_grouping(self):
        with tempfile.TemporaryDirectory(prefix='klong-refsort-') as name:
            root = Path(name)
            source = root / 'reads.sam'
            row_a = sam_record('same', 'A' * 144, '144M', reference='a')
            row_z = sam_record('same', 'C' * 144, '144M', reference='z')
            with source.open('w') as stream:
                stream.write('@SQ\tSN:z\tLN:150\n@SQ\tSN:a\tLN:150\n')
                for i in range(60):
                    stream.write((row_a + row_z) * 1000)
            outputs = []
            for mib in ('8', '128'):
                output = root / f'{mib}.sam'
                with source.open('rb') as reads, output.open('wb') as sorted_reads:
                    result = subprocess.run([CORE, 'refsort', '-t', '4', '--memory-mib', mib, '--tmp-dir', root],
                                            stdin=reads, stdout=sorted_reads, stderr=subprocess.PIPE, check=True)
                outputs.append(output.read_bytes())
                if mib == '8':
                    self.assertRegex(result.stderr, rb'[1-9][0-9]* spilled runs')
                else:
                    self.assertIn(b'0 spilled runs', result.stderr)
            self.assertEqual(outputs[0], outputs[1])
            self.assertFalse(list(root.glob('klong-refsort-*')))

    def test_missing_reference_header_is_reported(self):
        result = subprocess.run([CORE, 'refsort'], input=sam_record('read', 'A', '1M'),
                                capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Unknown SAM reference ref', result.stderr)


@unittest.skipUnless(CORE, 'set MEGAHIT_TEST_CORE to the consensus-enabled core')
class NativeConsensusTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='megahit-consensus-')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.reference = self.root / 'ends.fa'
        self.output = self.root / 'extended.fa'
        self.stats = self.root / 'stats.tsv'

    def run_engine(self, records, references=None, extra_sams=None, check=True, threads=None):
        references = references or {'ref': 'ACGT'}
        self.reference.write_text(''.join('>{}\n{}\n'.format(name, seq) for name, seq in references.items()))
        header = ''.join('@SQ\tSN:{}\tLN:{}\n'.format(name, len(seq)) for name, seq in references.items())
        sam = self.root / 'reads.sam'
        sam.write_text(header + ''.join(records))
        sams = [str(sam)]
        for i, rows in enumerate(extra_sams or []):
            path = self.root / 'extra.{}.sam'.format(i)
            path.write_text(header + ''.join(rows))
            sams.append(str(path))
        options = [] if threads is None else ['-t', str(threads)]
        return subprocess.run([CORE, 'endconsensus'] + options + [str(self.reference), str(self.output),
                               str(self.stats)] + sams, capture_output=True, text=True, check=check)

    def snapshot(self):
        return (self.output.read_bytes(), Path(str(self.output) + '.info').read_bytes(), self.stats.read_bytes())

    def test_reference_sorted_stream_matches_independent_reads(self):
        refs = {'left|start': 'ACGT', 'no_alignment': 'ACGT', 'right|end': 'ACGT'}
        self.reference.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in refs.items()))
        left = sam_record('duplicate', 'GACGT', '1S4M', reference='left|start', flag=16)
        right = sam_record('duplicate', 'ACGTA', '4M1S', reference='right|end')
        sam = self.root / 'unsorted.sam'
        sam.write_text(right + left + right)
        args = [CORE, 'endconsensus', '--independent-reads',
                str(self.reference), str(self.output), str(self.stats)]
        subprocess.run(args + [str(sam)], check=True, capture_output=True)
        expected = self.snapshot()
        sorted_args = args[:2] + ['--reference-sorted'] + args[2:] + ['-']
        subprocess.run(sorted_args, input=left + right + right, text=True, check=True, capture_output=True)
        self.assertEqual(self.snapshot(), expected)
        self.assertIn(b'no_alignment\t4\t0\t0\t0\t0\t0\n', expected[2])
        result = subprocess.run(sorted_args, input=right + left, text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('SAM references must appear in FASTA order', result.stderr)

    def test_parallel_matches_serial_across_query_boundaries_and_libraries(self):
        sequence = 'ACGT' * 24
        references = {'ref{}'.format(i) + ('|start' if i % 3 == 0 else '|end' if i % 3 == 1 else ''):
                      sequence for i in range(31)}
        names = list(references)
        rows = []
        for i in range(12000):
            name, ref = 'query' + str(i), names[i % len(names)]
            rows.append(sam_record(name, 'GA' + sequence + 'TGC', '2S96M3S', reference=ref,
                                   flag=16 if i % 2 else 0))
            rows.append(sam_record(name, 'TT' + sequence + 'AAA', '2S96M3S', reference=ref))
            if i % 7 == 0:
                rows.append(sam_record(name, 'TT' + sequence + 'AAA', '2S96M3S', reference=ref, flag=256))
        extra = [[sam_record('query' + str(i), 'CA' + sequence + 'TGC', '2S96M3S',
                             reference=names[i % len(names)]) for i in range(1000)], []]
        self.run_engine(rows, references, extra_sams=extra, threads=1)
        expected = self.snapshot()
        for threads in (2, 4, 8):
            with self.subTest(threads=threads):
                self.run_engine(rows, references, extra_sams=extra, threads=threads)
                self.assertEqual(self.snapshot(), expected)

    def test_parallel_does_not_split_a_large_query_group(self):
        rows = [sam_record('same', 'ACGTA', '4M1S')] * 12000
        rows += [sam_record('different', 'ACGTA', '4M1S')]
        self.run_engine(rows, threads=1)
        expected = self.snapshot()
        self.run_engine(rows, threads=8)
        self.assertEqual(self.snapshot(), expected)
        self.assertIn(' multi=2 support_reads=2 ', self.output.read_text())

    def test_parallel_handles_crlf_and_unterminated_last_line(self):
        rows = [sam_record(str(i), 'ACGTA', '4M1S').replace('\n', '\r\n') for i in range(50)]
        rows[-1] = rows[-1].rstrip('\r\n')
        self.run_engine(rows, threads=1)
        expected = self.snapshot()
        self.run_engine(rows, threads=8)
        self.assertEqual(self.snapshot(), expected)

    def test_parallel_worker_failure_does_not_publish_output(self):
        rows = [sam_record(str(i), 'ACGTA', '4M1S') for i in range(400)]
        rows.insert(250, sam_record('bad', 'ACGTA', '2M1S2M'))
        result = self.run_engine(rows, threads=4, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Internal soft clip', result.stderr)
        self.assertFalse(self.output.exists())
        self.assertFalse(self.stats.exists())

    def test_invalid_thread_counts_are_rejected(self):
        for value in (0, -1, 'abc', 2 ** 32):
            with self.subTest(value=value):
                result = self.run_engine([], threads=value, check=False)
                self.assertNotEqual(result.returncode, 0)

    def test_five_A_beats_four_G(self):
        rows = [sam_record(str(i), 'ACGTA', '4M1S') for i in range(5)]
        rows += [sam_record('g' + str(i), 'ACGTG', '4M1S') for i in range(4)]
        self.run_engine(rows)
        self.assertEqual(fasta_sequences(self.output), {'ref': 'ACGTA'})
        with self.stats.open() as source:
            stats = list(csv.DictReader(source, delimiter='\t'))[0]
        self.assertEqual(stats['primary_reads'], '9')
        self.assertEqual(stats['overhang_reads'], '9')
        self.assertEqual(stats['secondary_reads'], '0')
        self.assertIn(' flag=0 multi=9 support_reads=9 ', self.output.read_text())
        self.assertEqual(stats['right_added'], '1')

    def test_left_and_right_consensus_orientation(self):
        self.run_engine([sam_record('r', 'GAACGTTG', '2S4M2S')])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'GAACGTTG')

    def test_only_outward_side_of_extracted_fragments_is_extended(self):
        references = {'x|start': 'ACGT', 'x|end': 'ACGT', 'whole': 'ACGT'}
        rows = [sam_record(name, 'GAACGTTG', '2S4M2S', reference=name) for name in references]
        self.run_engine(rows, references)
        self.assertEqual(fasta_sequences(self.output),
                         {'x|start': 'GAACGT', 'x|end': 'ACGTTG', 'whole': 'GAACGTTG'})

    def test_soft_clip_projection_from_inset_alignment(self):
        self.run_engine([sam_record('r', 'GAACGTTG', '3S2M3S', position=2)])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'GAACGTTG')

    def test_internal_insertion_does_not_shift_right_projection(self):
        self.run_engine([sam_record('r', 'GAACNGTTG', '2S2M1I2M2S')])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'GAACGTTG')

    def test_deletion_and_reference_skip_preserve_original_sequence(self):
        for operation in ['D', 'N']:
            with self.subTest(operation=operation):
                self.run_engine([sam_record('r', 'GAACTATG', '2S2M1{}2M2S'.format(operation))],
                                {'ref': 'ACGTA'})
                self.assertEqual(fasta_sequences(self.output)['ref'], 'GAACGTATG')

    def test_reverse_flag_seq_is_not_reverse_complemented_again(self):
        self.run_engine([sam_record('r', 'ACGTA', '4M1S', flag=16)])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTA')

    def test_secondary_supplementary_and_unmapped_do_not_vote(self):
        rows = [sam_record('primary', 'ACGTA', '4M1S')]
        rows += [sam_record(str(flag), 'ACGTG', '4M1S', flag=flag) for flag in [4, 256, 2048, 2304]]
        self.run_engine(rows)
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTA')

    def test_one_read_only_extends_its_primary_contig_end(self):
        rows = [sam_record('read', 'ACGTA', '4M1S', reference='first|end'),
                sam_record('read', 'ACGTA', '4M1S', reference='second|end', flag=256)]
        self.run_engine(rows, {'first|end': 'ACGT', 'second|end': 'ACGT'})
        self.assertEqual(fasta_sequences(self.output), {'first|end': 'ACGTA'})
        headers = self.output.read_text().splitlines()[::2]
        self.assertTrue(all(' multi=1 support_reads=1 ' in header for header in headers))
        with self.stats.open() as source:
            stats = {row['reference']: row for row in csv.DictReader(source, delimiter='\t')}
        self.assertEqual(stats['second|end']['primary_reads'], '0')
        self.assertEqual(stats['second|end']['secondary_reads'], '0')
        self.assertEqual(stats['second|end']['overhang_reads'], '0')

    def test_same_query_does_not_vote_twice_for_same_end(self):
        rows = [sam_record('same', 'ACGTA', '4M1S'),
                sam_record('same', 'ACGTG', '4M1S'),
                sam_record('same', 'ACGTG', '4M1S', flag=256),
                sam_record('other', 'ACGTA', '4M1S')]
        self.run_engine(rows)
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTA')
        self.assertIn(' multi=2 support_reads=2 ', self.output.read_text())

    def test_primary_reverse_read_and_non_overhang_counts(self):
        self.run_engine([sam_record('inside', 'ACGT', '4M'),
                         sam_record('reverse', 'ACGTA', '4M1S', flag=16),
                         sam_record('secondary', 'ACGTG', '4M1S', flag=272)])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTA')
        self.assertIn(' multi=1 support_reads=1 ', self.output.read_text())

    def test_same_name_in_separate_libraries_counts_as_distinct_reads(self):
        self.run_engine([sam_record('same', 'ACGTA', '4M1S')],
                        extra_sams=[[sam_record('same', 'ACGTA', '4M1S')]])
        self.assertIn(' multi=2 support_reads=2 ', self.output.read_text())

    def test_multiplicity_saturates_at_binary_edge_limit(self):
        self.run_engine([sam_record(str(i), 'ACGTA', '4M1S') for i in range(65536)])
        self.assertIn(' multi=65535 support_reads=65536 ', self.output.read_text())

    def test_tie_stops_extension_at_that_position(self):
        self.run_engine([sam_record('a', 'ACGTAG', '4M2S'), sam_record('b', 'ACGTAT', '4M2S')])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTA')

    def test_tie_at_boundary_adds_nothing(self):
        self.run_engine([sam_record('a', 'ACGTA', '4M1S'), sam_record('b', 'ACGTG', '4M1S')])
        self.assertEqual(fasta_sequences(self.output), {})
        self.assertEqual(Path(str(self.output) + '.info').read_text(), '0 0\n')

    def test_N_does_not_vote_and_gap_stops_extension(self):
        self.run_engine([sam_record('r', 'GNAACGT', '3S4M')])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'AACGT')

    def test_reference_is_not_polished_from_mismatching_reads(self):
        self.run_engine([sam_record('r', 'TTTTA', '4X1S')])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTA')

    def test_hard_clips_do_not_invent_bases(self):
        self.run_engine([sam_record('r', 'GAACGTTG', '3H2S4M2S4H')])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'GAACGTTG')

    def test_multiple_sam_libraries_pool_votes(self):
        self.run_engine([sam_record('a', 'ACGTA', '4M1S')],
                        extra_sams=[[sam_record('g1', 'ACGTG', '4M1S'), sam_record('g2', 'ACGTG', '4M1S')]])
        self.assertEqual(fasta_sequences(self.output)['ref'], 'ACGTG')

    def test_header_only_sam_emits_no_unchanged_references(self):
        self.run_engine([], {'one': 'ACGT', 'two': 'NNACGT'})
        self.assertEqual(fasta_sequences(self.output), {})
        self.assertEqual(Path(str(self.output) + '.info').read_text(), '0 0\n')

    def test_only_extended_records_and_exact_info_counts(self):
        self.run_engine([sam_record('r', 'ACGTA', '4M1S')], {'ref': 'ACGT', 'unchanged': 'GGGG'})
        self.assertEqual(fasta_sequences(self.output), {'ref': 'ACGTA'})
        self.assertIn(' flag=0 multi=1 ', self.output.read_text())
        self.assertEqual(Path(str(self.output) + '.info').read_text(), '1 5\n')

    def test_malformed_alignment_is_rejected_before_output(self):
        cases = [('4M0', 'ACGT', 1), ('4M', 'ACGTA', 1), ('0S4M', 'ACGT', 1),
                 ('2M1S2M', 'ACGTA', 1), ('2M', 'AC', 4), ('4M', 'ACGT', 0),
                 ('2S4D2S', 'ACGT', 1)]
        for cigar, seq, pos in cases:
            with self.subTest(cigar=cigar, pos=pos):
                result = self.run_engine([sam_record('bad', seq, cigar, position=pos)], check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(self.output.exists())

    def test_unknown_reference_is_rejected(self):
        result = self.run_engine([sam_record('r', 'ACGT', '4M', reference='wrong')], check=False)
        self.assertNotEqual(result.returncode, 0)
