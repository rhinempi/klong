"""Exercise the Minimap2 and end-consensus commands linked into Klong."""

import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest

CORE = os.environ.get('MEGAHIT_TEST_CORE')


@unittest.skipUnless(CORE, 'set MEGAHIT_TEST_CORE to the newly built core')
class Minimap2IntegrationTest(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory(prefix='klong-minimap2-')
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.reference = self.root / 'ends.fa'
        self.query = self.root / 'reads.fa.gz'
        rng = random.Random(103)
        self.sequence = ''.join(rng.choice('ACGT') for _ in range(2000))
        self.reference.write_text('>reference\n' + self.sequence + '\n')

    def write_query(self, text):
        with gzip.open(self.query, 'wt') as output:
            output.write(text)

    def map_reads(self, *options, check=True):
        return subprocess.run([CORE, 'minimap2', '-x', 'sr', '-a', '-Y',
                               '--secondary=no', '--frag=no', '-t', '2', *options,
                               str(self.reference), str(self.query)],
                              capture_output=True, text=True, check=check, timeout=30)

    @staticmethod
    def sam_records(text):
        return [line.split('\t') for line in text.splitlines() if not line.startswith('@')]

    def test_version_and_reference_alignment(self):
        version = subprocess.check_output([CORE, 'minimap2', '--version'], text=True, timeout=10)
        self.assertRegex(version, r'^\d+\.\d+')
        self.write_query('>merged\n' + self.sequence[300:550] + '\n>unmapped\n' + 'N' * 250 + '\n')
        sam = self.map_reads().stdout
        self.assertIn('@SQ\tSN:reference\tLN:2000', sam)
        aligned, unmapped = self.sam_records(sam)
        self.assertEqual(aligned[0], 'merged')
        self.assertEqual(aligned[2:4], ['reference', '301'])
        self.assertEqual(aligned[5], '250M')
        self.assertEqual(unmapped[0], 'unmapped')
        self.assertTrue(int(unmapped[1]) & 4)

    def test_primary_alignment_only_extends_one_of_identical_contig_ends(self):
        sequence, tail = self.sequence[:290], self.sequence[600:640]
        self.reference.write_text(f'>first|end\n{sequence}\n>second|end\n{sequence}\n')
        self.write_query(f'>ambiguous\n{sequence}{tail}\n')
        text = self.map_reads('--sam-outward-only').stdout
        rows = self.sam_records(text)
        self.assertEqual(len(rows), 1)
        self.assertIn(rows[0][2], {'first|end', 'second|end'})
        self.assertFalse(int(rows[0][1]) & (4 | 256 | 2048))
        self.assertIn('S', rows[0][5])
        self.assertEqual(rows[0][9], sequence + tail)
        sam = self.root / 'mapped.sam'
        sam.write_text(text)
        extended = self.root / 'extended.fa'
        subprocess.run([CORE, 'endconsensus', '--independent-reads', str(self.reference),
                        str(extended), str(self.root / 'consensus.tsv'), str(sam)],
                       capture_output=True, check=True, timeout=30)
        header, consensus = extended.read_text().splitlines()
        self.assertEqual(header.split()[0], '>' + rows[0][2])
        self.assertEqual(consensus, sequence + tail)
        self.assertIn(' multi=1 support_reads=1 ', header)

    def test_empty_query_produces_header_only_sam(self):
        self.write_query('')
        result = self.map_reads('--sam-outward-only')
        self.assertIn('@SQ\tSN:reference\tLN:2000', result.stdout)
        self.assertEqual(self.sam_records(result.stdout), [])

    def test_outward_targets_include_only_aligned_references_in_fasta_order(self):
        names = ['z_first|end', 'unused|end', 'a_last|end']
        sequences = [self.sequence[i:i + 290] for i in (0, 400, 800)]
        tail = self.sequence[1400:1450]
        self.reference.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in zip(names, sequences)))
        self.write_query(f'>last\n{sequences[2]}{tail}\n>first\n{sequences[0]}{tail}\n')
        targets = self.root / 'mapped-targets.tsv'
        full = self.map_reads('--sam-outward-only')
        compact = self.map_reads('--sam-outward-only', '--sam-outward-targets', str(targets))
        self.assertEqual(self.sam_records(compact.stdout), self.sam_records(full.stdout))
        self.assertNotIn('@SQ\t', compact.stdout)
        self.assertEqual(targets.read_text(), 'z_first|end\t290\na_last|end\t290\n')

    def test_missing_query_and_reference_are_reported(self):
        missing_query = self.map_reads(check=False)
        self.assertNotEqual(missing_query.returncode, 0)
        self.assertIn(self.query.name, missing_query.stderr)
        self.write_query(f'>read\n{self.sequence[:250]}\n')
        self.reference.unlink()
        missing_reference = self.map_reads(check=False)
        self.assertNotEqual(missing_reference.returncode, 0)
        self.assertIn(self.reference.name, missing_reference.stderr)
