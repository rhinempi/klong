"""Native runtime integration. Python is the test harness, never the workload."""
import bz2
import collections
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import tempfile
import unittest

from test_flash import binary_sequences, fastq

NATIVE = os.environ.get('MEGAHIT_TEST_NATIVE')
ZLIB_ONLY = os.environ.get('MEGAHIT_TEST_NATIVE_ZLIB')


def fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as source:
        lines = source.read().splitlines()
    return dict(zip(lines[::2], lines[1::2]))


@unittest.skipUnless(NATIVE, 'set MEGAHIT_TEST_NATIVE to the native klong executable')
class NativeWorkflowTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.workspace = tempfile.TemporaryDirectory(prefix='native workflow ')
        cls.root = Path(cls.workspace.name)
        cls.binary = cls.root / 'klong'
        shutil.copy2(NATIVE, cls.binary)
        cls.environment = os.environ.copy()
        cls.environment['PATH'] = ''
        cls.environment['PYTHONHOME'] = '/no-python-installed'
        cls.environment['PYTHONPATH'] = '/no-python-installed'
        info = subprocess.check_output([str(cls.binary), '--native-info'], env=cls.environment, text=True)
        cls.bundled_samtools = json.loads(info).get('bundled_samtools', False)
        rng = random.Random(9182)
        cls.genome = ''.join(rng.choice('ACGT') for _ in range(1400))
        complement = str.maketrans('ACGT', 'TGCA')
        cls.left, cls.right, cls.merged = [], [], []
        for i in range(0, len(cls.genome) - 159, 8):
            fragment = cls.genome[i:i + 160]
            cls.left.append(('r{}/1'.format(i), fragment[:100]))
            cls.right.append(('r{}/2'.format(i), fragment[-100:].translate(complement)[::-1]))
            cls.merged.append(fragment)
        cls.first, cls.second = cls.root / 'mate one.fq.gz', cls.root / 'mate two.fq.bz2'
        with gzip.open(cls.first, 'wt') as output:
            output.write(fastq(cls.left))
        with bz2.open(cls.second, 'wt') as output:
            output.write(fastq(cls.right))

    @classmethod
    def tearDownClass(cls):
        cls.workspace.cleanup()

    def invoke(self, arguments, check=True, binary=None, env=None):
        return subprocess.run([str(binary or self.binary)] + list(map(str, arguments)),
                              env=self.environment if env is None else env,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              text=True, check=check, timeout=120)

    def assemble(self, label, extra=(), binary=None, reads=None, keep=True, k_list='21,39,59,79',
                 explicit_merge=True, lighter=False, env=None):
        output = self.root / label
        inputs = reads or ['-1', self.first, '-2', self.second]
        self.invoke(inputs + ['--no-samtools-consensus'] + (['--keep-tmp-files'] if keep else []) +
                    (['--k-list', k_list] if k_list else []) + (['--merge-pairs'] if explicit_merge else []) +
                    (['--lighter'] if lighter else []) + [
                              '--min-contig-len', '80', '-t', '2', '-m', '200000000',
                              '-o', output] + list(extra), binary=binary, env=env)
        return output

    def samtools_environment(self):
        if self.bundled_samtools:
            return self.environment
        if not shutil.which('samtools'):
            self.skipTest('BAM consensus requires samtools when built without the bundled version')
        return dict(self.environment, PATH=os.environ['PATH'])

    def test_paired_minimap2_consensus_can_use_sorted_bam(self):
        output = self.root / 'bam consensus'
        env = self.samtools_environment()
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '1', '--samtools-consensus',
                     '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output], env=env)
        self.assertTrue(json.loads((output / 'options.json').read_text())['samtools_consensus'])
        mapping = output / 'tmp/k51/flank_mapping'
        self.assertTrue((mapping / 'reads.sorted.bam').is_file())
        self.assertEqual(json.loads((mapping / 'consensus.json').read_text())['input_mode'],
                         'reference-sorted-bam')
        if self.bundled_samtools:
            self.assertTrue(self.invoke(['samtools', '--version']).stdout.startswith('samtools '))
            self.invoke(['samtools', 'quickcheck', mapping / 'reads.sorted.bam'])
        resumed = self.invoke(['--continue', '-o', output])
        self.assertIn('Assembly already completed:', resumed.stderr)

    def test_endmap_bam_consensus_reports_missing_samtools(self):
        if self.bundled_samtools:
            self.skipTest('missing samtools applies only to builds without bundled samtools')
        output = self.root / 'missing samtools'
        result = self.invoke(['-1', self.first, '-2', self.second, '--presets', '1',
                              '--endmap-consensus-input', 'bam',
                              '-t', '2', '-m', '200000000', '-o', output], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('BAM consensus requires a working samtools on PATH', result.stderr)
        self.assertIn('--endmap-consensus-input stream', result.stderr)
        self.assertFalse((output / 'tmp/flash').exists())

    def test_default_local_recruitment_consensus_joins_initial_contigs(self):
        output = self.root / 'local recruitment consensus'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2',
                     '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output])
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['extension_consensus_mapper'], 'local-consensus')
        self.assertTrue(options['joined_initial_consensus'])
        self.assertFalse(options['recruit_keep_all'])
        self.assertEqual(options['recruit_max_reads_per_end'], 0)
        self.assertFalse(options['pooled_flanking_consensus'])
        log = (output / 'log').read_text()
        self.assertEqual(re.findall(r'Recruit packed reads to k = (\d+)', log), ['61', '21', '31', '81'])
        self.assertNotIn('Recruit packed reads to pooled contig ends', log)
        self.assertNotIn('"--core","refsort"', log)
        pooled_stage = output / 'tmp/flanking/k81/pooled-flanking-consensus'
        self.assertFalse(pooled_stage.exists())
        stages = (output / 'tmp/extension').glob('k*/extension-consensus/flank_mapping/consensus.json')
        manifests = list(stages) + [output / 'tmp/flanking/k101/flanking-consensus/flank_mapping/consensus.json']
        self.assertEqual(len(manifests), 4)
        for path in manifests:
            manifest = json.loads(path.read_text())
            self.assertEqual(manifest['input_mode'], 'reference-grouped-local-recruitment')
            params = manifest['mapping']['parameters']
            self.assertEqual(params[params.index('--max_reads_per_end') + 1], '0')
            self.assertNotIn('--recruit_keep_all', params)

        intermediate = output / 'intermediate_contigs'
        joined = intermediate / 'k61.consensus.extend.contigs.fa'
        self.assertTrue(joined.is_file())
        self.assertEqual([header.split()[0] for header in fasta(joined)],
                         [header.split()[0] for header in fasta(intermediate / 'k61.contigs.fa')])
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core"' in line]
        initial_local = next(args for args in commands if args[1] == 'local' and str(joined) in args)
        graphs = {int(args[args.index('-k') + 1]): args for args in commands if args[1] == 'seq2sdbg'}
        self.assertLess(commands.index(initial_local), commands.index(graphs[21]))
        self.assertEqual(graphs[21][graphs[21].index('--local_contig') + 1], str(intermediate / 'k61.local.fa'))
        self.assertNotIn('--addi_contig', graphs[21])
        for k in (31, 41, 101):
            self.assertIn('--addi_contig', graphs[k])
        self.assertEqual(list(intermediate.rglob('*.consensus.extend.contigs.fa')), [joined])
        self.assertCountEqual(fasta(intermediate / 'flanking/k81.last-assembly.contigs.fa').values(), [
            seq for source in [intermediate / 'k61.contigs.fa',
                               *(intermediate / f'extension/k{k}.contigs.fa' for k in (21, 31, 41))]
            for seq in fasta(source).values()])

        previous = dict(options)
        previous.pop('joined_initial_consensus')
        (output / 'options.json').write_text(json.dumps(previous))
        migrated = self.invoke(['--continue', '-o', output])
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k61', migrated.stderr)
        self.assertIn('Join initial consensus to k = 61 contigs', migrated.stderr)
        log = (output / 'log').read_text()

        # Older runs used "local" for voting and kept pooled extension off.
        options.pop('pooled_flanking_consensus')
        options['extension_consensus_mapper'] = 'local'
        (output / 'options.json').write_text(json.dumps(options))
        self.assertIn('Assembly already completed:', self.invoke(['--continue', '-o', output]).stderr)
        saved = json.loads((output / 'options.json').read_text())
        self.assertEqual(saved['extension_consensus_mapper'], 'local-consensus')
        result = self.invoke(['--continue', '--pooled-flanking-consensus',
                              '--no-endmap-flanking-consensus', '-o', output])
        self.assertIn('Reuse native checkpoint: extension/assemble-k41', result.stderr)
        self.assertIn('Recruit packed reads to pooled contig ends', result.stderr)
        self.assertNotIn('Recruit packed reads to k = 61', result.stderr)
        self.assertNotIn('Recruit packed reads to k = 81 contig ends', result.stderr)
        self.assertLess(result.stderr.index('Recruit packed reads to pooled contig ends'),
                        result.stderr.index('Build cut-out flanking graph for k = 81'))
        self.assertIn('Assembly already completed:', self.invoke(['--continue', '-o', output]).stderr)

        pool = output / 'intermediate_contigs/flanking/k81.last-assembly.contigs.fa'
        expected_ends = {}
        for header, sequence in fasta(pool).items():
            name = header.split()[0]
            if len(sequence) < 580:
                expected_ends[name] = sequence
            else:
                expected_ends[name + '|start'] = sequence[:290]
                expected_ends[name + '|end'] = sequence[-290:]
        self.assertEqual({header.split()[0]: seq for header, seq in
                          fasta(pooled_stage / 'pooled.contig_ends.fa').items()}, expected_ends)
        self.assertTrue(any(name.startswith('>prior_1|') for name in expected_ends))
        pooled_log = (output / 'log').read_text()[len(log):]
        graph_commands = [json.loads(line[line.index('["--core"'):]) for line in pooled_log.splitlines()
                          if '["--core","seq2sdbg"' in line]
        graph = next(args for args in graph_commands if args[args.index('-k') + 1] == '81')
        self.assertEqual(graph[graph.index('--contig') + 1], str(pool))
        self.assertEqual(graph[graph.index('--addi_contig') + 1], str(pooled_stage / 'extensions.fa'))
        resumed = self.invoke(['--continue', '--no-pooled-flanking-consensus',
                               '--endmap-flanking-consensus', '-o', output])
        self.assertIn('Reuse native checkpoint: extension/assemble-k41', resumed.stderr)
        self.assertNotIn('Recruit packed reads to pooled contig ends', resumed.stderr)
        self.assertIn('Build cut-out flanking graph for k = 81', resumed.stderr)
        self.assertIn('Recruit packed reads to k = 81 contig ends', resumed.stderr)
        self.assertFalse(json.loads((output / 'options.json').read_text())['pooled_flanking_consensus'])

        switched = self.invoke(['--continue', '--extension-consensus-mapper', 'local', '-o', output])
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k61', switched.stderr)
        self.assertIn('Recruit packed reads to k = 61 contig ends for local k-mer walks', switched.stderr)
        self.assertTrue((output / 'intermediate_contigs/k61.kwalk.extend.contigs.fa').is_file())

    def test_walk_and_local_assembly_use_separate_graph_inputs(self):
        output = self.root / 'local end walks'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2',
                     '--extension-consensus-mapper', 'local',
                     '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output])
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['extension_consensus_mapper'], 'local')
        self.assertEqual(options['local_end_walk_version'], 'local-end-walk-v5')
        self.assertFalse(options['pooled_flanking_consensus'])
        self.assertFalse(options['recruit_keep_all'])
        self.assertEqual(options['recruit_max_reads_per_end'], 0)
        log = (output / 'log').read_text()
        self.assertEqual(re.findall(r'Recruit packed reads to k = (\d+)', log), ['61', '61', '21', '31', '81'])
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core"' in line]
        self.assertFalse(any(args[1] in ('endconsensus', 'refsort') for args in commands))
        intermediate = output / 'intermediate_contigs'
        extension = intermediate / 'extension'
        flanking = intermediate / 'flanking'
        graphs = {int(args[args.index('-k') + 1]): args for args in commands if args[1] == 'seq2sdbg'}
        self.assertEqual(list(graphs), [61, 21, 31, 41, 81, 101, 121, 141])
        pool = flanking / 'k81.last-assembly.contigs.fa'
        graph_inputs = {
            21: extension / 'k21.kwalk.extend.contigs.fa',
            31: extension / 'k31.kwalk.extend.contigs.fa',
            41: extension / 'k41.kwalk.extend.contigs.fa',
            81: pool,
            101: flanking / 'k101.kwalk.extend.contigs.fa',
            121: flanking / 'k101.contigs.fa',
            141: flanking / 'k121.contigs.fa',
        }
        local_inputs = {
            21: intermediate / 'k61.local.fa',
            31: extension / 'k21.local.fa',
            41: extension / 'k31.local.fa',
            101: flanking / 'k81.local.fa',
            121: flanking / 'k101.local.fa',
            141: flanking / 'k121.local.fa',
        }
        for k, input_fasta in graph_inputs.items():
            graph = graphs[k]
            self.assertEqual(graph[graph.index('--contig') + 1], str(input_fasta))
            if k in local_inputs:
                self.assertEqual(graph[graph.index('--local_contig') + 1], str(local_inputs[k]))
            else:
                self.assertNotIn('--local_contig', graph)
        self.assertEqual(graphs[81][graphs[81].index('--kmer_from') + 1], '41')
        self.assertCountEqual(fasta(pool).values(), [
            seq for source in (intermediate / 'k61.kwalk.extend.contigs.fa',
                               extension / 'k21.contigs.fa', extension / 'k31.contigs.fa',
                               extension / 'k41.contigs.fa')
            for seq in fasta(source).values()])

        local = [args for args in commands if args[1] == 'local' and '--recruit_walk' not in args]
        self.assertEqual([args[args.index('-c') + 1] for args in local], list(map(str, [
            intermediate / 'k61.kwalk.extend.contigs.fa',
            extension / 'k21.contigs.fa', extension / 'k31.contigs.fa', extension / 'k41.contigs.fa',
            flanking / 'k81.contigs.fa', flanking / 'k101.contigs.fa', flanking / 'k121.contigs.fa',
            flanking / 'k141.contigs.fa',
        ])))
        for assembly, before, after in zip(local, graphs, list(graphs)[1:]):
            self.assertLess(commands.index(graphs[before]), commands.index(assembly))
            self.assertLess(commands.index(assembly), commands.index(graphs[after]))
        for assembly in local[:4]:
            self.assertIn('--extend_ends', assembly)
        self.assertEqual(local[3][local[3].index('--kmax') + 1], '41')
        self.assertTrue((extension / 'k41.local.fa').is_file())
        self.assertTrue((flanking / 'k141.local.fa').is_file())
        self.assertFalse(list(intermediate.rglob('*.local.extend.contigs.fa')))
        self.assertFalse((flanking / 'k141.sdbg.local.fa').exists())
        original = fasta(intermediate / 'k61.contigs.fa')
        walked = fasta(intermediate / 'k61.kwalk.extend.contigs.fa')
        self.assertEqual(len(original), len(walked))
        self.assertTrue(all(a in b for a, b in zip(original.values(), walked.values())))
        result = self.invoke(['--continue', '--pooled-flanking-consensus', '-o', output])
        self.assertIn('Reuse native checkpoint: extension/assemble-k41', result.stderr)
        self.assertIn('Recruit packed reads to pooled contig ends for local k-mer walks', result.stderr)
        self.assertTrue((flanking / 'k81.pooled.kwalk.extend.contigs.fa').is_file())

        options_path = output / 'options.json'
        earlier = json.loads(options_path.read_text())
        earlier['local_end_walk_version'] = 'local-end-walk-v4'
        options_path.write_text(json.dumps(earlier))
        upgraded = self.invoke(['--continue', '-o', output])
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k61', upgraded.stderr)
        self.assertIn('Local assembly for extension k = 21 from k = 61', upgraded.stderr)
        self.assertIn('Build extension SdBG from contigs for k = 41', upgraded.stderr)

    def test_recruited_walks_shift_k_and_require_two_distinct_reads(self):
        rng = random.Random(72)
        def dna(n):
            return ''.join(rng.choices('ACGT', k=n))
        def rc(seq):
            return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        references = {name: dna(150) for name in ('down|end', 'fork|end', 'left|start', 'single|end', 'ambiguous|end')}
        repeated = dna(23)
        fork_tail = dna(10) + 'AAAA' + repeated + 'A' + dna(6) + 'CCCC' + repeated + 'C' + dna(15)
        down_tail, left_tail = dna(32), dna(30)
        reads = []
        for name, anchor in references.items():
            if name == 'down|end':
                shared = anchor[-100:]
                shared = shared[:-21] + ('A' if shared[-21] != 'A' else 'C') + shared[-20:]
                reads.extend([shared + down_tail, rc(shared + down_tail)])
            elif name == 'fork|end':
                reads.extend([anchor[-100:] + fork_tail, rc(anchor[-100:] + fork_tail)])
            elif name == 'left|start':
                reads.extend([left_tail + anchor[:100], rc(left_tail + anchor[:100])])
            elif name == 'single|end':
                reads.append(anchor[-100:] + dna(40))
            else:
                reads.extend([anchor[-100:] + 'A' + dna(30)] * 2)
                reads.extend([anchor[-104:] + 'C' + dna(30)] * 2)
        reference = self.root / 'walk anchors.fa'
        reference.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in references.items()))
        query = self.root / 'walk-reads.fa'
        query.write_text(''.join(f'>read{i}\n{seq}\n' for i, seq in enumerate(reads)))
        library = self.root / 'walk.lib'
        library.write_text(f'{query.name}\nse {query.name}\n')
        subprocess.run([str(self.binary), '--core', 'buildlib', str(library), str(library), '2'],
                       cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
        output = self.root / 'walks.tsv'
        args = ['--core', 'local', '--recruit_walk', '-c', reference, '-l', library, '-o', output]
        expected = {
            'down|end': ['', down_tail],
            'fork|end': ['', fork_tail],
            'left|start': [left_tail, ''],
        }
        for threads in (1, 4):
            self.invoke(args + ['-t', threads])
            actual = {name: ends for name, *ends in
                      (row.split('\t') for row in output.read_text().splitlines())}
            self.assertEqual(actual, expected)
        self.invoke(args + ['-t', 2, '--max_reads_per_end', 1])
        self.assertEqual(output.read_text(), '')

    def test_endmap_streams_consensus_for_extension_and_low_k_flanking(self):
        output = self.root / 'extension consensus'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2',
                     '--endmap-consensus-input', 'stream', '--pooled-flanking-consensus',
                     '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output])
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['local_extension'] and options['extension_consensus'])
        self.assertEqual(options['extension_consensus_mapper'], 'endmap')
        self.assertTrue(options['endmap_flanking_consensus'])
        self.assertEqual(options['endmap_consensus_input'], 'stream')
        log = (output / 'log').read_text()
        self.assertEqual(re.findall(r'Map assembly reads to k = (\d+)', log), ['61', '21', '31', '81'])
        self.assertIn('Map assembly reads to pooled contig ends', log)
        self.assertEqual(log.count('End mapper index:'), 5)
        self.assertEqual(log.count('"--core","refsort"'), 5)
        self.assertNotIn('["--core","minimap2"', log)
        self.assertEqual(re.findall(r'Local assembly for extension k = (\d+)', log), ['21', '31', '41'])
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if '["--core","seq2sdbg"' in line]
        with_consensus = [args for args in commands if '--addi_contig' in args]
        self.assertEqual([args[args.index('-k') + 1] for args in with_consensus], ['21', '31', '41', '81', '101'])
        for k, args in zip((21, 31, 41), with_consensus):
            stage = output / f'tmp/extension/k{k}/extension-consensus'
            self.assertEqual(args[args.index('--addi_contig') + 1], str(stage / 'extensions.fa'))
            self.assertIn('--local_contig', args)
            manifest = json.loads((stage / 'flank_mapping/consensus.json').read_text())
            self.assertEqual(manifest['input_mode'], 'reference-grouped-stream')
            self.assertEqual(manifest['mapping']['version'], 'endmap-v2')
            self.assertFalse(list((stage / 'flank_mapping').glob('reads.*')))
        k81 = next(args for args in commands if args[args.index('-k') + 1] == '81')
        pool = output / 'intermediate_contigs/flanking/k81.last-assembly.contigs.fa'
        self.assertEqual(k81[k81.index('--contig') + 1], str(pool))
        self.assertEqual(k81[k81.index('--addi_contig') + 1],
                         str(output / 'tmp/flanking/k81/pooled-flanking-consensus/extensions.fa'))
        self.assertNotIn('--local_contig', k81)
        contigs = output / 'intermediate_contigs'
        expected_pool = list(fasta(contigs / 'k61.contigs.fa').values())
        for k in (21, 31, 41):
            expected_pool.extend(fasta(contigs / f'extension/k{k}.contigs.fa').values())
        self.assertCountEqual(fasta(pool).values(), expected_pool)
        k101 = with_consensus[-1]
        flanking_stage = output / 'tmp/flanking/k101/flanking-consensus'
        self.assertEqual(k101[k101.index('--addi_contig') + 1], str(flanking_stage / 'extensions.fa'))
        self.assertIn('--local_contig', k101)
        self.assertFalse(list((flanking_stage / 'flank_mapping').glob('reads.*')))
        self.assertEqual(re.findall(r'Local assembly for flanking k = (\d+)', log), ['101', '121', '141'])
        checkpoint_path = output / 'checkpoints.native.json'
        checkpoints = json.loads(checkpoint_path.read_text())
        pooled = 'flanking/cut-out-graph-k41-to-k81'
        pooled_consensus = pooled + '-with-pooled-consensus'
        options_path = output / 'options.json'
        for suffix, has_marker in (('-with-initial-endmap-consensus', True), ('-with-endmap-consensus', False)):
            with self.subTest(previous_pool=suffix):
                previous_pool = pooled + suffix + '-without-consensus'
                checkpoints[previous_pool] = checkpoints.pop(pooled_consensus)
                checkpoint_path.write_text(json.dumps(checkpoints))
                if has_marker:
                    options = json.loads(options_path.read_text())
                    options['initial_endmap_flanking_input'] = True
                    options_path.write_text(json.dumps(options))
                migrated_pool = self.invoke(['--continue', '-o', output])
                self.assertIn('Reuse native checkpoint: extension/assemble-k41', migrated_pool.stderr)
                self.assertIn('Build cut-out flanking graph for k = 81', migrated_pool.stderr)
                self.assertNotIn('Map assembly reads to k = 61', migrated_pool.stderr)
                checkpoints = json.loads(checkpoint_path.read_text())
                self.assertNotIn(previous_pool, checkpoints)
                self.assertIn(pooled_consensus, checkpoints)
                self.assertNotIn('initial_endmap_flanking_input', json.loads(options_path.read_text()))
        self.assertIn('Assembly already completed:', self.invoke(['--continue', '-o', output]).stderr)
        options = json.loads(options_path.read_text())
        self.assertEqual(options.pop('extension_endmap_version'), 'endmap-v2')
        options_path.write_text(json.dumps(options))
        migrated = self.invoke(['--continue', '-o', output])
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k61', migrated.stderr)
        self.assertEqual(migrated.stderr.count('End mapper index:'), 5)
        if self.bundled_samtools or shutil.which('samtools'):
            minimap = self.invoke(['--continue', '--extension-consensus-mapper', 'minimap2', '-o', output],
                                  env=self.samtools_environment())
            self.assertEqual(re.findall(r'Map assembly reads to k = (\d+)', minimap.stderr), ['61', '21', '31'])
            self.assertNotIn('End mapper index:', minimap.stderr)
        resumed = self.invoke(['--continue', '--no-extension-consensus', '-o', output])
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k61', resumed.stderr)
        self.assertIn('Build cut-out extension graph for k = 21', resumed.stderr)
        self.assertNotIn('Map assembly reads to', resumed.stderr)

    def test_endmap_flanking_consensus_maps_low_k_sources_after_pooling(self):
        output = self.root / 'Endmap flanking consensus'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2', '--flanking-k-list', '81,91,101,121',
                     '--extension-consensus-mapper', 'endmap',
                     '--no-endmap-flanking-consensus', '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output])
        log_path = output / 'log'
        previous_log = log_path.read_text()
        self.assertNotIn('Map assembly reads to pooled contig ends', previous_log)
        result = self.invoke(['--continue', '--endmap-flanking-consensus', '-o', output])
        self.assertIn('Reuse native checkpoint: extension/assemble-k41', result.stderr)
        self.assertNotIn('Map assembly reads to pooled contig ends', result.stderr)
        self.assertEqual(re.findall(r'Map assembly reads to k = (\d+)', result.stderr), ['81', '91'])
        self.assertEqual(re.findall(r'Local assembly for flanking k = (\d+)', result.stderr), ['91', '101', '121'])
        log = log_path.read_text()[len(previous_log):]
        graphs = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                  if '["--core","seq2sdbg"' in line]
        self.assertEqual([args[args.index('-k') + 1] for args in graphs], ['81', '91', '101', '121'])
        consensus = [args[args.index('--addi_contig') + 1] for args in graphs if '--addi_contig' in args]
        self.assertEqual(consensus, [str(output / path) for path in (
            'tmp/flanking/k91/flanking-consensus/extensions.fa',
            'tmp/flanking/k101/flanking-consensus/extensions.fa',
        )])
        for path in consensus:
            mapping = Path(path).parent / 'flank_mapping'
            manifest = json.loads((mapping / 'consensus.json').read_text())
            self.assertEqual(manifest['input_mode'], 'reference-grouped-stream')
        self.assertNotIn('--addi_contig', graphs[0])
        self.assertNotIn('--addi_contig', graphs[-1])

    def test_endmap_bam_feeds_refsort_and_reuses_alignments(self):
        env = self.samtools_environment()
        output = self.root / 'Endmap BAM checkpoint'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2', '--extension-k-list', '21',
                     '--extension-consensus-mapper', 'endmap',
                     '--flanking-k-list', '81,101', '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output])
        stage = output / 'tmp/extension/k21/extension-consensus'
        mapping = stage / 'flank_mapping'
        expected_consensus = (stage / 'extensions.fa').read_bytes()
        expected_stats = (mapping / 'consensus.tsv').read_bytes()
        switched = self.invoke(['--continue', '--endmap-consensus-input', 'bam', '-o', output], env=env)
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k61', switched.stderr)
        self.assertIn('Compress filtered alignments to BAM', switched.stderr)
        self.assertIn('refsort:', switched.stderr)
        self.assertTrue((mapping / 'reads.bam').is_file())
        self.assertFalse((mapping / 'reads.sorted.bam').exists())
        manifest = json.loads((mapping / 'consensus.json').read_text())
        self.assertEqual(manifest['input_mode'], 'reference-grouped-bam')
        self.assertEqual((stage / 'extensions.fa').read_bytes(), expected_consensus)
        self.assertEqual((mapping / 'consensus.tsv').read_bytes(), expected_stats)

        # Older Endmap runs recorded only the common SAMtools option.
        options_path = output / 'options.json'
        options = json.loads(options_path.read_text())
        self.assertEqual(options.pop('endmap_consensus_input'), 'bam')
        options_path.write_text(json.dumps(options))
        (stage / 'extensions.fa').unlink()
        (output / 'done').unlink()
        resumed = self.invoke(['--continue', '-o', output], env=env)
        self.assertIn('Reuse contig-end mappings for k = 61', resumed.stderr)
        self.assertEqual((stage / 'extensions.fa').read_bytes(), expected_consensus)
        self.assertEqual(json.loads(options_path.read_text())['endmap_consensus_input'], 'bam')

    def test_strict_endmap_matches_exhaustive_ungapped_overlaps(self):
        rng = random.Random(37)
        complement = str.maketrans('ACGTN', 'TGCAN')
        references = {
            name: ''.join(rng.choices('ACGT', k=length))
            for name, length in [('left|start', 145), ('right|end', 145), ('short', 24), ('two_sided', 130)]
        }
        references['duplicate'] = references['short']
        reads = []
        for name, seq in references.items():
            if name == 'duplicate':
                continue
            for length in (19, 20, 39, 40, 78, 79, 117, 118, 130):
                if length > len(seq):
                    continue
                for right in (False, True):
                    overlap = seq[-length:] if right else seq[:length]
                    clip = ''.join(rng.choices('ACGT', k=11))
                    for edits in ((), (0,), (length - 1,), (0, 19), (0, 19, 60), (0, 1, 2, 3)):
                        if any(pos >= length for pos in edits):
                            continue
                        edited = list(overlap)
                        for pos in edits:
                            pos = length - 1 - pos if right else pos
                            edited[pos] = rng.choice('ACGT'.replace(edited[pos], ''))
                        sequence = ''.join(edited)
                        query = sequence + clip if right else clip + sequence
                        reads.extend([query, query.translate(complement)[::-1]])
        reads.extend([references['left|start'][15:65], 'N' * 70, 'A' * 50])
        read_path, ref_path = self.root / 'endmap.fq.gz', self.root / 'endmap.fa'
        ref_path.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in references.items()))
        with gzip.open(read_path, 'wt') as destination:
            destination.write(fastq([(f'q{i}', seq) for i, seq in enumerate(reads)]))
        expected = {}
        for i, original in enumerate(reads):
            candidates = []
            for strand, query in [(0, original), (16, original.translate(complement)[::-1])]:
                for name, ref in references.items():
                    for offset in range(20 - len(query), len(ref) - 19):
                        if not ((offset < 0 and not name.endswith('|end')) or
                                (offset + len(query) > len(ref) and not name.endswith('|start'))):
                            continue
                        r, q = max(0, offset), max(0, -offset)
                        length = min(len(ref) - r, len(query) - q)
                        overlap = query[q:q + length]
                        mismatch = sum(a != b for a, b in zip(overlap, ref[r:r + length]))
                        limit = sum(length >= threshold for threshold in (40, 79, 118))
                        if 'N' in overlap or mismatch > limit:
                            continue
                        right = len(query) - q - length
                        cigar = (f'{q}S' if q else '') + f'{length}M' + (f'{right}S' if right else '')
                        candidates.append(((-length, mismatch), (strand, name, r + 1, cigar, query, mismatch)))
            candidates.sort()
            if candidates and (len(candidates) == 1 or candidates[0][0] != candidates[1][0]):
                expected[f'q{i}'] = candidates[0][1]
        self.assertEqual({hit[-1] for hit in expected.values()}, {0, 1, 2, 3})
        serial = self.invoke(['endmap', '-t', '1', ref_path, read_path]).stdout
        parallel = self.invoke(['endmap', '-t', '4', ref_path, read_path]).stdout
        self.assertEqual(serial, parallel)
        actual = {}
        for line in serial.splitlines():
            if line.startswith('@'):
                continue
            read, flag, ref, pos, _, cigar, _, _, _, sequence, quality, nm = line.split('\t')
            self.assertEqual(len(sequence), len(quality))
            self.assertNotIn(read, actual)
            self.assertTrue(nm.startswith('NM:i:'))
            actual[read] = (int(flag), ref, int(pos), cigar, sequence, int(nm[5:]))
        self.assertEqual(actual, expected)

    def test_local_extension_without_consensus_builds_and_assembles_sdbg(self):
        output = self.root / 'local extension schedule'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2', '--no-extension-consensus',
                     '--keep-tmp-files', '-t', '2', '-m', '200000000', '-o', output])
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['local_extension'])
        self.assertTrue(options['extension_sdbg'])
        log = (output / 'log').read_text()
        self.assertNotIn('Map assembly reads to', log)
        self.assertEqual(re.findall(r'Assemble contigs from SdBG for k = (\d+)', log),
                         ['61', '21', '31', '41', '81', '101', '121', '141'])
        self.assertEqual(re.findall(r'Local assembly for extension k = (\d+)', log), ['21', '31', '41'])
        self.assertEqual(re.findall(r'Local assembly for flanking k = (\d+)', log), ['101', '121', '141'])
        extension = output / 'intermediate_contigs/extension'
        for k, source in ((21, output / 'intermediate_contigs/k61'), (31, extension / 'k21'),
                          (41, extension / 'k31')):
            local = str(source) + '.local.fa'
            self.assertTrue(Path(local).exists())
            command = next(json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                           if '["--core","seq2sdbg"' in line and f'/extension/k{k}/' in line)
            self.assertEqual(command[command.index('--local_contig') + 1], local)
            self.assertEqual(command[command.index('--contig') + 1], str(source) + '.end-contigs.fa')
            self.assertLess(log.index(f'Local assembly for extension k = {k}'),
                            log.index(f'Assemble contigs from SdBG for k = {k}'))
        pooled = fasta(output / 'intermediate_contigs/flanking/k81.last-assembly.contigs.fa')
        initial = fasta(output / 'intermediate_contigs/k61.contigs.fa')
        self.assertTrue(initial)
        expected_pool = list(initial.values())
        for k in (21, 31, 41):
            expected_pool.extend(fasta(extension / f'k{k}.contigs.fa').values())
        self.assertCountEqual(pooled.values(), expected_pool)
        final = output / 'final.contigs.fa'
        original = final.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        resumed = self.invoke(['--continue', '-o', output])
        self.assertIn('Reuse native checkpoint: extension/extend-contig-ends-k61-to-k21', resumed.stderr)
        self.assertIn('Reuse native checkpoint: extension/cut-out-local-extension-graph-k61-to-k21', resumed.stderr)
        self.assertEqual(final.read_bytes(), original)

    def test_native_scaffolding_links(self):
        rng = random.Random(4201)

        def dna(n):
            return ''.join(rng.choices('ACGT', k=n))

        def rc(s):
            return s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]

        def write(path, seqs):
            path.write_text(''.join(f'>{i}\n{s}\n' for i, s in enumerate(seqs)))

        # One path with a positive splint gap, a reverse-oriented internal
        # contig, and an exact overlap. Also test a span-only positive gap.
        a, b, c, d, e = (dna(350) for _ in range(5))
        gap, span = dna(22), dna(90)
        c = b[-55:] + c
        singles, mates = [], []

        def splints(left, right, fill=''):
            for i in range(4):
                s = left[-85-i:] + fill + right[:88-i]
                singles.append(rc(s) if i % 2 else s)

        splints(a, b, gap)
        splints(b, c[55:])
        for i in range(4):
            pair = [d[-80-i:] + span[:65], rc(span[-65:] + e[:80+i])]
            mates.extend(pair[::-1] if i % 2 else pair)

        # No supported choice at a fork, no sequence across a mate gap,
        # no repeated start acting as independent support, no cycle.
        f, g, h, j, l, m, n, x, y = (dna(350) for _ in range(9))
        splints(f, g)
        splints(f, h)
        singles.extend([j[-80:] + l[:80]] * 10)
        splints(m, n)
        splints(n, m)
        for i in range(4):
            mates.extend([x[-100-i:], rc(y[:104-i])])
        # Traverse the first path in reverse and reject a plausible
        # repeat link with a large multiplicity difference.
        low, high = dna(350), dna(350)
        splints(low, high)
        contigs = [c, rc(b), a, d, e, f, g, h, j, l, m, n, x, y, low, high]
        source = self.root / 'scaffold-contigs.fa'
        source.write_text(''.join(f'>{i} multi={40 if s == high else 10}\n{s}\n'
                                  for i, s in enumerate(contigs)))
        write(self.root / 'splints.fa', singles)
        write(self.root / 'spans.fa', mates)
        lib = self.root / 'scaffold.lib'
        lib.write_text('single\nse splints.fa\npaired\ninterleaved spans.fa\n')
        subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                       cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
        out = self.root / 'scaffold-result.fa'
        expected = [rc(a + gap + b + c[55:]), d + span + e] + contigs[5:]
        for threads in (1, 4):
            result = self.invoke(['--native-scaffold', lib, out, 0, threads, '[31]', source])
            self.assertIn('2 splint joins, 1 span joins', result.stderr)
            self.assertCountEqual(fasta(out).values(), expected)
            if threads == 1:
                first_output = out.read_bytes()
            else:
                self.assertEqual(out.read_bytes(), first_output)
        # A partial packed file must not replace the previous FASTA.
        old = out.read_bytes()
        packed = self.root / 'scaffold.lib.bin'
        packed.write_bytes(packed.read_bytes()[:-4])
        bad = self.invoke(['--native-scaffold', lib, out, 0, 2, '[31]', source], check=False)
        self.assertNotEqual(bad.returncode, 0)
        self.assertEqual(out.read_bytes(), old)

    def test_scaffold_local_bridge_support(self):
        def rc(seq):
            return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        a, b = self.genome[:350], self.genome[350:700]
        earlier, gap = self.genome[700:1050], self.genome[1050:1140]
        src = self.root / 'parents.fa'
        src.write_text(f'>a\n{a}\n>b\n{b}\n')
        previous = self.root / 'earlier.fa'
        previous.write_text(f'>previous\n{earlier}\n')
        local = self.root / 'parents.local.fa'
        out = self.root / 'bridges.fa'
        lib = self.root / 'pairs.lib'
        lib.write_text('paired\ninterleaved pairs.fa\n')
        def pairs(count, overhang=''):
            reads = []
            for i in range(count):
                reads.extend([a[-100-i:] + overhang, rc(b[:102+i])])
            (self.root / 'pairs.fa').write_text(''.join(f'>r{i}\n{s}\n' for i,s in enumerate(reads)))
            subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                           cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
        def run(expected, threads=2):
            result = self.invoke(['--native-scaffold', lib, out, 0, threads, '[31]', '--mhm2-depth',
                                  '--local-bridges', local, previous, src])
            self.assertCountEqual(fasta(out).values(), [earlier] + expected)
            return result
        span = a[-100:] + gap + b[:70]
        # Three duplicate assembly records cannot give two pairs a third vote.
        local.write_text(''.join(f'>lc_0_strand_1_id_{i}\n{span}\n' for i in range(3)))
        pairs(2)
        run([a, b])
        pairs(4)
        self.invoke(['--native-scaffold', lib, out, 0, 2, '[31]', '--mhm2-depth', previous, src])
        self.assertCountEqual(fasta(out).values(), [earlier, a, b])
        for threads in (1, 4):
            result = run([a + gap + b], threads)
            self.assertIn('1 accepted joins, 90 gap bases filled', result.stderr)
        # Partial tails from opposite ends must overlap each other unambiguously.
        local.write_text(f'>lc_0_strand_1_id_0\n{a[-100:] + gap[:65]}\n'
                         f'>lc_1_strand_0_id_0\n{gap[-65:] + b[:100]}\n')
        run([a + gap + b])
        local.write_text(f'>lc_0_strand_1_id_0\n{a[-100:] + gap[:65]}\n')
        run([a, b])
        local.write_text(f'>lc_0_strand_1_id_0\n{span}\n>lc_0_strand_1_id_1\n{a[-100:] + rc(gap)}\n')
        run([a, b])
        local.write_text(f'>lc_0_strand_1_id_0\n{span}\n')
        pairs(4, rc(gap[:1]))
        run([a, b])
        self.assertEqual(src.read_text(), f'>a\n{a}\n>b\n{b}\n')
        # A rescued span from a to b must not block a direct splint from
        # a to an earlier contig, even when both links have equal support.
        (self.root / 'direct.fa').write_text(''.join(
            f'>s{i}\n{a[-85-i:] + earlier[:80+i]}\n' for i in range(4)))
        lib.write_text('paired\ninterleaved pairs.fa\nsingle\nse direct.fa\n')
        pairs(4)
        result = self.invoke(['--native-scaffold', lib, out, 0, 2, '[31]', '--mhm2-depth',
                              '--local-bridges', local, previous, src])
        self.assertIn('1 resolved spans, 0 accepted joins', result.stderr)
        self.assertCountEqual(fasta(out).values(), [rc(a + earlier), b])

    def test_scaffold_bridge_follows_reversed_end(self):
        def rc(seq):
            return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        a, b, c = self.genome[:350], self.genome[350:700], self.genome[700:1050]
        gap = self.genome[1100:1190]
        src = self.root / 'parents.fa'
        src.write_text(f'>b\n{rc(b)}\n>a\n{a}\n>c\n{c}\n')
        local = self.root / 'parents.local.fa'
        local.write_text(f'>lc_0_strand_0_id_0\n{b[-90:] + gap + c[:70]}\n')
        (self.root / 'splints.fa').write_text(''.join(
            f'>s{i}\n{a[-110-i:] + b[:110+i]}\n' for i in range(4)))
        (self.root / 'pairs.fa').write_text(''.join(
            f'>l{i}\n{b[-80-i:]}\n>r{i}\n{rc(c[:80+i])}\n' for i in range(4)))
        lib = self.root / 'rounds.lib'
        lib.write_text('single\nse splints.fa\npaired\ninterleaved pairs.fa\n')
        subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                       cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
        out = self.root / 'bridges.fa'
        result = self.invoke(['--native-scaffold', lib, out, 0, 2, '[95,31]', '--mhm2-depth',
                              '--local-bridges', local, src])
        self.assertIn('Local bridges k=95: 0 resolved spans', result.stderr)
        self.assertIn('Local bridges k=31: 1 resolved spans, 1 accepted joins', result.stderr)
        self.assertEqual(list(fasta(out).values()), [a + b + gap + c])

    def test_scaffold_local_overlap_only(self):
        def rc(seq):
            return seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        a, b = self.genome[200:550], self.genome[600:1000]
        left, right = self.genome[174:200], self.genome[550:598]
        src = self.root / 'parents.contigs.fa'
        local = self.root / 'parents.local.fa'
        out = self.root / 'parents.extended.contigs.fa'
        # Ordinals refer to local mapper order, after the loop and size filters.
        src.write_text(f'>short flag=0 len=100\n{a[:100]}\n>loop flag=2 len=350\n{a}\n'
                       f'>a flag=1 multi=42 len=350\n{a}\n>b flag=0 multi=5 len=400\n{b}\n')
        original = src.read_bytes()
        fragments = [(0, 0, rc(left + a[:120])), (0, 1, a[-100:] + right),
                     (0, 1, rc(a[-175:] + right[:7])), (0, 1, a[-155:]),
                     (1, 0, 'AAA' + b[:80]), (1, 0, 'TTT' + b[:80]),
                     (1, 1, a[-120:] + right)]
        local.write_text(''.join(f'>lc_{i}_strand_{side}_id_{j} flag=0 multi=1\n{seq}\n'
                                 for j, (i, side, seq) in enumerate(fragments)))
        args = ['--native-extend-local', src, local, out]
        result = self.invoke(args)
        self.assertIn('1 conflicting ends skipped', result.stderr)
        self.assertEqual(list(fasta(out).values()), [a[:100], a, left + a + right, b])
        self.assertIn('>a flag=1 multi=42 len=424', fasta(out))
        self.assertEqual(src.read_bytes(), original)
        self.assertEqual(Path(str(out)+'.info').read_text().split(), ['4', '1274'])
        before = out.read_bytes()
        repeat = b[-44:] + a + b[-44:]
        repeated = self.root / 'repeat.contigs.fa'
        repeated.write_text(f'>repeat flag=0 len={len(repeat)}\n{repeat}\n')
        local.write_text(f'>lc_0_strand_1_id_0 flag=0 multi=1\n{b[-44:]+right}\n')
        repeat_out = self.root / 'repeat.out.fa'
        self.invoke(['--native-extend-local', repeated, local, repeat_out])
        self.assertEqual(list(fasta(repeat_out).values()), [repeat])
        local.write_text(f'>lc_10_strand_1_id_0 flag=0 multi=1\n{a}\n')
        self.assertNotEqual(self.invoke(args, check=False).returncode, 0)
        self.assertEqual(out.read_bytes(), before)

    def test_scaffold_alignment_depth(self):
        # Deliberately misleading FASTA multiplicities. Only the aligned
        # reads should decide the depth of these two unique end sequences.
        a, b = self.genome[:350], self.genome[350:700]
        c, d = self.genome[700:1050], self.genome[1050:]
        src = self.root / 'depth.contigs.fa'
        src.write_text(f'>a multi=1\n{a}\n>b multi=40\n{b}\n>c multi=1\n{c}\n>d multi=1\n{d}\n')
        reads = [x[-80-i:]+y[:80+i] for x, y in [(a, b), (c, d)] for i in range(4)]
        reads += [c[100:250]] * 48
        (self.root/'depth.fa').write_text(''.join(f'>r{i}\n{s}\n' for i,s in enumerate(reads)))
        lib = self.root/'depth.lib'
        lib.write_text('depth\nse depth.fa\n')
        subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                       cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
        out = self.root/'depth.scaffolds.fa'
        args = ['--native-scaffold', lib, out, 0]
        self.invoke(args + [2, '[31]', src])
        self.assertCountEqual(fasta(out).values(), [a, b, c+d])
        for threads in (1, 4):
            result = self.invoke(args + [threads, '[31]', '--mhm2-depth', src])
            self.assertIn(f'{sum(map(len, reads))} aligned bases', result.stderr)
            self.assertCountEqual(fasta(out).values(), [a+b, c, d])

    def test_scaffold_depth_repeat_needs_far_flank(self):
        # The long middle contig has anomalously high depth. A walk can
        # cross it only when the far flank matches the starting depth.
        a, b, c = self.genome[:400], self.genome[400:850], self.genome[850:1200]
        src = self.root / 'bridge.contigs.fa'
        src.write_text(f'>a\n{a}\n>b\n{b}\n>c\n{c}\n')
        lib = self.root / 'bridge.lib'
        lib.write_text('bridge\nse bridge.fa\n')
        out = self.root / 'bridge.scaffolds.fa'
        for connected in (False, True):
            reads = [b[100:250]] * 90
            reads += [a[-80-i:] + b[:80] for i in range(4)]
            if connected:
                reads += [b[-80-i:] + c[:80] for i in range(4)]
            (self.root / 'bridge.fa').write_text(''.join(f'>r{i}\n{s}\n' for i, s in enumerate(reads)))
            subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                           cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
            self.invoke(['--native-scaffold', lib, out, 0, 2, '[31]', '--mhm2-depth', src])
            self.assertCountEqual(fasta(out).values(), [a+b+c] if connected else [a, b, c])

    def test_scaffold_depth_competing_walks(self):
        # The longest (first) contig is a leaf of a balanced fork. Its
        # rejected first walk must not make the other branch appear unique.
        a, b, c = self.genome[:350], self.genome[350:800], self.genome[800:1190]
        src = self.root / 'fork.contigs.fa'
        src.write_text(f'>a\n{a}\n>b\n{b}\n>c\n{c}\n')
        lib = self.root/'fork.lib'
        lib.write_text('fork\nse fork.fa\n')
        out = self.root/'fork.scaffolds.fa'
        for support in (3, 9):
            reads = [a[-80-i:]+b[:80] for i in range(support)]
            reads += [a[-80-i:]+c[:80] for i in range(3)]
            (self.root/'fork.fa').write_text(''.join(f'>r{i}\n{s}\n' for i,s in enumerate(reads)))
            subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                           cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
            self.invoke(['--native-scaffold', lib, out, 0, 2, '[31]', '--mhm2-depth', src])
            self.assertCountEqual(fasta(out).values(), [a,b,c] if support == 3 else [a+b,c])

    def test_scaffold_graph_input_preserves_weights_and_short_contigs(self):
        a, b, loop, tiny = self.genome[:350], self.genome[350:800], self.genome[800:1150], self.genome[1150:1270]
        src = self.root / 'weighted.fa'
        src.write_text(f'>a flag=1 multi=6.0000 len=350\n{a}\n>b flag=0 multi=14.0000 len=450\n{b}\n'
                       f'>circle flag=3 multi=9.0000 len=350\n{loop}\n>tiny flag=0 multi=2.5000 len=120\n{tiny}\n')
        reads = [x[-80-i:]+y[:80+i] for x,y in [(a,b),(b,loop)] for i in range(4)]
        (self.root/'weighted-reads.fa').write_text(''.join(f'>r{i}\n{s}\n' for i,s in enumerate(reads)))
        lib = self.root/'weighted.lib'
        lib.write_text('se\nse weighted-reads.fa\n')
        subprocess.run([str(self.binary), '--core', 'buildlib', str(lib), str(lib), '2'],
                       cwd=self.root, env=self.environment, check=True, capture_output=True, timeout=120)
        out = self.root/'weighted.scaffolds.fa'
        self.invoke(['--native-scaffold', lib, out, 300, 2, '[47,31]', '--mhm2-depth', '--graph-input', src])
        headers = {seq: h for h,seq in fasta(out).items()}
        self.assertCountEqual(headers, [a+b,loop,tiny])
        self.assertIn('flag=0 multi=10.5000 len=800 contigs=2', headers[a+b])
        self.assertIn('flag=3 multi=9.0000 len=350', headers[loop])
        self.assertIn('flag=0 multi=2.5000 len=120', headers[tiny])
        self.assertEqual(Path(str(out)+'.info').read_text().split(), ['3','1270'])

    def test_scaffold_before_flanking_graph(self):
        output = self.root / 'scaffold consensus'
        self.invoke(['-1', self.first, '-2', self.second, '--presets', '2',
                     '--keep-tmp-files', '--scaffold-before-k', '101', '--no-scaffold',
                     '-t', '2', '-m', '200000000', '-o', output])
        mid = output / 'intermediate_contigs/flanking'
        source = mid / 'k81.contigs.fa'
        scaffold = mid / 'k81.scaffolds.fa'
        joined = mid / 'k81.scaffold.consensus.contigs.fa'
        self.assertTrue(scaffold.exists())
        self.assertFalse((output / 'final.scaffolds.fa').exists())
        parents = fasta(scaffold)
        updated = fasta(joined)
        self.assertTrue(parents)
        self.assertEqual(len(parents),len(updated))
        for (h,seq),(j,extended) in zip(parents.items(),updated.items()):
            self.assertEqual(h.split(' len=')[0],j.split(' len=')[0])
            self.assertIn(seq,extended)
            self.assertIn('len='+str(len(extended)),j)
        stage = output / 'tmp/flanking/k101/scaffold-consensus'
        self.assertTrue((stage / 'extensions.fa').exists())
        self.assertFalse((output / 'tmp/flanking/k101/flanking-consensus/extensions.fa').exists())
        log = (output / 'log').read_text()
        self.assertIn('Join scaffold consensus to k = 81', log)
        self.assertIn('--local-bridges', log)
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core"' in line]
        g = next(a for a in commands if a[1]=='seq2sdbg' and a[a.index('-k')+1]=='101')
        self.assertEqual(g[g.index('--contig')+1],str(joined))
        self.assertNotIn('--addi_contig',g)
        self.assertNotIn('--local_contig',g)
        it = next(a for a in commands if a[1]=='iterate' and a[a.index('-k')+1]=='81')
        self.assertEqual(it[it.index('-c')+1],str(joined))
        self.assertTrue((mid/'k101.contigs.fa').is_file())
        original = source.read_bytes()
        old = self.invoke(['--continue','-o',output,'--scaffold-before-k','0'])
        self.assertIn('Reuse native checkpoint: flanking/assemble-k81',old.stderr)
        self.assertIn('Build cut-out flanking graph for k = 101',old.stderr)
        self.assertFalse(json.loads((output/'options.json').read_text())['scaffold_before_k'])
        resumed = self.invoke(['--continue','-o',output,'--scaffold-before-k','101'])
        self.assertIn('Reuse native checkpoint: flanking/assemble-k81',resumed.stderr)
        self.assertIn('Scaffold k = 81 before the k = 101 graph',resumed.stderr)
        self.assertEqual(source.read_bytes(),original)
        changed = self.invoke(['--continue','-o',output,'--scaffold-k-list','47,31'])
        self.assertIn('Scaffold k = 81 before the k = 101 graph',changed.stderr)
        self.assertIn('Join scaffold consensus to k = 81',changed.stderr)
        for k in ('81','103'):
            bad = self.invoke(['--continue','-o',output,'--scaffold-before-k',k],check=False)
            self.assertNotEqual(bad.returncode,0)
            self.assertIn('--scaffold-before-k',bad.stderr)

    def test_scaffold_default_overrides(self):
        for label, extra in [('disabled', ['--no-local']),
                             ('legacy', ['--scaffold-depth', 'multiplicity', '--no-scaffold-bridge-local'])]:
            output = self.assemble('scaffolds ' + label, extra=extra)
            options = json.loads((output / 'options.json').read_text())
            self.assertFalse(options['scaffold_bridge_local'])
            self.assertFalse(options['scaffold_extend_local'])
            self.assertNotIn('Scaffold local bridges:', (output / 'log').read_text())
            self.assertEqual(options['scaffold_depth'], 'mhm2' if label == 'disabled' else 'multiplicity')
            if label == 'legacy':
                for key in ('scaffold_depth', 'scaffold_bridge_local', 'scaffold_extend_local'):
                    options.pop(key)
                (output / 'options.json').write_text(json.dumps(options))
                (output / 'final.scaffolds.fa').unlink()
                result = self.invoke(['--continue', '-o', output])
                self.assertIn('depth filter multiplicity', result.stderr)
                self.assertNotIn('Scaffold local bridges:', result.stderr)

    def test_scaffold_workflow_resume(self):
        output = self.assemble('scaffold workflow', extra=['--out-prefix', 'test'], keep=False)
        contigs = output / 'test.contigs.fa'
        scaffolds = output / 'test.scaffolds.fa'
        old = contigs.read_bytes()
        self.assertTrue(fasta(scaffolds))
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['scaffold'])
        self.assertEqual(options['scaffold_k_list'], [95, 47, 31])
        self.assertEqual(options['scaffold_depth'], 'mhm2')
        self.assertTrue(options['scaffold_bridge_local'])
        self.assertFalse(options['scaffold_extend_local'])
        self.assertIn('Scaffold local bridges:', (output / 'test.log').read_text())
        scaffolds.unlink()
        result = self.invoke(['--continue', '-o', output])
        self.assertTrue(scaffolds.exists())
        self.assertIn('Scaffold contigs', result.stderr)
        self.assertNotIn('Assemble contigs from SdBG', result.stderr)
        self.invoke(['--continue', '-o', output, '--no-scaffold'])
        self.assertFalse(scaffolds.exists())
        resumed = self.invoke(['--continue', '-o', output, '--scaffold', '--scaffold-k-list', '41,31'])
        self.assertIn('Scaffold contigs using packed reads at k = [41,31]', resumed.stderr)
        self.assertNotIn('Assemble contigs from SdBG', resumed.stderr)
        self.assertEqual(old, contigs.read_bytes())
        changed = self.invoke(['--continue', '-o', output, '--scaffold-depth', 'mhm2',
                               '--scaffold-extend-local'])
        self.assertNotIn('Assemble contigs from SdBG', changed.stderr)
        self.assertIn('Scaffold local extension:', changed.stderr)
        self.assertIn('depth filter mhm2', changed.stderr)
        self.assertEqual(old, contigs.read_bytes())
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['scaffold_depth'], 'mhm2')
        self.assertTrue(options['scaffold_extend_local'])
        bridge = self.invoke(['--continue', '-o', output, '--scaffold-bridge-local'])
        self.assertIn('Scaffold local bridges:', bridge.stderr)
        self.assertIn('depth filter mhm2', bridge.stderr)
        self.assertNotIn('Scaffold local extension:', bridge.stderr)
        self.assertNotIn('Assemble contigs from SdBG', bridge.stderr)
        self.assertEqual(old, contigs.read_bytes())
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['scaffold_bridge_local'])
        self.assertFalse(options['scaffold_extend_local'])
        self.assertIn('Assembly already completed:', self.invoke(['--continue', '-o', output]).stderr)
        invalid_mode = self.invoke(['--continue', '-o', output, '--scaffold-depth', 'mistyped'], check=False)
        self.assertNotEqual(invalid_mode.returncode, 0)
        self.assertIn('--scaffold-depth', invalid_mode.stderr)
        for invalid in ('31,47', '41,41', '30', '13', '257'):
            result = self.invoke(['--continue', '-o', output, '--scaffold-k-list', invalid], check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('--scaffold-k-list', result.stderr)

    def test_native_elf_and_direct_core_dispatch(self):
        with self.binary.open('rb') as source:
            self.assertEqual(source.read(4), b'\x7fELF')
        info = json.loads(self.invoke(['--native-info']).stdout)
        self.assertFalse(info['python_required'])
        self.assertTrue(info['core_linked'])
        self.assertRegex(self.invoke(['--version']).stdout, r'^Klong .* \(native\)')
        help_text = self.invoke(['--help']).stdout
        self.assertIn('Usage: klong ', help_text)
        self.assertIn('./klong_out', help_text)
        self.assertEqual(self.invoke(['--core', 'kmax']).stdout.strip(), '255')
        self.assertIn('FLASH', self.invoke(['flash', '--version']).stdout)
        self.assertTrue(self.invoke(['minimap2', '--version']).stdout.strip())

    def test_resume_uses_saved_bundled_fixture_paths(self):
        output = self.root / 'bundled test output'
        self.invoke(['--test', '--keep-tmp-files', '--k-list', '21',
                     '-t', '2', '-m', '200000000', '-o', output])
        options_path = output / 'options.json'
        before = json.loads(options_path.read_text())['input_signatures']
        contigs = (output / 'final.contigs.fa').read_bytes()

        install = self.root / 'installed klong'
        binary = install / 'bin/klong'
        binary.parent.mkdir(parents=True)
        shutil.copy2(self.binary, binary)
        fixture_path = Path(__file__).resolve().parents[1] / 'test_data'
        shutil.copytree(fixture_path, install / 'share/klong/test_data')

        self.invoke(['--continue', '-o', output], binary=binary)
        self.assertEqual(json.loads(options_path.read_text())['input_signatures'], before)
        self.assertEqual((output / 'final.contigs.fa').read_bytes(), contigs)

    def test_final_contig_length_defaults_to_500_and_can_be_overridden(self):
        output = self.root / 'final contig cutoff'
        self.invoke(['--test', '--keep-tmp-files', '--k-list', '21',
                     '-t', '2', '-m', '200000000', '-o', output])
        options_path = output / 'options.json'
        options = json.loads(options_path.read_text())
        self.assertEqual(options['min_contig_len'], 500)
        self.assertEqual(options['assembly_min_contig_len'], 200)

        final = output / 'final.contigs.fa'
        intermediate = output / 'intermediate_contigs/flanking/k21.contigs.fa'
        # Final local bridging also reads this graph FASTA and its size metadata.
        intermediate.write_text(''.join(f'>{n} flag=0 multi=1.0000 len={n}\n{self.genome[:n]}\n'
                                        for n in (499, 500, 501)))
        Path(str(intermediate)+'.info').write_text('3 1500\n')
        intermediate_bytes = intermediate.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertEqual({h.split()[0] for h in fasta(final)}, {'>500', '>501'})

        resumed = self.invoke(['--continue', '--min-contig-len', '501', '-o', output])
        self.assertEqual({h.split()[0] for h in fasta(final)}, {'>501'})
        self.assertEqual(intermediate.read_bytes(), intermediate_bytes)
        self.assertNotIn('Assemble contigs from SdBG', resumed.stderr)

        legacy = json.loads(options_path.read_text())
        legacy.pop('assembly_min_contig_len')
        options_path.write_text(json.dumps(legacy))
        resumed = self.invoke(['--continue', '-o', output])
        self.assertIn('Assembly already completed:', resumed.stderr)
        restored = json.loads(options_path.read_text())
        self.assertEqual(restored['assembly_min_contig_len'], 501)
        self.assertEqual(restored['min_contig_len'], 501)

    def test_native_gzip_bzip2_and_concatenated_inputs(self):
        for extension, encoder in [('gz', gzip.compress), ('bz2', bz2.compress)]:
            source = self.root / ('concat.' + extension)
            target = self.root / ('concat.' + extension + '.plain')
            source.write_bytes(encoder(b'first\n') + encoder(b'second\n'))
            self.invoke(['--native-decompress', source, target])
            self.assertEqual(target.read_bytes(), b'first\nsecond\n')
        corrupt = self.root / 'corrupt.gz'
        corrupt.write_bytes(b'\x1f\x8bnot-gzip')
        self.assertNotEqual(self.invoke(['--native-decompress', corrupt, self.root / 'bad'], check=False).returncode, 0)

    def test_paired_workflow_without_python_and_resume(self):
        env = dict(self.environment, KLONG_HUMAN_READABLE_OUTPUT='1', MEGAHIT_HUMAN_READABLE_OUTPUT='1')
        output = self.assemble('paired output', env=env)
        self.assertFalse(list((output / 'tmp').rglob('*.edges.*.txt')))
        self.assertTrue((output / 'done').exists())
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['workflow_driver'], 'native-cpp-v1')
        self.assertEqual(options['merge_dedup'], 'sort')
        self.assertEqual(options['merge_sort_memory'], 128)
        self.assertTrue(options['flanking_consensus_only'])
        self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                         collections.Counter(self.merged))
        merged = fasta(output / 'tmp/flash/library.0.merged.fa.gz')
        self.assertEqual(collections.Counter(merged.values()), collections.Counter(self.merged))
        log = (output / 'log').read_text()
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core"' in line]
        stages = [args[1] for args in commands]
        self.assertLess(stages.index('flash'), stages.index('buildlib'))
        self.assertLess(stages.index('buildlib'), stages.index('pack-unitig-edges'))
        self.assertEqual(options['count_backend'], 'ggcat')
        consensus = [args for args in commands if args[1] == 'endconsensus']
        self.assertTrue(consensus)
        self.assertTrue(all(args[args.index('-t') + 1] == str(options['num_cpu_threads']) for args in consensus))
        self.assertIn('Reduced-edge exact dedup:', log)
        assembled = re.findall(r'Assemble contigs from SdBG for k = (\d+)', log)
        order = list(map(int, assembled))
        expected_order = [59, 39, 21, 21, 39, 59, 79]
        # A perfectly resolved synthetic genome can legitimately terminate
        # early when neither iterative edges nor consensus overhangs remain.
        self.assertEqual(order, expected_order[:len(order)])
        self.assertGreaterEqual(len(order), 4)
        # This consensus-only assembly uses local assembly exclusively for
        # scaffold evidence after the last graph has completed.
        local = [args for args in commands if args[1] == 'local']
        self.assertEqual(len(local), 1)
        self.assertTrue(local[0][local[0].index('-o') + 1].endswith('.scaffold.local.fa.tmp'))
        seed = output / 'tmp/flanking/k21/seed'
        self.assertEqual((output / 'intermediate_contigs/k21.local.fa').read_bytes(),
                         (seed / 'k21.contig_ends.extended.fa').read_bytes())
        self.assertTrue((seed / 'flank_mapping/reads.sam').exists())
        for k in (21, 39, 59):
            local = output / f'intermediate_contigs/flanking/k{k}.local.fa'
            if k != 21 and not local.exists():
                continue
            extended = output / f'tmp/flanking/k{k}/k{k}.contig_ends.extended.fa'
            self.assertEqual(local.read_bytes(), extended.read_bytes())
            self.assertEqual(Path(str(local) + '.info').read_bytes(), Path(str(extended) + '.info').read_bytes())
            self.assertTrue((extended.parent / 'flank_mapping/reads.sam').exists())
        final = output / 'final.contigs.fa'
        self.assertTrue(fasta(final))
        before = final.read_bytes()
        (output / 'done').unlink()
        final.unlink()
        self.invoke(['--continue', '-o', output])
        self.assertEqual(final.read_bytes(), before)
        self.assertIn('Reuse native checkpoint', (output / 'log').read_text())
        self.invoke(['--continue', '-o', output])

    def test_compressed_interleaved_flash_workflow(self):
        content = fastq(record for pair in zip(self.left, self.right) for record in pair)
        expected = collections.Counter(self.merged)
        for suffix, compress in [('gz', gzip.compress), ('bz2', bz2.compress)]:
            with self.subTest(suffix=suffix):
                interleaved = self.root / ('interleaved.fq.' + suffix)
                interleaved.write_bytes(compress(content.encode()))
                output = self.assemble('interleaved ' + suffix, reads=['--12', interleaved])
                exports = output / 'tmp/flash'
                self.assertEqual(collections.Counter(fasta(exports / 'library.0.merged.fa.gz').values()), expected)
                self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')), expected)
                self.invoke(['--continue', '-o', output])

    def test_flash_resume_rebuilds_missing_export_without_duplicate_reads(self):
        output = self.assemble('missing merged export', k_list='61,79')
        merged = output / 'tmp/flash/library.0.merged.fa.gz'
        merged.unlink()
        (output / 'done').unlink()
        resumed = self.invoke(['--continue', '-o', output])
        self.assertIn('Resume at native stage: flash-assembly-inputs-v2', resumed.stderr)
        self.assertTrue(merged.is_file())
        self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                         collections.Counter(self.merged))

    def test_flash_rejects_unequal_paired_read_counts(self):
        right = self.root / 'shortened mate.fq'
        right.write_text(fastq(self.right[:-1]))
        output = self.root / 'unequal mates'
        result = self.invoke(['-1', self.first, '-2', right, '--no-lighter', '--no-samtools-consensus',
                              '-t', 2, '-o', output], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((output / 'done').exists())
        for name in ('merged.json', 'assembly_inputs.json'):
            self.assertFalse((output / 'tmp/flash' / name).exists())

    def test_flash_preprocessing_is_enabled_by_default(self):
        output = self.assemble('default flash preprocessing', explicit_merge=False)
        self.assertTrue(json.loads((output / 'options.json').read_text())['merge_pairs'])
        self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                         collections.Counter(self.merged))
        self.assertTrue((output / 'tmp/flash/assembly_inputs.json').exists())

    def test_parallel_flash_splits_threads_and_preserves_library_order(self):
        if len(os.sched_getaffinity(0)) < 2:
            self.skipTest('at least two CPUs are needed for concurrent FLASH jobs')
        rng = random.Random(241)
        unmerged = [''.join(rng.choice('ACGT') for _ in range(100)) for _ in range(2)]
        left, right = self.root / 'parallel mate 1.fq.gz', self.root / 'parallel mate 2.fq.gz'
        interleaved = self.root / 'parallel interleaved.fq.gz'
        pairs = list(zip(self.left, self.right))
        with gzip.open(left, 'wt') as out:
            out.write(fastq(self.left))
        with gzip.open(right, 'wt') as out:
            out.write(fastq(self.right))
        with gzip.open(interleaved, 'wt') as out:
            out.write(fastq([record for pair in pairs for record in pair] +
                            [('not-merged/1', unmerged[0]), ('not-merged/2', unmerged[1])]))
        output = self.assemble('parallel flash', reads=['-1', left, '-2', right, '--12', interleaved],
                               extra=['-t', 3, '--flash-min-workers', 1, '--flash-min-overlap', 30])
        exports = output / 'tmp/flash'
        inputs = json.loads((exports / 'assembly_inputs.json').read_text())
        self.assertEqual(inputs, [str(exports / name) for name in (
            'library.0.merged.fa.gz', 'library.1.merged.fa.gz',
            'library.1.unmerged.1.fa.gz', 'library.1.unmerged.2.fa.gz')])
        for i in (0, 1):
            self.assertEqual(collections.Counter(fasta(exports / f'library.{i}.merged.fa.gz').values()),
                             collections.Counter(self.merged))
            self.assertTrue((exports / f'library.{i}.flash.log').exists())
        for mate, seq in enumerate(unmerged, 1):
            self.assertEqual(fasta(exports / f'library.0.unmerged.{mate}.fa.gz'), {})
            self.assertEqual(list(fasta(exports / f'library.1.unmerged.{mate}.fa.gz').values()), [seq])
        self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                         collections.Counter(self.merged * 2 + unmerged))
        log = (output / 'log').read_text()
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core","flash"' in line]
        self.assertEqual(len(commands), 2)
        threads = json.loads((output / 'options.json').read_text())['num_cpu_threads']
        self.assertEqual([int(args[args.index('-t') + 1]) for args in commands],
                         [(threads + 1) // 2, threads // 2])
        self.assertEqual(commands[0][-2:], [str(left), str(right)])
        self.assertIn('--interleaved-input', commands[1])
        self.assertFalse(list(exports.glob('parallel-*')))

    def test_flash_min_workers_controls_library_concurrency(self):
        if len(os.sched_getaffinity(0)) < 5:
            self.skipTest('five CPUs are needed to test an uneven worker budget')
        interleaved = self.root / 'queued interleaved.fq'
        interleaved.write_text(fastq([record for pair in zip(self.left, self.right) for record in pair]))
        reads = ['--12', ','.join([str(interleaved)] * 3)]
        for label, budget, min_workers, first_workers in [
                ('default', 5, None, [3, 2]), ('custom', 5, 3, [5, 5, 5]), ('one CPU', 1, None, [1, 1, 1])]:
            with self.subTest(label=label):
                extra = ['-t', budget] + ([] if min_workers is None else ['--flash-min-workers', min_workers])
                output = self.assemble('flash workers ' + label, reads=reads, extra=extra)
                options = json.loads((output / 'options.json').read_text())
                self.assertEqual(options['flash_min_workers'], 2 if min_workers is None else min_workers)
                log = (output / 'log').read_text()
                commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                            if 'command ' in line and '["--core","flash"' in line]
                self.assertEqual(len(commands), 3)
                workers = [int(args[args.index('-t') + 1]) for args in commands]
                self.assertEqual(workers[:len(first_workers)], first_workers)
                if label == 'default':
                    self.assertIn('3 paired libraries, 2 concurrent jobs', log)
                    self.assertIn(workers[2], (2, 3))
                else:
                    self.assertNotIn('concurrent jobs', log)
                self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                                 collections.Counter(self.merged * 3))

    def test_parallel_flash_failure_does_not_publish_manifest(self):
        if len(os.sched_getaffinity(0)) < 2:
            self.skipTest('at least two CPUs are needed for concurrent FLASH jobs')
        good = self.root / 'parallel valid.fq'
        good.write_text(fastq([record for pair in zip(self.left, self.right) for record in pair]))
        bad = self.root / 'parallel invalid.fq'
        bad.write_text('@r/1\nACGT\n+\n')
        output = self.root / 'parallel flash failure'
        result = self.invoke(['--12', f'{good},{bad}', '--no-lighter', '--no-samtools-consensus',
                              '-t', 2, '--flash-min-workers', 1,
                              '-o', output], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('library.1.flash.log', result.stderr)
        exports = output / 'tmp/flash'
        self.assertFalse((exports / 'assembly_inputs.json').exists())
        self.assertFalse((output / 'done').exists())
        self.assertFalse(list(exports.glob('parallel-*')))

    def test_lighter_corrects_libraries_before_flash(self):
        interleaved = self.root / 'lighter interleaved.fq'
        pair_order = [record for pair in zip(self.left[:-1], self.right[:-1]) for record in pair]
        interleaved.write_text(fastq(pair_order))
        output = self.assemble('lighter before flash', lighter=True,
                               reads=['-1', self.first, '-2', self.second, '--12', interleaved],
                               extra=['-t', 4])
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['lighter'])
        self.assertEqual(options['lighter_alpha'], 0)
        self.assertFalse(options['lighter_auto_genome'])
        corrected = output / 'tmp/lighter'
        paths = [[corrected / 'library.0.read.0.cor.fq.gz', corrected / 'library.0.read.1.cor.fq'],
                 [corrected / 'library.1.read.0.cor.fq']]
        for path, records in zip(paths[0] + paths[1], (self.left, self.right, pair_order)):
            opener = gzip.open if path.suffix == '.gz' else open
            with opener(path, 'rt') as reads:
                lines = reads.read().splitlines()
            self.assertEqual(len(lines), 4 * len(records))
            self.assertEqual([header.split()[0] for header in lines[::4]], ['@' + name for name, _ in records])
            self.assertEqual(list(map(len, lines[1::4])), [len(seq) for _, seq in records])
        log_path = output / 'log'
        log = log_path.read_text()
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core"' in line]
        correction = [args for args in commands if args[1] == 'lighter']
        merges = [args for args in commands if args[1] == 'flash']
        self.assertEqual(len(correction), 2)
        self.assertEqual(len(merges), 2)
        self.assertLess(commands.index(correction[-1]), commands.index(merges[0]))
        for args in correction:
            self.assertEqual(args[2:5], ['-K', '17', '5000000'])
            self.assertGreaterEqual(int(args[args.index('-t') + 1]), 2)
        for i in range(2):
            correction_log = (corrected / f'library.{i}.lighter.log').read_text()
            self.assertIn('Scanning the input files to infer alpha', correction_log)
            self.assertIn('Finish storing trusted kmers', correction_log)
        self.assertEqual([args.count('-r') for args in correction], [2, 1])
        if options['num_cpu_threads'] == 4:
            self.assertIn('2 FASTQ libraries, 2 concurrent jobs', log)
        for args, inputs in zip(merges, paths):
            self.assertEqual(args[-len(inputs):], list(map(str, inputs)))
        self.assertTrue(fasta(output / 'final.contigs.fa'))
        self.invoke(['--continue', '-o', output, '-k', 17, 'auto', 0.007])
        fixed_alpha_log = log_path.read_text()
        self.assertIn('"-k","17","auto","0.007"', fixed_alpha_log[len(log):])
        bases = [sum(len(seq) for _, seq in records) for records in (self.left + self.right, pair_order)]
        for i, count in enumerate(bases):
            correction_log = (corrected / f'library.{i}.lighter.log').read_text()
            self.assertNotIn('Scanning the input files to infer alpha', correction_log)
            self.assertIn(f'Automatic genome size: {(count + 999) // 1000} bp from {count} read bases at 1000x',
                          correction_log)
        self.invoke(['--continue', '-o', output])
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['lighter'])
        self.assertEqual(options['lighter_alpha'], 0.007)
        self.assertTrue(options['lighter_auto_genome'])
        self.invoke(['--continue', '-o', output, '-k', 19, 750000, 0.28])
        updated_log = log_path.read_text()
        resumed = updated_log[len(fixed_alpha_log):]
        self.assertIn('"-k","19","750000","0.28"', resumed)
        for i in range(2):
            self.assertNotIn('Automatic genome size:', (corrected / f'library.{i}.lighter.log').read_text())
        self.invoke(['--continue', '-o', output, '-K', 19, 750000])
        auto_log = log_path.read_text()
        resumed = auto_log[len(updated_log):]
        self.assertIn('"-K","19","750000"', resumed)
        for i in range(2):
            correction_log = (corrected / f'library.{i}.lighter.log').read_text()
            self.assertIn('Scanning the input files to infer alpha', correction_log)
            self.assertIn('Finish storing trusted kmers', correction_log)
        self.assertIn('Merge paired-end library', resumed)
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual((options['lighter_k'], options['lighter_genome_bases']), (19, 750000))
        self.assertEqual(options['lighter_alpha'], 0)
        self.assertFalse(options['lighter_auto_genome'])
        self.invoke(['--continue', '-o', output, '--no-lighter'])
        resumed = log_path.read_text()[len(auto_log):]
        self.assertIn('Merge paired-end library', resumed)
        self.assertNotIn('with Lighter', resumed)
        self.assertFalse(json.loads((output / 'options.json').read_text())['lighter'])

    def test_lighter_rejects_truncated_fastq_before_flash(self):
        source = self.root / 'lighter invalid.fq'
        source.write_text('@truncated\nACGT\n+\n')
        output = self.root / 'lighter failure'
        result = self.invoke(['--12', source, '--lighter', '--no-samtools-consensus',
                              '-t', 1, '-o', output], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('invalid or oversized four-line FASTQ', (output / 'tmp/lighter/library.0.lighter.log').read_text())
        self.assertIn('with Lighter (2 threads)', (output / 'log').read_text())
        self.assertFalse((output / 'tmp/flash/assembly_inputs.json').exists())
        self.assertFalse((output / 'done').exists())

    def test_merged_unmerged_and_explicit_single_end_reads_are_retained(self):
        rng = random.Random(3192)
        unmerged = [''.join(rng.choice('ACGT') for _ in range(length)) for length in (90, 100, 100, 100)]
        first, second = self.root / 'mixed.1.fq.gz', self.root / 'mixed.2.fq.gz'
        for path, records in [
                (first, self.left + [('unmerged-a/1', unmerged[0]), ('unmerged-b/1', unmerged[2])]),
                (second, self.right + [('unmerged-a/2', unmerged[1]), ('unmerged-b/2', unmerged[3])])]:
            with gzip.open(path, 'wt') as target:
                target.write(fastq(records))
        single = self.root / 'explicit-single.fa'
        single.write_text('>single\n' + self.genome[:140] + '\n')
        output = self.assemble('mixed merged and unmerged', reads=['-1', first, '-2', second, '-r', single],
                               extra=['--flash-min-overlap', '30'])
        expected = self.merged + unmerged + [self.genome[:140]]
        self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                         collections.Counter(expected))
        exports = output / 'tmp/flash'
        inputs = json.loads((exports / 'assembly_inputs.json').read_text())
        self.assertEqual(len(inputs), 3)
        mates = [list(fasta(exports / f'library.0.unmerged.{j}.fa.gz').values()) for j in (1, 2)]
        self.assertCountEqual(list(zip(*mates)), list(zip(unmerged[::2], unmerged[1::2])))
        self.assertEqual(binary_sequences(output / 'tmp/reads.lib.bin')[-5:-1],
                         [seq for pair in zip(*mates) for seq in pair])
        info = (output / 'tmp/reads.lib.lib_info').read_text().splitlines()
        self.assertEqual([line.split()[-1] for line in info[2::2]], ['0', '1', '0'])

        # This read maps inward of the right boundary. Its mate has no
        # alignment to the reference, so only mate recruitment can add a read.
        anchor = self.root / 'unmerged mate anchor.fa'
        sequence = ''.join(rng.choice('ACGT') for _ in range(220)) + unmerged[0]
        anchor.write_text(f'>anchor flag=0 multi=1 len={len(sequence)}\n{sequence}\n')
        Path(str(anchor) + '.info').write_text(f'1 {len(sequence)}\n')
        result = self.invoke(['--core', 'local', '-c', anchor, '-l', output / 'tmp/reads.lib',
                              '-t', 2, '-o', self.root / 'mate recruited local.fa'])
        self.assertIn('Lib 1: total 4 reads, aligned 1, added 1 reads to local assembly', result.stderr)
        directory = output / 'tmp/flanking/k21'
        mapping = json.loads((directory / 'flank_mapping/mapping.json').read_text())
        self.assertEqual([entry['path'] for entry in mapping['configuration']['queries']], inputs)
        self.assertEqual(mapping['outputs'], [str(directory / 'flank_mapping/reads.sam')])
        log = (output / 'log').read_text()
        reference = str(directory / 'k21.contig_ends.fa')
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core","minimap2"' in line and reference in line]
        self.assertEqual(len(commands), 1)
        self.assertEqual(commands[0][-len(inputs) - 1:], [reference, *inputs])
        self.assertIn('--sam-outward-only', commands[0])

    def test_minimap2_one_index_parallel_outward_filter_preserves_consensus(self):
        root = self.root / 'one index outward mapping'
        root.mkdir()
        genome = self.genome
        reference = root / 'ends.fa'
        reference.write_text('>left|start\n' + genome[100:390] + '\n>right|end\n' + genome[650:940] +
                             '\n>whole\n' + genome[1100:1290] + '\n')
        rev = str.maketrans('ACGT', 'TGCA')
        libraries = [
            [('duplicate', genome[65:210]), ('unclipped', genome[180:310]),
             ('internal_clip', genome[170:275] + 'A' * 40)],
            [('duplicate', genome[65:210].translate(rev)[::-1]), ('wrong_left', genome[610:760])],
            [('right', genome[850:980]), ('wrong_right', genome[300:430]),
             ('whole_left', genome[1070:1200]), ('whole_right', genome[1210:1330]), ('unmapped', 'A' * 140)],
        ]
        params = ['--core', 'minimap2', '-x', 'sr', '-a', '-Y', '--secondary=no', '--frag=no']
        queries, unfiltered = [], []
        for i, records in enumerate(libraries):
            query, sam = root / f'lib-{i}.fq.gz', root / f'old-{i}.sam'
            with gzip.open(query, 'wt') as out:
                out.write(fastq(records))
            self.invoke(params + ['-t', 2, '-o', sam, reference, query])
            queries.append(query)
            unfiltered.append(sam)

        def sam_records(path):
            return [line.split('\t') for line in path.read_text().splitlines() if not line.startswith('@')]

        self.assertTrue(any(int(row[1]) & 4 for row in sam_records(unfiltered[2])))
        self.assertTrue(any(row[0] == 'internal_clip' and 'S' in row[5] for row in sam_records(unfiltered[0])))
        old = root / 'old.fa'
        self.invoke(['--core', 'endconsensus', '-t', 2, reference, old, root / 'old.tsv', *unfiltered])
        previous = None
        for threads in (1, 4):
            sam, extended = root / f'filtered-{threads}.sam', root / f'new-{threads}.fa'
            run = self.invoke(params + ['--sam-outward-only', '-t', threads, '-o', sam, reference, *queries])
            self.assertEqual(run.stderr.count('loaded/built the index'), 1)
            self.assertEqual(sum(line.startswith('@SQ\t') for line in sam.read_text().splitlines()), 3)
            records = sam_records(sam)
            self.assertCountEqual([row[0] for row in records],
                                  ['duplicate', 'duplicate', 'right', 'whole_left', 'whole_right'])
            self.assertTrue(all(not int(row[1]) & (4 | 256 | 2048) and 'S' in row[5] for row in records))
            self.assertEqual({int(row[1]) & 16 for row in records if row[0] == 'duplicate'}, {0, 16})
            self.invoke(['--core', 'endconsensus', '--independent-reads', '-t', threads,
                         reference, extended, root / f'new-{threads}.tsv', sam])
            self.assertEqual(extended.read_bytes(), old.read_bytes())
            self.assertEqual(Path(str(extended) + '.info').read_bytes(), Path(str(old) + '.info').read_bytes())
            self.assertIn('>left|start flag=0 multi=2', extended.read_text())
            if previous is not None:
                self.assertEqual(records, previous)
            previous = records

    def test_all_unmerged_pairs_still_build_library_and_map_for_consensus(self):
        # The synthetic pairs overlap by only 40 bp, so requiring 90 prevents merging.
        output = self.assemble('all unmerged', extra=['--flash-min-overlap', '90', '--flash-max-overlap', '100'])
        expected = [seq for pair in zip(self.left, self.right) for _, seq in pair]
        self.assertEqual(binary_sequences(output / 'tmp/reads.lib.bin'), expected)
        info = output / 'tmp/reads.lib.lib_info'
        self.assertEqual([line.split()[-1] for line in info.read_text().splitlines()[2::2]], ['1'])
        self.assertEqual(fasta(output / 'tmp/flash/library.0.merged.fa.gz'), {})
        inputs = json.loads((output / 'tmp/flash/assembly_inputs.json').read_text())
        self.assertEqual(len(inputs), 2)
        self.assertTrue(all('.unmerged.' in path for path in inputs))
        mapping = json.loads((output / 'tmp/flanking/k21/flank_mapping/mapping.json').read_text())
        self.assertEqual([entry['path'] for entry in mapping['configuration']['queries']], inputs)

        checkpoints = output / 'checkpoints.native.json'
        state = json.loads(checkpoints.read_text())
        state['read-library'] = state.pop('read-library-flash-paired-v1')
        checkpoints.write_text(json.dumps(state))
        (output / 'done').unlink()
        resumed = self.invoke(['--continue', '-o', output])
        self.assertIn('Reuse native checkpoint: flash-assembly-inputs-v2', resumed.stderr)
        self.assertIn('Resume at native stage: read-library-flash-paired-v1', resumed.stderr)
        self.assertEqual(binary_sequences(output / 'tmp/reads.lib.bin'), expected)

    def test_no_merge_pairs_preserves_original_mates(self):
        output = self.assemble('original mates opt out', extra=['--no-merge-pairs'])
        expected = [seq for pair in zip(self.left, self.right) for _, seq in pair]
        self.assertEqual(binary_sequences(output / 'tmp/reads.lib.bin'), expected)
        self.assertFalse((output / 'tmp/flash/assembly_inputs.json').exists())
        self.assertFalse(json.loads((output / 'options.json').read_text())['merge_pairs'])

    def test_old_raw_read_library_checkpoint_is_rebuilt(self):
        output = self.assemble('raw read library upgrade')
        state_path = output / 'checkpoints.native.json'
        state = json.loads(state_path.read_text())
        state['flash-merged-reads'] = state.pop('flash-assembly-inputs-v2')
        state_path.write_text(json.dumps(state))
        (output / 'tmp/reads.lib.bin').write_bytes(b'old raw read library')
        (output / 'done').unlink()
        (output / 'final.contigs.fa').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertEqual(collections.Counter(binary_sequences(output / 'tmp/reads.lib.bin')),
                         collections.Counter(self.merged))
        state = json.loads(state_path.read_text())
        self.assertIn('flash-assembly-inputs-v2', state)
        self.assertNotIn('flash-merged-reads', state)

    def test_hash_merge_setting_does_not_enable_overlap_search(self):
        output = self.assemble('hash merge backend', extra=['--merge-index', 'hash'])
        self.assertEqual(json.loads((output / 'options.json').read_text())['merge_index'], 'hash')
        self.assertNotIn('Merge k =', (output / 'log').read_text())
        self.assertTrue((output / 'done').exists())

    def test_fm_merge_setting_does_not_enable_overlap_search(self):
        output = self.assemble('fm merge backend', extra=['--merge-index', 'fm'])
        self.assertEqual(json.loads((output / 'options.json').read_text())['merge_index'], 'fm')
        self.assertNotIn('Merge k =', (output / 'log').read_text())
        self.assertTrue((output / 'done').exists())

    def test_mercy_flags_and_candidate_files_are_gone(self):
        for flag in ('--mercy', '--no-mercy'):
            result = self.invoke([flag], check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(flag, result.stderr)
        histograms = {}
        for label, flags in [('counted', []), ('one pass', ['--kmin-1pass'])]:
            with self.subTest(label=label):
                output = self.assemble('no candidate files ' + label,
                                       extra=['--count-backend', 'legacy'] + flags, k_list='61,79')
                self.assertFalse(list((output / 'tmp').rglob('*.cand')))
                self.assertFalse(list((output / 'tmp').rglob('*.mercy_cand.*')))
                if flags:
                    self.assertIn('Build first graph in one pass', (output / 'log').read_text())
                self.assertTrue((output / 'done').exists())
                histograms[label] = (output / 'tmp/k61/61.counting').read_bytes()
        self.assertEqual(histograms['one pass'], histograms['counted'])

    def test_resume_rebuilds_graphs_affected_by_legacy_mercy(self):
        shared = ['--k-list', '61,79']
        phased = ['--initial-k-list', '21', '--flanking-k-list', '31,41']
        matching = ['--initial-k-list', '21', '--flanking-k-list', '21,31']
        for label, flags, expected in (
                ('shared counted', shared, 'Resume at native stage: sequence-graph-k61'),
                ('shared one pass', shared + ['--kmin-1pass'], 'Resume at native stage: first-one-pass'),
                ('phased', phased, 'Reuse native checkpoint: sequence-graph-k21'),
                ('matched legacy graph', matching, 'Resume at native stage: sequence-graph-k21'),
                ('matched clean graph', matching, 'Reuse native checkpoint: sequence-graph-k21')):
            with self.subTest(label=label):
                output = self.assemble('legacy mercy ' + label, extra=flags, k_list=None)
                options_path = output / 'options.json'
                checkpoint_path = output / 'checkpoints.native.json'
                final = output / 'final.contigs.fa'
                original = collections.Counter(fasta(final).values())
                options = json.loads(options_path.read_text())
                options['no_mercy'] = False
                options_path.write_text(json.dumps(options))
                checkpoints = json.loads(checkpoint_path.read_text())
                checkpoints['flanking/mercy-read-count-k21'] = True
                if label == 'matched clean graph':
                    checkpoints['sequence-graph-no-mercy-k21'] = checkpoints.pop('sequence-graph-k21')
                checkpoint_path.write_text(json.dumps(checkpoints))

                result = self.invoke(['--continue', '-o', output])
                self.assertIn(expected, result.stderr)
                self.assertIn('Reuse native checkpoint: read-library', result.stderr)
                if label == 'shared counted':
                    self.assertIn('Reuse native checkpoint: count-k61', result.stderr)
                if label in ('phased', 'matched clean graph'):
                    self.assertIn('Resume at native stage: flanking/', result.stderr)
                self.assertNotIn('no_mercy', json.loads(options_path.read_text()))
                self.assertFalse(any('mercy' in key for key in json.loads(checkpoint_path.read_text())))
                self.assertEqual(collections.Counter(fasta(final).values()), original)
                self.assertIn('Assembly already completed:', self.invoke(['--continue', '-o', output]).stderr)

    def test_resume_keeps_checkpoints_when_legacy_mercy_was_disabled(self):
        output = self.assemble('legacy without mercy')
        path = output / 'options.json'
        options = json.loads(path.read_text())
        options['no_mercy'] = True
        path.write_text(json.dumps(options))
        resumed = self.invoke(['--continue', '-o', output])
        self.assertIn('Assembly already completed:', resumed.stderr)
        self.assertNotIn('no_mercy', json.loads(path.read_text()))

    def test_exact_sort_dedup_integrates_with_native_workflow_and_resume(self):
        output = self.assemble('sort merge dedup', extra=['--merge-dedup', 'sort', '--merge-sort-memory', '0.125'])
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['merge_dedup'], 'sort')
        self.assertEqual(options['merge_sort_memory'], 0.125)
        self.assertIn('Reduced-edge exact dedup:', (output / 'log').read_text())
        self.assertFalse(list((output / 'tmp').rglob('*.sort-*')))
        final = output / 'final.contigs.fa'
        before = final.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertEqual(final.read_bytes(), before)

    def test_bloom_dedup_and_legacy_resume_preserve_backend(self):
        output = self.assemble('bloom merge dedup', extra=['--merge-dedup', 'bloom'])
        options_path = output / 'options.json'
        options = json.loads(options_path.read_text())
        self.assertEqual(options['merge_dedup'], 'bloom')
        self.invoke(['--continue', '-o', output])
        self.assertEqual(json.loads(options_path.read_text())['merge_dedup'], 'bloom')
        del options['merge_dedup']
        del options['samtools_consensus']
        del options['local_extension']
        for key in ('initial_k_list', 'flanking_k_list', 'legacy_k_list',
                    'initial_k_list_set', 'flanking_k_list_set'):
            options.pop(key, None)
        options_path.write_text(json.dumps(options))
        final = output / 'final.contigs.fa'
        before = final.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])
        saved = json.loads(options_path.read_text())
        self.assertEqual(saved['merge_dedup'], 'bloom')
        self.assertFalse(saved['samtools_consensus'])
        self.assertFalse(saved['local_extension'])
        self.assertEqual(final.read_bytes(), before)

    def test_numbered_assembly_presets(self):
        help_text = self.invoke(['--help']).stdout
        self.assertIn('--initial-k N', help_text)
        self.assertNotIn('--initial-k-list', help_text)
        self.assertIn('--initial-end-anchors', help_text)
        schedules = {
            '1': ([51], [61, 81, 101, 121, 141]),
            '2': ([61], [81, 101, 121, 141]),
            '3': ([51], [61, 75, 95]),
        }
        for preset, (initial, flanking) in schedules.items():
            with self.subTest(preset=preset):
                output = self.assemble(f'numbered preset {preset}', k_list=None, extra=['--presets', preset])
                options = json.loads((output / 'options.json').read_text())
                self.assertEqual(options['presets'], preset)
                self.assertFalse(options['lighter'])
                self.assertFalse((output / 'tmp/lighter').exists())
                self.assertEqual(options['initial_k_list'], initial)
                self.assertEqual(options['extension_k_list'], [21, 31, 41])
                self.assertEqual(options['flanking_k_list'], flanking)
                displayed = re.search(
                    rf'^      {preset}  .+\n         Initial assembly k(\d+) +Extension (\[.*?\]) +Flanking (\[.*?\])$',
                    help_text, flags=re.MULTILINE)
                self.assertIsNotNone(displayed)
                self.assertEqual([int(displayed[1])], options['initial_k_list'])
                for phase, values in zip(('extension', 'flanking'), displayed.groups()[1:]):
                    self.assertEqual(json.loads(values), options[f'{phase}_k_list'])
                self.assertEqual(options['min_count'], 2)
                self.assertFalse(options['auto_k'])
                self.assertTrue((output / f'intermediate_contigs/flanking/k{flanking[-1]}.contigs.fa').exists())

    def test_initial_assembly_resumes_with_legacy_option_names(self):
        output = self.assemble('legacy initial assembly', k_list=None, extra=[
            '--initial-k-list', '31,41', '--initial-end-anchors', '--flanking-k-list', '41,61'])
        options_path = output / 'options.json'
        options = json.loads(options_path.read_text())
        renamed = ('initial_k_list', 'initial_k_list_set', 'initial_end_anchors')
        expected = {key: options[key] for key in renamed}
        for key in renamed:
            options[key.replace('initial_', 'reduction_', 1)] = options.pop(key)
        options_path.write_text(json.dumps(options))

        final = output / 'final.contigs.fa'
        before = final.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        resumed = self.invoke(['--continue', '-o', output,
                               '--reduction-k-list=31,41', '--reduction-end-anchors'])
        self.assertIn('Reuse native checkpoint: assemble-reverse-reduction-k41', resumed.stderr)
        self.assertEqual(final.read_bytes(), before)
        saved = json.loads(options_path.read_text())
        self.assertEqual({key: saved[key] for key in renamed}, expected)

    def test_numbered_preset_phase_overrides_on_continue(self):
        output = self.assemble('override numbered preset', k_list=None, extra=['--presets', '2'])
        self.invoke(['--continue', '-o', output, '--initial-k=53', '--extension-k-list', '21,31',
                     '--presets', '3', '--flanking-k-list', '63,83'])
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['initial_k_list'], [53])
        self.assertEqual(options['extension_k_list'], [21, 31])
        self.assertEqual(options['flanking_k_list'], [63, 83])
        self.assertTrue((output / 'intermediate_contigs/flanking/k83.contigs.fa').exists())
        result = self.invoke(['--presets', '1', '--k-list', '21,31'], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Numbered presets cannot be combined', result.stderr)

    def test_removed_preset_spellings_are_rejected(self):
        help_text = self.invoke(['--help']).stdout
        self.assertEqual(len(re.findall(r'^  --presets\b', help_text, flags=re.MULTILINE)), 1)
        for args, error in [
                (['--preset', '1'], 'Unknown option: --preset'),
                (['--presets', 'meta-sensitive'], '--presets must be 1, 2, or 3'),
                (['--presets=meta-large'], '--presets must be 1, 2, or 3')]:
            with self.subTest(args=args):
                result = self.invoke(args, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(error, result.stderr)

    def test_default_phase_k_lists_and_resume(self):
        output = self.assemble('default phase lists', k_list=None)
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['initial_k_list'], [61])
        self.assertEqual(options['extension_k_list'], [21, 31, 41])
        self.assertEqual(options['flanking_k_list'], [81, 101, 121, 141])
        self.assertFalse(options['lighter'])
        self.assertNotIn('debug_first_flanking_consensus', options)
        self.assertFalse(options['no_debug_first_flanking_consensus'])
        self.assertFalse(options['initial_end_anchors'])
        log = (output / 'log').read_text()
        self.assertIn('Initial assembly k: 61', log)
        self.assertIn('Start initial assembly', log)
        self.assertIn('Extension k list: [21,31,41]', log)
        self.assertIn('Flanking k list: [81,101,121,141]', log)
        self.assertIn('Enable Minimap2 consensus for first flanking k = 81', log)
        self.assertFalse(list((output / 'intermediate_contigs').rglob('*.anchor-threaded.fa')))
        self.assertFalse(list((output / 'intermediate_contigs').rglob('*.anchor-graph-paths.tsv')))
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core"' in line]
        graphs = [args for args in commands if args[1] == 'seq2sdbg'
                  and '/flanking/' in args[args.index('--output_prefix') + 1]]
        self.assertEqual([int(args[args.index('-k') + 1]) for args in graphs], options['flanking_k_list'])
        flanking = output / 'intermediate_contigs/flanking'
        full_inputs = [flanking / 'k81.last-assembly.contigs.fa']
        full_inputs += [flanking / f'k{k}.contigs.fa' for k in options['flanking_k_list'][:-1]]
        self.assertEqual([args[args.index('--contig') + 1] for args in graphs],
                         list(map(str, full_inputs)))
        self.assertEqual(['--local_contig' in args for args in graphs], [True, True, True, True])
        self.assertEqual(graphs[0][graphs[0].index('--local_contig') + 1], str(flanking / 'k81.last-assembly.local.fa'))
        self.assertEqual(['--input_prefix' in args for args in graphs], [False, True, True, True])
        expected_references = [output / 'tmp/k61/k61.contig_ends.fa']
        expected_references += [output / f'tmp/extension/k{k}/k{k}.contig_ends.fa' for k in (21, 31)]
        expected_references.append(output / 'tmp/flanking/k81/k81.contig_ends.fa')
        mappings = [args for args in commands if args[1] == 'minimap2']
        self.assertEqual([args[args.index('-o') + 2] for args in mappings], list(map(str, expected_references)))
        self.assertEqual(len([args for args in commands if args[1] == 'endconsensus']), 4)
        locals_ = [args for args in commands if args[1] == 'local']
        iterations = [args for args in commands if args[1] == 'iterate']
        self.assertEqual(len(locals_), 4)
        scaffold_local = locals_.pop()
        self.assertEqual(scaffold_local[scaffold_local.index('-c') + 1], str(flanking / 'k141.contigs.fa'))
        self.assertEqual(scaffold_local[scaffold_local.index('-o') + 1], str(flanking / 'k141.scaffold.local.fa.tmp'))
        self.assertEqual(len(iterations), 3)
        for from_k, to_k, graph, local_command, iteration in zip((81, 101, 121), (101, 121, 141),
                                                                graphs[1:], locals_, iterations):
            path = flanking / f'k{from_k}.local.fa'
            self.assertEqual(graph[graph.index('--local_contig') + 1], str(path))
            self.assertEqual(local_command[local_command.index('-c') + 1], str(flanking / f'k{from_k}.contigs.fa'))
            self.assertEqual(local_command[local_command.index('-l') + 1], str(output / 'tmp/reads.lib'))
            self.assertEqual(local_command[local_command.index('--kmax') + 1], str(to_k))
            self.assertTrue(path.exists())
            self.assertTrue(Path(str(path) + '.info').exists())
            self.assertEqual(iteration[iteration.index('-k') + 1], str(from_k))
            self.assertEqual(iteration[iteration.index('-s') + 1], str(to_k - from_k))
            self.assertEqual(graph[graph.index('--input_prefix') + 1], iteration[iteration.index('-o') + 1])
            self.assertFalse((output / f'tmp/flanking/k{to_k}/flank_mapping').exists())
        self.assertTrue((output / 'tmp/flanking/k81/flank_mapping/consensus.json').exists())
        self.assertTrue((flanking / 'k81.last-assembly.local.fa').exists())

        # An older graph checkpoint must not silently skip the current graph build.
        state_path = output / 'checkpoints.native.json'
        state = json.loads(state_path.read_text())
        for from_k, to_k in ((81, 101), (101, 121), (121, 141)):
            self.assertIn(f'flanking/cut-out-last-graph-k{from_k}-to-k{to_k}-local-assembly-and-iterative', state)
        old_key = 'flanking/cut-out-graph-k41-to-k81'
        new_key = old_key + '-with-first-round-consensus'
        state[old_key] = state.pop(new_key)
        state_path.write_text(json.dumps(state))
        final = output / 'final.contigs.fa'
        before = final.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertEqual(final.read_bytes(), before)
        state = json.loads(state_path.read_text())
        self.assertIn(new_key, state)
        self.assertNotIn(old_key, state)
        resumed = (output / 'log').read_text()[len(log):]
        self.assertIn('Build cut-out flanking graph for k = 81', resumed)
        self.assertNotIn('Consensus local contigs for k = 41 -> 81', resumed)

    def test_skip_consensus_follows_first_flanking_k(self):
        output = self.assemble('flanking starts at 71', k_list=None, extra=[
            '--initial-k-list', '61', '--extension-k-list', '21,31,41', '--flanking-k-list', '71,81,101',
            '--no-debug-first-flanking-consensus'])
        flanking = output / 'intermediate_contigs/flanking'
        graph_dir = output / 'tmp/flanking'
        self.assertFalse((graph_dir / 'k71/flank_mapping').exists())
        self.assertFalse((flanking / 'k71.last-assembly.local.fa').exists())
        self.assertTrue((graph_dir / 'k81/flank_mapping/consensus.json').exists())
        self.assertTrue((flanking / 'k71.local.fa').exists())
        log = (output / 'log').read_text()
        self.assertIn('Skip alignment and consensus for flanking k = 71', log)
        self.assertNotIn('Skip alignment and consensus for flanking k = 81', log)
        self.assertIn('Consensus local contigs for k = 31 -> 41', log)
        self.assertIn('Consensus local contigs for k = 71 -> 81', log)
        self.assertNotIn('Consensus local contigs for k = 81 -> 101', log)
        self.assertIn('Local assembly for flanking k = 101 from k = 81', log)
        self.assertIn('Extract iterative edges from k = 81 to 101', log)
        commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                    if 'command ' in line and '["--core","seq2sdbg"' in line]
        graphs = [args for args in commands if str(graph_dir) in args[args.index('--output_prefix') + 1]]
        self.assertEqual([args[args.index('-k') + 1] for args in graphs], ['71', '81', '101'])
        self.assertEqual(['--local_contig' in args for args in graphs], [False, True, True])
        self.assertEqual(['--input_prefix' in args for args in graphs], [False, False, True])

    def test_high_flanking_iterative_edges_respect_no_local(self):
        for no_local, skip_first in ((False, False), (False, True), (True, False)):
            with self.subTest(no_local=no_local, skip_first=skip_first):
                extra = ['--initial-k-list', '81', '--flanking-k-list', '101,121']
                if no_local:
                    extra.append('--no-local')
                if skip_first:
                    extra.append('--no-debug-first-flanking-consensus')
                output = self.assemble(f'high flanking {no_local} {skip_first}', k_list=None, extra=extra)
                log = (output / 'log').read_text()
                self.assertEqual('Consensus local contigs for k = 81 -> 101' in log, not no_local and not skip_first)
                self.assertNotIn('Consensus local contigs for k = 101 -> 121', log)
                for from_k, to_k in ((81, 101), (101, 121)):
                    self.assertEqual(f'Local assembly for flanking k = {to_k} from k = {from_k}' in log,
                                     not no_local and (to_k != 101 or skip_first))
                    self.assertIn(f'Extract iterative edges from k = {from_k} to {to_k}', log)
                    self.assertTrue((output / f'tmp/flanking/k{to_k}/{to_k}.edges.info').exists())
                self.assertTrue(fasta(output / 'final.contigs.fa'))

    def test_continue_rebuilds_legacy_first_flanking_consensus(self):
        output = self.assemble('retired seed consensus', k_list=None, extra=[
            '--initial-k-list', '61', '--extension-k-list', '21,31,41', '--flanking-k-list', '81,101'])
        log = output / 'log'
        options_path = output / 'options.json'
        checkpoint_path = output / 'checkpoints.native.json'
        options = json.loads(options_path.read_text())
        self.assertFalse(options.pop('no_debug_first_flanking_consensus'))
        options['debug_first_flanking_consensus'] = True
        options_path.write_text(json.dumps(options))
        state = json.loads(checkpoint_path.read_text())
        key = 'flanking/cut-out-graph-k41-to-k81'
        state[key + '-with-debug-consensus'] = state.pop(key + '-with-first-round-consensus')
        checkpoint_path.write_text(json.dumps(state))
        local = output / 'intermediate_contigs/flanking/k81.last-assembly.local.fa'
        local.write_text('>legacy_consensus\nACGT\n')

        start = log.stat().st_size
        self.invoke(['--continue', '--no-debug-first-flanking-consensus', '-o', output])
        resumed = log.read_bytes()[start:].decode()
        self.assertIn('Reuse native checkpoint: extension/assemble-k41', resumed)
        self.assertIn('Build cut-out flanking graph for k = 81', resumed)
        self.assertIn('Assemble contigs from SdBG for k = 101', resumed)
        self.assertNotIn('Consensus local contigs for k = 41 -> 81', resumed)
        commands = [json.loads(line[line.index('["--core"'):]) for line in resumed.splitlines()
                    if 'command ' in line and '["--core","seq2sdbg"' in line]
        seed, = [args for args in commands if args[args.index('-k') + 1] == '81']
        self.assertNotIn('--local_contig', seed)
        self.assertTrue((output / 'done').exists())
        options = json.loads(options_path.read_text())
        self.assertNotIn('debug_first_flanking_consensus', options)
        self.assertTrue(options['no_debug_first_flanking_consensus'])
        state = json.loads(checkpoint_path.read_text())
        self.assertTrue(state[key + '-without-consensus'])
        self.assertNotIn(key + '-with-debug-consensus', state)
        start = log.stat().st_size
        self.invoke(['--continue', '-o', output])
        self.assertIn('Assembly already completed:', log.read_bytes()[start:].decode())


    def test_continue_overrides_resources_schedule_and_pruning(self):
        output = self.assemble('override saved settings', k_list=None, extra=[
            '--initial-k-list', '51', '--extension-k-list', '21,31', '--flanking-k-list', '61,101'])
        log, options = output / 'log', output / 'options.json'
        intermediate = output / 'intermediate_contigs'
        first = intermediate / 'k51.contigs.fa'
        extension = intermediate / 'extension/k31.contigs.fa'
        original_mtimes = (first.stat().st_mtime_ns, extension.stat().st_mtime_ns)

        def resume(*args):
            start = log.stat().st_size
            self.invoke(['--continue', '-o', output, *args])
            self.assertTrue((output / 'done').exists())
            return log.read_bytes()[start:].decode()

        self.assertIn('Assembly already completed:', resume('-t', '1', '-m', '1073741824'))
        saved = json.loads(options.read_text())
        self.assertEqual(saved['num_cpu_threads'], 1)
        self.assertEqual(saved['memory'], 1073741824)

        resumed = resume('--flanking-k-list', '61,101,121')
        self.assertIn('Reuse native checkpoint: extension/assemble-k31', resumed)
        self.assertIn('Assemble contigs from SdBG for k = 121', resumed)
        self.assertEqual((first.stat().st_mtime_ns, extension.stat().st_mtime_ns), original_mtimes)
        self.assertEqual(json.loads(options.read_text())['flanking_k_list'], [61, 101, 121])

        resumed = resume('--prune-depth', '1')
        self.assertIn('Reuse native checkpoint: count-k51', resumed)
        self.assertIn('Reuse native checkpoint: sequence-graph-k51', resumed)
        self.assertIn('Assemble contigs from SdBG for k = 51', resumed)
        self.assertNotIn('Recover completed native stage from outputs: assemble-reverse-reduction-k51', resumed)
        self.assertNotEqual(first.stat().st_mtime_ns, original_mtimes[0])
        commands = [json.loads(line[line.index('["--core"'):]) for line in resumed.splitlines()
                    if 'command ' in line and '["--core","assemble",' in line]
        self.assertTrue(commands)
        for args in commands:
            self.assertEqual(args[args.index('--min_depth') + 1], '1')
            self.assertEqual(args[args.index('-t') + 1], '1')
        self.assertEqual(json.loads(options.read_text())['prune_depth'], 1)

        before = options.read_bytes()
        result = self.invoke(['--continue', '-o', output, '-r', self.first], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Cannot change read libraries', result.stderr)
        self.assertEqual(options.read_bytes(), before)

    def test_continue_shared_k_list_replaces_saved_schedule(self):
        output = self.assemble('override shared k list', k_list=None, extra=[
            '--initial-k-list', '61', '--flanking-k-list', '61,81'])
        self.invoke(['--continue', '-o', output, '--k-list', '51,61,81', '--flanking-k-list', '71,81'])
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['initial_k_list'], [51])
        self.assertEqual(options['flanking_k_list'], [71, 81])
        self.assertTrue((output / 'intermediate_contigs/flanking/k81.contigs.fa').exists())

    def test_consensus_only_flanking_retains_backbone_and_ignores_stale_read_edges(self):
        output = self.assemble('consensus only flanking', k_list=None, extra=[
            '--initial-k-list', '21,29,39,59', '--flanking-k-list', '21,31,41,61,81,99'])
        options = json.loads((output / 'options.json').read_text())
        self.assertTrue(options['flanking_consensus_only'])
        def verify_commands():
            commands = [json.loads(line[line.index('["--core"'):])
                        for line in (output / 'log').read_text().splitlines()
                        if 'command ' in line and '["--core"' in line]
            self.assertFalse(any(args[1] == 'iterate' for args in commands))
            graphs = [args for args in commands if args[1] == 'seq2sdbg'
                      and '/flanking/' in args[args.index('--output_prefix') + 1]]
            self.assertGreaterEqual(len(graphs), 2)
            for args in graphs:
                self.assertNotIn('--input_prefix', args)
                i = options['flanking_k_list'].index(int(args[args.index('-k') + 1]))
                source = (output / 'intermediate_contigs/k21.contigs.fa' if i == 0 else
                          output / f"intermediate_contigs/flanking/k{options['flanking_k_list'][i - 1]}.contigs.fa")
                self.assertEqual(args[args.index('--contig') + 1], str(source))
                self.assertIn('--local_contig', args)
            self.assertTrue(any(args[args.index('-k') + 1] == '99' for args in graphs))
        verify_commands()
        self.assertFalse(list((output / 'tmp/flanking').rglob('*.edges.*')))
        # A restarted graph must not pick up old iterative edges even if present.
        prefix = output / 'tmp/flanking/k31/31'
        Path(str(prefix) + '.edges.0').write_bytes(b'not valid read-derived edges')
        Path(str(prefix) + '.edges.info').write_text('not valid edge metadata')
        Path(str(prefix) + '.sdbg_info').unlink()
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertTrue(json.loads((output / 'options.json').read_text())['flanking_consensus_only'])
        verify_commands()
        self.assertTrue(fasta(output / 'final.contigs.fa'))

    def test_flanking_read_edges_opt_in_and_legacy_resume(self):
        output = self.assemble('flanking read edges', k_list=None, extra=[
            '--initial-k-list', '51', '--flanking-k-list', '21,31', '--flanking-read-edges'])
        options_path = output / 'options.json'
        options = json.loads(options_path.read_text())
        self.assertFalse(options.pop('flanking_consensus_only'))
        options_path.write_text(json.dumps(options))
        stage = output / 'tmp/flanking/k31/31.edges.info'
        self.assertTrue(stage.exists())
        stage.unlink()
        (output / 'done').unlink()
        result = self.invoke(['--continue', '-o', output], check=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(stage.exists())
        self.assertFalse(json.loads(options_path.read_text())['flanking_consensus_only'])
        self.assertTrue(fasta(output / 'final.contigs.fa'))

    def test_end_anchors_restore_both_orientations_and_reject_ambiguous_joins(self):
        rng = random.Random(381)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        records = {name: dna(length) for name, length in [
            ('forward', 110), ('reverse', 108), ('short', 38), ('duplicated', 105),
            ('missing', 120), ('loop', 105)]}
        end, k = 24, 17
        def stitched(name):
            seq = records[name]
            return seq if len(seq) <= 2 * end else seq[:end] + seq[-end:]
        left, right = dna(7), dna(8)
        raw_records = [
            left + stitched('forward') + right,
            rc(left + stitched('reverse') + right),
            left + stitched('short') + right,
            left + stitched('duplicated'), stitched('duplicated') + right,
            left + stitched('loop') + right,
        ]
        original, raw, result = [self.root / name for name in ('anchor-original.fa', 'anchor-raw.fa', 'anchor-restored.fa')]
        original.write_text(''.join(f'>{name} flag={3 if name == "loop" else 0} multi=3 len={len(seq)}\n{seq}\n'
                                    for name, seq in records.items()))
        raw.write_text(''.join(f'>unitig{i}\n{seq}\n' for i, seq in enumerate(raw_records)))
        self.invoke(['--native-restore-anchors', original, raw, result, end, k, 1])
        expected_bytes = result.read_bytes()
        self.invoke(['--native-restore-anchors', original, raw, result, end, k, 4])
        self.assertEqual(result.read_bytes(), expected_bytes)
        restored = {header.split()[0][1:]: seq for header, seq in fasta(result).items()}
        for name in ('forward', 'reverse', 'short'):
            records[name] = left + records[name] + right
        self.assertEqual(restored, records)
        self.assertEqual(Path(str(result) + '.info').read_text().split(),
                         [str(len(records)), str(sum(map(len, records.values())))])

    def test_multi_anchor_restoration_inserts_full_contigs_and_bridges_once(self):
        rng = random.Random(676)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        end, k = 33, 31
        records = {name: dna(100) for name in
                   ('b', 'c', 'a', 'before', 'ambiguous', 'after', 'gap_left', 'gap_right',
                    'overlap_left', 'overlap_right')}
        records['overlap_right'] = records['overlap_left'][-17:] + records['overlap_right'][17:]
        def stitched(name):
            seq = records[name]
            return seq[:end] + seq[-end:]
        left, right, bridge = dna(8), dna(12), dna(9)
        unitigs = [
            left + stitched('a') + bridge + rc(stitched('b')) + stitched('c') + right,
            stitched('before') + stitched('ambiguous') + stitched('after'),
            rc(stitched('ambiguous')),
            stitched('gap_left') + 'N' + stitched('gap_right'),
            stitched('overlap_left') + stitched('overlap_right')[17:],
        ]
        original, raw, result = [self.root / name for name in ('chain-original.fa', 'chain-raw.fa', 'chain-restored.fa')]
        original.write_text(''.join(f'>{name} flag=0 multi=3 len={len(seq)}\n{seq}\n'
                                    for name, seq in records.items()))
        raw.write_text(''.join(f'>unitig{i}\n{seq}\n' for i, seq in enumerate(unitigs)))
        joined = left + records.pop('a') + bridge + rc(records['b']) + records.pop('c') + right
        records['b'] = joined
        for threads in (1, 8):
            self.invoke(['--native-restore-anchors', original, raw, result, end, k, threads])
            restored = fasta(result)
            self.assertEqual({header.split()[0][1:]: seq for header, seq in restored.items()}, records)
            self.assertEqual(next(iter(restored)), f'>b flag=0 multi=3 len={len(joined)}')
            self.assertEqual(Path(str(result) + '.info').read_text().split(),
                             [str(len(records)), str(sum(map(len, records.values())))])

    def test_packed_anchor_word_boundaries_and_global_uniqueness(self):
        rng = random.Random(728)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        original, raw, result = [self.root / name for name in
                                 ('packed-original.fa', 'packed-unitigs.fa', 'packed-restored.fa')]
        for k in (32, 141, 255):
            with self.subTest(k=k):
                end = max(k, 35)
                records = {name: dna(2 * end + 25) for name in ('unique', 'duplicate', 'same_seed')}
                def anchor(name):
                    return records[name][:end] + records[name][-end:]
                left, right = dna(3), dna(5)
                changed = anchor('same_seed')
                changed = changed[:-1] + ('A' if changed[-1] != 'A' else 'T')
                unitigs = [dna(25) + 'N' + left + anchor('unique') + right + 'N' + dna(7),
                           left + anchor('duplicate'),
                           left + changed + right]
                # Put the second placement in a later scan batch and on the opposite strand.
                unitigs += [dna(60) for _ in range(260)]
                unitigs += [(anchor('duplicate') + right).translate(str.maketrans('ACGT', 'TGCA'))[::-1]]
                original.write_text(''.join(f'>{name} flag=0 multi=3\n{seq}\n' for name, seq in records.items()))
                raw.write_text(''.join(f'>unitig{i}\n{seq}\n' for i, seq in enumerate(unitigs)))
                for threads in (1, 8):
                    self.invoke(['--native-restore-anchors', original, raw, result, end, k, threads])
                    restored = {header.split()[0][1:]: seq for header, seq in fasta(result).items()}
                    self.assertEqual(restored, dict(records, unique=left + records['unique'] + right))

    def test_short_seeds_count_substitutions_and_report_partial_anchors(self):
        rng = random.Random(1570)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        records = {name: dna(120) for name in ('forward', 'reverse', 'fragment', 'terminal', 'tied', 'missing')}

        def mutated(name, *positions):
            seq = list(records[name][:40] + records[name][-40:])
            for pos in positions:
                seq[pos] = 'C' if seq[pos] == 'A' else 'A'
            return ''.join(seq)

        left, right = dna(9), dna(13)
        unitigs = [left + mutated('forward', 27, 44) + right,
                   rc(left + mutated('reverse', 27, 44) + right),
                   mutated('fragment', 27)[12:54],
                   left + mutated('terminal', 4) + right,
                   left + mutated('tied', 27), mutated('tied', 27) + right]
        original, raw, result, report = [self.root / ('short-seeds' + suffix) for suffix in
                                          ('-source.fa', '-unitigs.fa', '-restored.fa', '.tsv')]
        original.write_text(''.join(f'>{name} flag=0 multi=3\n{seq}\n' for name, seq in records.items()))
        raw.write_text(''.join(f'>unitig{i}\n{seq}\n' for i, seq in enumerate(unitigs)))
        args = ['--native-restore-anchors', original, raw, result, 40, 21]
        for threads, tolerance in ((1, 0), (4, 1), (1, 2), (8, 2)):
            self.invoke(args + [threads, tolerance, report])
            expected = dict(records)
            if tolerance == 2:
                for name in ('forward', 'reverse'):
                    expected[name] = left + records[name] + right
            self.assertEqual({h.split()[0][1:]: s for h, s in fasta(result).items()}, expected)
            with report.open() as source:
                hits = {row['source_contig']: row for row in csv.DictReader(source, delimiter='\t')}
            for name, kind, aligned, mm, unaligned in [
                ('forward', 'full', '80', '2', '0'), ('reverse', 'full', '80', '2', '0'),
                ('fragment', 'fragment', '42', '1', '38'), ('terminal', 'full', '80', '1', '0'),
                ('missing', 'no_hit', '0', '.', '80'),
            ]:
                self.assertEqual(tuple(hits[name][key] for key in ('match', 'aligned_nt', 'mismatches', 'unaligned_nt')),
                                 (kind, aligned, mm, unaligned))
            self.assertEqual(hits['reverse']['strand'], '-')

    def test_cleaned_graph_anchor_paths_cross_branches_and_reject_pruned_edges(self):
        rng = random.Random(1275)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        left, middle, right = dna(30), dna(20), dna(30)
        other = dna(20)
        other = ('C' if middle[0] == 'A' else 'A') + other[1:-1] + ('C' if middle[-1] == 'A' else 'A')
        tip = left + next(b for b in 'ACGT' if b not in (middle[0], other[0])) + dna(5)
        stitched = left + middle + right
        original = stitched[:40] + dna(30) + stitched[40:]
        left_flank, right_flank = dna(9), dna(11)
        cycle = dna(37)
        inputs = self.root / 'graph path inputs.fa'
        records = [left_flank + stitched + right_flank + base + dna(22) for base in ('A', 'C')]
        records += [left + other + right, tip, cycle + cycle[:21]]
        inputs.write_text(''.join(f'>input{i} flag=0 multi=10\n{s}\n' for i, s in enumerate(records)))
        Path(str(inputs) + '.info').write_text(f'{len(records)} {sum(map(len, records))}\n')
        graph = self.root / 'graph path sdbg'
        self.invoke(['--core', 'seq2sdbg', '--contig', inputs, '--output_prefix', graph,
                     '--host_mem', 200000000, '--num_cpu_threads', 2, '-k', 21, '--kmer_from', 21])

        queries = self.root / 'graph path queries.fa'
        queries.write_text(f'>forward\n{original}\n>reverse\n{rc(original)}\n>tip\n{tip}\n'
                           f'>absent\n{dna(40)}\n>short\n{left[:21]}\n'
                           f'>ambiguous\n{left}N\n>loop flag=3\n{stitched}\n'
                           f'>cycle_path\n{cycle[:31]}\n')
        report = self.root / 'graph path hits.tsv'
        threaded = self.root / 'threaded graph paths.fa'
        args = ['--core', 'assemble', '-s', graph, '-o', self.root / 'graph path unitigs',
                '--prune_level', 0, '--bubble_level', 0, '--disconnect_ratio', 0,
                '--anchor_source', queries, '--anchor_end_length', 40, '--anchor_path_report', report]

        self.invoke(args + ['-t', 1, '--max_tip_len', 0])
        with report.open() as source:
            hits = {row['source_contig']: row for row in csv.DictReader(source, delimiter='\t')}
        self.assertEqual(hits['tip']['match'], 'full')
        self.assertFalse(threaded.exists())
        args += ['--anchor_threaded_contigs', threaded]
        self.invoke(args + ['-t', 1, '--max_tip_len', 8])
        cleaned = report.read_bytes()
        threaded_bytes = threaded.read_bytes()
        self.invoke(args + ['-t', 8, '--max_tip_len', 8])
        self.assertEqual(report.read_bytes(), cleaned)
        self.assertEqual(threaded.read_bytes(), threaded_bytes)
        with report.open() as source:
            hits = {row['source_contig']: row for row in csv.DictReader(source, delimiter='\t')}
        for name in ('forward', 'reverse'):
            self.assertEqual(tuple(hits[name][k] for k in ('match', 'matched_prefix_nt', 'branch_crossings')),
                             ('full', '80', '2'))
        self.assertEqual(hits['tip']['match'], 'missing')
        self.assertEqual(hits['tip']['matched_prefix_nt'], '30')
        self.assertEqual(hits['absent']['matched_prefix_nt'], '0')
        self.assertEqual(hits['short']['match'], 'too_short')
        self.assertEqual(hits['ambiguous']['match'], 'non_acgt')
        self.assertEqual(hits['loop']['match'], 'circular')
        paths = {h.split()[0]: (h, s) for h, s in fasta(threaded).items()}
        self.assertEqual(set(paths), {'>forward', '>reverse', '>cycle_path'})
        expected = left_flank + stitched + right_flank
        self.assertEqual(paths['>forward'][1], expected)
        self.assertEqual(paths['>reverse'][1], rc(expected))
        self.assertIn('left_extension=9 right_extension=11', paths['>forward'][0])
        self.assertIn('left_extension=11 right_extension=9', paths['>reverse'][0])
        self.assertEqual(len(paths['>cycle_path'][1]), 37 + 21)
        self.assertTrue(paths['>cycle_path'][1].endswith(cycle[:31]))

        queries.write_text(f'>forward flag=0 multi=10 len={len(original)}\n{original}\n')
        self.invoke(args + ['-t', 8, '--max_tip_len', 8])
        restored = self.root / 'restored graph path.fa'
        self.invoke(['--native-restore-anchors', queries, threaded, restored, 40, 21, 8])
        self.assertEqual(list(fasta(restored).values()), [left_flank + original + right_flank])

    def test_reduction_excludes_unanchored_unitigs_even_if_they_survive_assembly(self):
        isolated = ''.join(random.Random(5540).choices('ACGT', k=48))
        reads = self.root / 'standalone reduction input.fa'
        reads.write_text(''.join(f'>r{i}\n{seq}\n' for i, seq in
                                 enumerate(self.merged + [isolated] * 4)))
        output = self.assemble('standalone reduction output', reads=['-r', reads],
                               explicit_merge=False, k_list=None,
                               extra=['--initial-k-list', '31,41,51', '--flanking-k-list', '31',
                                      '--initial-end-anchors', '--no-anchor-graph-thread',
                                      '--no-local', '--max-tip-len', '0'])
        self.assertFalse((output / 'intermediate_contigs/k41.anchor-threaded.fa').exists())
        self.assertFalse((output / 'intermediate_contigs/k41.anchor-graph-paths.tsv').exists())
        seqs = (isolated, isolated.translate(str.maketrans('ACGT', 'TGCA'))[::-1])
        raw = fasta(output / 'tmp/k41/assembly_graph/41.anchor-unitigs.contigs.fa')
        self.assertTrue(any(s in seqs for s in raw.values()))
        for k in (41, 31):
            records = fasta(output / f'intermediate_contigs/k{k}.contigs.fa')
            self.assertFalse(any(s in seqs for s in records.values()))

        checkpoints = output / 'checkpoints.native.json'
        state = json.loads(checkpoints.read_text())
        state['restore-reduction-unitigs-k41'] = state.pop('restore-reduction-anchors-only-k41')
        checkpoints.write_text(json.dumps(state))
        k41 = output / 'intermediate_contigs/k41.contigs.fa'
        with k41.open('a') as contigs:
            contigs.write(f'>reduced_k41_0 flag=1 multi=4.0000 len=48\n{isolated}\n')
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertFalse(any(s in seqs for s in fasta(k41).values()))
        self.assertIn('restore-reduction-anchors-only-k41', json.loads(checkpoints.read_text()))

    def test_mixed_flanking_restore_routes_whole_and_stitched_anchors(self):
        rng = random.Random(8127)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        short, boundary, long = dna(579), dna(580), dna(581)
        stitched = long[:290] + long[-290:]
        left, right = dna(7), dna(10)
        source, threaded, raw, restored, report = [self.root / ('mix-' + suffix) for suffix in
                                                   ('source.fa', 'threaded.fa', 'raw.fa', 'restored.fa', 'hits.tsv')]
        source.write_text(f'>short\n{short}\n>boundary\n{boundary}\n>long\n{long}\n')
        raw.write_text(f'>raw_short\n{left + short + right + stitched}\n'
                       f'>raw_boundary\n{left + boundary + right}\n')
        threaded.write_text(f'>threaded_long\n{right + stitched + left}\n'
                            f'>threaded_short\n{short}\n>threaded_boundary\n{boundary}\n')
        for mismatches in (0, 1):
            self.invoke(['--native-restore-anchors', source, threaded, restored, 290, 21, 4, mismatches, report, raw])
            self.assertEqual({h.split()[0]: s for h, s in fasta(restored).items()},
                             {'>short': left + short + right, '>boundary': left + boundary + right,
                              '>long': right + long + left})
            with report.open() as hits:
                matches = {r['source_contig']: r['unitig'] for r in csv.DictReader(hits, delimiter='\t')
                           if r['match'] == 'full'}
            self.assertEqual(matches, {'short': 'raw_short', 'boundary': 'raw_boundary', 'long': 'threaded_long'})

    def test_threaded_restoration_prefers_owned_path_over_nested_copies(self):
        rng = random.Random(52124)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        names = ('nested', 'divergent', 'beyond', 'repeat', 'unowned')
        originals = {name: dna(120) for name in names}
        anchors = {name: seq[:40] + seq[-40:] for name, seq in originals.items()}
        left, right = dna(6), dna(9)
        owned = {name: left + seq + right for name, seq in anchors.items()}
        records = [('nested_copy', owned['nested'] + 'AGT'),
                   ('nested_left', 'TGA' + owned['nested']),
                   ('nested_reverse', rc('TGA' + owned['nested'] + 'AGT')),
                   ('divergent_copy', left + anchors['divergent'] + ('A' if right[0] != 'A' else 'C') + right[1:]),
                   ('beyond_copy_a', owned['beyond'] + 'A'),
                   ('beyond_copy_c', owned['beyond'] + 'C'),
                   ('unowned_duplicate', owned['unowned'])]
        for name in names:
            header = name + ' anchor_nt=80 left_extension=6' if name != 'unowned' else name
            seq = owned[name] + anchors[name] if name == 'repeat' else owned[name]
            records.append((header, seq))
        source, threaded, raw, restored = [self.root / ('nested-' + name + '.fa') for name in
                                           ('source', 'threaded', 'raw', 'restored')]
        source.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in originals.items()))
        threaded.write_text(''.join(f'>{header}\n{seq}\n' for header, seq in records))
        raw.write_text('')
        for threads, mismatches in ((1, -1), (8, -1), (4, 1)):
            self.invoke(['--native-restore-anchors', source, threaded, restored, 40, 21, threads, mismatches, '', raw])
            self.assertEqual({h.split()[0][1:]: seq for h, seq in fasta(restored).items()},
                             dict(originals, nested=left + originals['nested'] + right))

    def test_best_hits_restore_multiple_anchors_and_keep_overlap_loser(self):
        rng = random.Random(87654)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        anchors = {name: dna(80) for name in ('a', 'b', 'c', 'd', 'e', 'missing')}
        anchors['e'] = anchors['d'][-30:] + anchors['e'][30:]
        originals = {name: seq[:40] + dna(35) + seq[40:] for name, seq in anchors.items()}
        flank, bridge = dna(6), dna(11)
        records = [('alternative_a', anchors['a'] + dna(21)),
                   ('alternative_b', dna(12) + rc(anchors['b'])),
                   ('chain', flank + anchors['a'] + bridge + rc(anchors['b']) + anchors['c'] + flank),
                   ('overlap', anchors['d'] + anchors['e'][30:])]
        source, unitigs, result, report = [self.root / ('best-' + name) for name in
                                            ('source.fa', 'raw.fa', 'result.fa', 'matches.tsv')]
        source.write_text(''.join(f'>{name} flag=0\n{seq}\n' for name, seq in originals.items()))
        expected = {'>a': flank + originals['a'] + bridge + rc(originals['b']) + originals['c'] + flank,
                    '>d': originals['d'] + anchors['e'][30:40], '>e': originals['e'],
                    '>missing': originals['missing']}
        for threads, rows in ((1, records), (8, reversed(records))):
            unitigs.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in rows))
            self.invoke(['--native-restore-anchors', source, unitigs, result, 40, 21, threads, 0, report, '', 'best'])
            self.assertEqual({h.split()[0]: seq for h, seq in fasta(result).items()}, expected)
            with report.open() as file:
                full = {r['source_contig']: r['unitig'] for r in csv.DictReader(file, delimiter='\t')
                        if r['match'] == 'full'}
            self.assertEqual([full[name] for name in ('a', 'b', 'c')], ['chain'] * 3)

    def test_gapped_anchor_best_identity_and_cutoff(self):
        rng = random.Random(15147)
        dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
        rc = lambda seq: seq.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        def substitute(seq, positions):
            seq = list(seq)
            for p in positions:
                seq[p] = 'A' if seq[p] != 'A' else 'C'
            return ''.join(seq)

        anchor = dna(80)
        original = anchor[:40] + dna(40) + anchor[40:]
        left, right = dna(8), dna(12)
        strong = substitute(anchor, range(14, 66, 6))
        strong = strong[:40] + 'GGG' + strong[40:]
        weak = substitute(anchor, range(9, 72, 2))
        source, targets, restored, report = [self.root / ('gapped-' + name) for name in
                                             ('source.fa', 'raw.fa', 'restored.fa', 'hits.tsv')]
        source.write_text(f'>original\n{original}\n')
        targets.write_text(f'>weak\n{left + weak + right}\n>strong\n{rc(left + strong + right)}\n')
        args = ['--native-restore-anchors', source, targets, restored, 40, 21]
        for threads in (1, 8):
            self.invoke(args + [threads, -1, report, '', 'best', 30])
            with report.open() as matches:
                hit = next(csv.DictReader(matches, delimiter='\t'))
            self.assertEqual(hit['unitig'], 'strong')
            self.assertEqual(hit['strand'], '-')
            self.assertEqual(hit['target_span_nt'], '83')
            self.assertGreaterEqual(int(hit['gap_nt']), 3)
            self.assertGreater(float(hit['identity_pct']), 80)
            self.assertEqual(list(fasta(restored).values()), [left + original + right])

        low_identity = 'A' * 80
        source.write_text(f'>low_identity\n{low_identity}\n')
        targets.write_text('>low\n' + 'A' * 28 + 'C' * 52 + '\n')
        for threshold in (30, 36):
            self.invoke(args + [1, -1, report, '', 'best', threshold])
            with report.open() as matches:
                hit = next(csv.DictReader(matches, delimiter='\t'))
            self.assertEqual(hit['match'], 'full' if threshold == 30 else 'no_hit')
            self.assertEqual(hit['identity_pct'], '35' if threshold == 30 else '.')

    def test_gapped_anchor_option_writes_flanking_alignment_report(self):
        output = self.assemble('gapped flanking', extra=['--flanking-stitched-anchors', '--anchor-min-identity', '30'],
                               k_list='21,39')
        self.assertEqual(json.loads((output / 'options.json').read_text())['anchor_min_identity'], 30)
        report = output / 'intermediate_contigs/flanking/k21.anchor-alignments.tsv'
        with report.open() as source:
            self.assertIn('identity_pct', next(csv.DictReader(source, delimiter='\t')))
        self.assertTrue(fasta(output / 'final.contigs.fa'))

    def test_end_anchor_flanking_preserves_original_contigs_and_uses_configured_edges(self):
        for consensus_only in (False, True):
            extra = ['--initial-k-list', '31,41,51', '--flanking-k-list', '21,31,51,91,131,141',
                     '--flanking-stitched-anchors']
            if consensus_only:
                extra += ['--flanking-consensus-only', '--anchor-max-mismatches', '0', '--anchor-graph-thread']
            else:
                extra += ['--anchor-graph-report', '--flanking-read-edges']
            output = self.assemble('end anchors ' + str(consensus_only), extra=extra, k_list=None)
            options = json.loads((output / 'options.json').read_text())
            self.assertTrue(options['flanking_stitched_anchors'])
            self.assertEqual(options['anchor_max_mismatches'], 0 if consensus_only else -1)
            self.assertEqual(options['anchor_graph_thread'], consensus_only)
            original = fasta(output / 'intermediate_contigs/k31.contigs.fa')
            anchors = fasta(output / 'tmp/flanking/k21/21.anchors.fa')
            self.assertCountEqual(anchors.values(), [s if len(s) <= 580 else s[:290] + s[-290:]
                                                      for header, s in original.items() if 'flag=3' not in header])
            previous = {h.split()[0]: s for h, s in original.items()}
            for k in (21, 31, 51, 91, 131, 141):
                report = output / f'intermediate_contigs/flanking/k{k}.anchor-matches.tsv'
                self.assertEqual(report.exists(), consensus_only)
                graph_report = output / f'intermediate_contigs/flanking/k{k}.anchor-graph-paths.tsv'
                self.assertTrue(graph_report.exists())
                threaded = output / f'intermediate_contigs/flanking/k{k}.anchor-threaded.fa'
                self.assertEqual(threaded.exists(), consensus_only)
                restored = {h.split()[0]: s for h, s in
                            fasta(output / f'intermediate_contigs/flanking/k{k}.contigs.fa').items()}
                self.assertLessEqual(set(restored), set(previous))
                self.assertTrue(all(any(s in new or
                                        s.translate(str.maketrans('ACGT', 'TGCA'))[::-1] in new
                                        for new in restored.values()) for s in previous.values()))
                previous = restored
            self.assertEqual((output / 'tmp/flanking/k31/31.edges.info').exists(), not consensus_only)
            self.assertTrue(fasta(output / 'final.contigs.fa'))
            state = json.loads((output / 'checkpoints.native.json').read_text())
            stage = 'restore-mixed-flanking-anchors-v2-k21' if consensus_only else 'restore-best-hit-flanking-anchors-k21'
            self.assertTrue(any(key.endswith(stage) for key in state))
            if consensus_only:
                expected = output / 'expected threaded k21.fa'
                self.invoke(['--native-restore-anchors', output / 'intermediate_contigs/k31.contigs.fa',
                             output / 'intermediate_contigs/flanking/k21.anchor-threaded.fa', expected,
                             290, 21, 2, -1, '', output / 'tmp/flanking/k21/21.anchor-unitigs.contigs.fa'])
                self.assertEqual((output / 'intermediate_contigs/flanking/k21.contigs.fa').read_bytes(),
                                 expected.read_bytes())
            else:
                expected = output / 'expected best hit k21.fa'
                self.invoke(['--native-restore-anchors', output / 'intermediate_contigs/k31.contigs.fa',
                             output / 'tmp/flanking/k21/21.anchor-unitigs.contigs.fa', expected,
                             290, 21, 2, -1, '', '', 'best'])
                self.assertEqual((output / 'intermediate_contigs/flanking/k21.contigs.fa').read_bytes(),
                                 expected.read_bytes())
            (output / 'done').unlink()
            (output / 'final.contigs.fa').unlink()
            if consensus_only:
                threaded.unlink()
            self.invoke(['--continue', '-o', output])
            self.assertTrue((output / 'done').exists())
            self.assertTrue(graph_report.exists())
            self.assertEqual(threaded.exists(), consensus_only)

    def test_flanking_cut_outs_pool_at_penultimate_k_then_use_its_assembly(self):
        for consensus_only in (False, True):
            with self.subTest(consensus_only=consensus_only):
                extra = ['--initial-k-list', '51', '--flanking-k-list', '21,31,51,71', '--flanking-end-anchors']
                if not consensus_only:
                    extra.append('--flanking-read-edges')
                output = self.assemble(f'cut out flanking {consensus_only}', extra=extra, k_list=None)
                reduction = output / 'intermediate_contigs/k51'
                flanking = output / 'intermediate_contigs/flanking'
                archive_paths, backbone_paths, local_paths, earlier = [], [], [], []
                for prefix, consensus in (
                        (reduction, output / 'tmp/flanking/k21/seed/k21.contig_ends.extended.fa'),
                        (flanking / 'k21', output / 'tmp/flanking/k21/k21.contig_ends.extended.fa')):
                    source = fasta(prefix.with_suffix('.contigs.fa'))
                    earlier.append(source)
                    archive_path = prefix.with_suffix('.cut-out.contigs.fa')
                    archive_paths.append(archive_path)
                    archive = fasta(archive_path)
                    self.assertEqual(archive, {h: s for h, s in source.items() if len(s) > 580})

                    backbone_path = prefix.with_suffix('.end-contigs.fa')
                    backbone_paths.append(backbone_path)
                    backbone = fasta(backbone_path)
                    local_path = prefix.with_suffix('.local.fa')
                    outputs = [(archive_path, archive), (backbone_path, backbone)]
                    local_paths.append(local_path)
                    outputs.append((local_path, fasta(local_path)))
                    self.assertEqual(local_path.read_bytes(), consensus.read_bytes())
                    self.assertEqual(Path(str(local_path) + '.info').read_bytes(),
                                     Path(str(consensus) + '.info').read_bytes())
                    expected = [s for s in source.values() if len(s) <= 580]
                    expected += [end for s in archive.values() for end in (s[:290], s[-290:])]
                    self.assertCountEqual(backbone.values(), expected)
                    self.assertEqual(len({h.split()[0] for h in backbone}), len(backbone))
                    for path, records in outputs:
                        self.assertEqual(Path(str(path) + '.info').read_text(),
                                         f'{len(records)} {sum(map(len, records.values()))}\n')
                self.assertTrue(fasta(archive_paths[0]))
                self.assertTrue(any(len(s) <= 580 for s in earlier[1].values()))

                latest = fasta(flanking / 'k31.contigs.fa')
                combined_path = flanking / 'k51.last-assembly.contigs.fa'
                combined = fasta(combined_path)
                expected = {h.split()[0]: s for h, s in latest.items()}
                for index, source in enumerate(earlier, 1):
                    expected.update({f'>prior_{index}|{h[1:].split()[0]}': s for h, s in source.items()})
                self.assertEqual({h.split()[0]: s for h, s in combined.items()}, expected)

                penultimate = flanking / 'k51.contigs.fa'
                pooled_local = flanking / 'k51.last-assembly.local.fa'
                final_local = flanking / 'k51.local.fa'
                pooled_ends = output / 'tmp/flanking/k51/k51.contig_ends.fa'
                final_ends = output / 'tmp/flanking/k71/k71.contig_ends.fa'
                for records, ends_path, local_path in (
                        (combined, pooled_ends, pooled_local), (fasta(penultimate), final_ends, final_local)):
                    expected_ends = {}
                    for header, seq in records.items():
                        name = header.split()[0]
                        if len(seq) < 580:
                            expected_ends[name] = seq
                        else:
                            expected_ends.update({name + '|start': seq[:290], name + '|end': seq[-290:]})
                    self.assertEqual({h.split()[0]: s for h, s in fasta(ends_path).items()}, expected_ends)
                    self.assertEqual(local_path.read_bytes(), ends_path.with_suffix('.extended.fa').read_bytes())
                self.assertFalse((flanking / 'k71.last-assembly.contigs.fa').exists())

                log = (output / 'log').read_text()
                commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                            if 'command ' in line and '["--core"' in line]
                graphs = [args for args in commands if args[1] == 'seq2sdbg' and
                          '/tmp/flanking/' in args[args.index('--output_prefix') + 1]]
                self.assertEqual(len(graphs), 4)
                backbone_paths += [combined_path, penultimate]
                local_paths += [pooled_local, final_local]
                for args, backbone_path, local_path in zip(graphs, backbone_paths, local_paths):
                    self.assertEqual(args[args.index('--contig') + 1], str(backbone_path))
                    self.assertEqual(args[args.index('--local_contig') + 1], str(local_path))
                self.assertEqual(['--input_prefix' in args for args in graphs],
                                 [False] + [not consensus_only] * 3)
                iteration_inputs = [args[args.index('-c') + 1] for args in commands if args[1] == 'iterate']
                self.assertEqual(iteration_inputs, [] if consensus_only else list(map(str, backbone_paths[1:])))
                for ends_path in (pooled_ends, final_ends):
                    self.assertTrue(any(args[1] == 'minimap2' and str(ends_path) in args for args in commands))
                self.assertTrue(fasta(output / 'final.contigs.fa'))

                if consensus_only:
                    (output / 'done').unlink()
                    saved = archive_paths[0].read_bytes()
                    archive_paths[0].unlink()
                    self.invoke(['--continue', '-o', output])
                    self.assertEqual(archive_paths[0].read_bytes(), saved)
                    # Parallel reassembly can change IDs without changing the pool's sequences.
                    self.assertCountEqual(fasta(combined_path).values(), combined.values())

    def test_flanking_cut_outs_with_one_or_two_k_values(self):
        for ks in ('21', '21,31'):
            with self.subTest(ks=ks):
                output = self.assemble(f'short cut out {ks}', k_list=None, extra=[
                    '--initial-k-list', '51', '--flanking-k-list', ks,
                    '--flanking-end-anchors', '--no-local', '--flanking-consensus-only'])
                flanking = output / 'intermediate_contigs/flanking'
                pooled = flanking / 'k21.last-assembly.contigs.fa'
                self.assertEqual(fasta(pooled), fasta(output / 'intermediate_contigs/k51.contigs.fa'))
                log = (output / 'log').read_text()
                graphs = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                          if '["--core","seq2sdbg"' in line and '/tmp/flanking/' in line]
                expected = [pooled] + ([flanking / 'k21.contigs.fa'] if ',' in ks else [])
                self.assertEqual([args[args.index('--contig') + 1] for args in graphs], list(map(str, expected)))
                self.assertTrue(all('--local_contig' not in args for args in graphs))

    def test_initial_end_anchors_restore_contigs_and_seed_either_flanking_mode(self):
        complement = str.maketrans('ACGT', 'TGCA')
        for anchored_flanking in (False, True):
            extra = ['--initial-k-list', '21,31,41,51', '--flanking-k-list', '21,31',
                     '--initial-end-anchors', '--anchor-graph-thread']
            if anchored_flanking:
                extra += ['--flanking-stitched-anchors', '--flanking-consensus-only']
            output = self.assemble('reduction anchors ' + str(anchored_flanking), extra=extra, k_list=None)
            self.assertTrue(json.loads((output / 'options.json').read_text())['initial_end_anchors'])
            log = (output / 'log').read_text()
            commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                        if 'command ' in line and '["--core"' in line]
            graphs = [args for args in commands if args[1] == 'seq2sdbg']
            self.assertNotIn('--input_prefix', graphs[0])
            self.assertEqual(graphs[0][graphs[0].index('--contig-weights') + 1],
                             str(output / 'tmp/k51/read_count/51.read-unitigs.fa.weights'))
            previous = list(fasta(output / 'intermediate_contigs/k51.contigs.fa').values())
            for args, k, source_k in zip(graphs[1:4], (41, 31, 21), (51, 41, 31)):
                self.assertEqual(args[args.index('--input_prefix') + 1], str(output / f'tmp/k{k}/reduced_edges/{k}'))
                self.assertEqual(args[args.index('--kmer_from') + 1], str(source_k))
                anchor_file = output / f'tmp/k{k}/assembly_graph/{k}.anchors.fa'
                self.assertEqual(args[args.index('--contig') + 1], str(anchor_file))
                self.assertTrue(all(len(s) <= 200 for s in fasta(anchor_file).values()))
                self.assertNotIn('--bubble', args)
                self.assertNotIn('--local_contig', args)
                restored = list(fasta(output / f'intermediate_contigs/k{k}.contigs.fa').values())
                self.assertTrue((output / f'intermediate_contigs/k{k}.anchor-graph-paths.tsv').exists())
                self.assertTrue((output / f'intermediate_contigs/k{k}.anchor-threaded.fa').exists())
                for seq in previous:
                    reverse = seq.translate(complement)[::-1]
                    self.assertTrue(any(seq in existing or reverse in existing for existing in restored))
                previous = restored
            self.assertEqual((output / 'intermediate_contigs/k21.bubble_seq.fa').read_text(), '')
            seed = graphs[4]
            self.assertEqual(seed[seed.index('--contig') + 1], str(output / (
                             'tmp/flanking/k21/21.anchors.fa' if anchored_flanking else
                             'intermediate_contigs/k21.contigs.fa')))
            self.assertTrue(fasta(output / 'final.contigs.fa'))
            (output / 'done').unlink()
            (output / 'final.contigs.fa').unlink()
            self.invoke(['--continue', '-o', output])
            self.assertIn('Reuse native checkpoint: restore-reduction-anchors-only-k21',
                          (output / 'log').read_text())

    def test_old_consensus_checkpoint_invalidates_mapping_and_downstream_stages(self):
        output = self.assemble('consensus upgrade')
        checkpoint = output / 'checkpoints.native.json'
        state = json.loads(checkpoint.read_text())
        prefix = 'consensus-local-read-support-primary-580-all-flash-v10-k'
        old_prefix = 'consensus-local-read-support-primary-580-all-flash-v9-k'
        for key in list(state):
            if prefix in key:
                state[key.replace(prefix, old_prefix)] = state.pop(key)
        checkpoint.write_text(json.dumps(state))
        mapping = output / 'tmp/flanking/k21/flank_mapping'
        marker = mapping / 'mapping.json'
        cached = json.loads(marker.read_text())
        del cached['configuration']['reference_order']
        marker.write_text(json.dumps(cached))
        (mapping / 'reads.sam').write_text('stale alignment from an unsorted reference')
        (output / 'done').unlink()
        (output / 'final.contigs.fa').unlink()
        self.invoke(['--continue', '-o', output])
        self.assertTrue((output / 'done').exists())
        self.assertIn('--secondary=no', json.loads(marker.read_text())['configuration']['parameters'])
        self.assertIn('--sam-outward-only', json.loads(marker.read_text())['configuration']['parameters'])
        self.assertEqual(json.loads(marker.read_text())['configuration']['reference_order'], 'sequence-end-header-v1')
        self.assertTrue((mapping / 'reads.sam').read_text().startswith('@'))
        self.assertEqual(json.loads((mapping / 'consensus.json').read_text())['algorithm'],
                         'outward-plurality-read-support-primary-580-all-flash-v10')
        state = json.loads(checkpoint.read_text())
        self.assertTrue(any(prefix in key for key in state))
        self.assertFalse(any(old_prefix in key for key in state))

    def test_native_contig_ends_split_at_580_bases(self):
        output = self.assemble('native ends threshold', extra=['--flanking-consensus-only'])
        rng = random.Random(9183)
        sequences = {n: ''.join(rng.choice('ACGT') for _ in range(n)) for n in (289, 290, 291, 579, 580, 581)}
        source = output / 'intermediate_contigs/flanking/k21.contigs.fa'
        source.write_text('\n'.join(f'>boundary_{n} flag=0 multi=5 len={n}\n{seq[:100]}\n{seq[100:]}'
                                    for n, seq in sequences.items()))
        Path(str(source) + '.info').write_text('{} {}\n'.format(len(sequences), sum(sequences)))
        checkpoint = output / 'checkpoints.native.json'
        state = json.loads(checkpoint.read_text())
        state = {key: value for key, value in state.items() if not key.startswith('flanking/consensus-local-')}
        checkpoint.write_text(json.dumps(state))
        (output / 'done').unlink()
        (output / 'final.contigs.fa').unlink()
        self.invoke(['--continue', '-o', output])
        actual = {header[1:].split()[0]: seq
                  for header, seq in fasta(output / 'tmp/flanking/k21/k21.contig_ends.fa').items()}
        expected = {}
        for n, seq in sequences.items():
            if n < 580:
                expected['boundary_' + str(n)] = seq
            else:
                expected['boundary_' + str(n) + '|start'] = seq[:290]
                expected['boundary_' + str(n) + '|end'] = seq[-290:]
        self.assertEqual(actual, expected)

        reference = output / 'tmp/flanking/k21/k21.contig_ends.fa'
        before = reference.read_bytes()
        source.write_text('ACGT\n')
        checkpoint.write_text(json.dumps({key: value for key, value in json.loads(checkpoint.read_text()).items()
                                          if not key.startswith('flanking/consensus-local-')}))
        (output / 'done').unlink()
        failed = self.invoke(['--continue', '-o', output], check=False)
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn('FASTA sequence without header', failed.stderr)
        self.assertEqual(reference.read_bytes(), before)
        self.assertFalse(Path(str(reference) + '.tmp').exists())

    def test_contig_end_mapping_failure_preserves_resume_state(self):
        output = self.assemble('blocked mapping', k_list=None, extra=[
            '--initial-k-list', '51', '--flanking-k-list', '21,31'])
        mapping = output / 'tmp/flanking/k21/flank_mapping'
        sam = mapping / 'reads.sam'
        manifest = mapping / 'mapping.json'
        blocker = mapping / 'reads.sam.tmp'
        sam.unlink()
        blocker.mkdir()
        (output / 'done').unlink()
        local = output / 'intermediate_contigs/flanking/k21.local.fa'
        local.unlink()
        failed = self.invoke(['--continue', '-o', output], check=False)
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn('Map assembly reads to k = 21 contig ends', failed.stderr)
        self.assertFalse(sam.exists())
        self.assertFalse(manifest.exists())
        self.assertFalse((output / 'done').exists())
        if blocker.exists():
            blocker.rmdir()
        self.invoke(['--continue', '-o', output])
        self.assertTrue(sam.is_file())
        self.assertTrue(manifest.is_file())
        self.assertTrue(local.is_file())

    def test_contig_end_reference_sort_is_stable_and_reuses_mapping(self):
        output = self.assemble('sorted ends', k_list=None, extra=[
            '--initial-k-list', '21', '--flanking-k-list', '21,31'])
        source = output / 'intermediate_contigs/flanking/k21.contigs.fa'
        checkpoint = output / 'checkpoints.native.json'
        log = output / 'log'
        reference = output / 'tmp/flanking/k21/k21.contig_ends.fa'
        extended = output / 'tmp/flanking/k21/k21.contig_ends.extended.fa'
        shared = self.genome[240:530]
        records = [('z_whole', shared), ('l', shared + self.genome[900:1190]),
                   ('r', self.genome[50:340] + shared), ('a_whole', shared),
                   ('prefix', shared[:7])]

        def resume(entries):
            source.write_text(''.join(f'>{name} flag=0 multi=5 len={len(seq)}\n{seq}\n'
                                      for name, seq in entries))
            Path(str(source) + '.info').write_text(f'{len(entries)} {sum(len(s) for _, s in entries)}\n')
            state = json.loads(checkpoint.read_text())
            checkpoint.write_text(json.dumps({key: value for key, value in state.items()
                                              if not key.startswith('flanking/consensus-local-')}))
            (output / 'done').unlink()
            start = log.stat().st_size
            self.invoke(['--continue', '-o', output])
            return log.read_bytes()[start:].decode()

        resume(records)
        first = reference.read_bytes()
        mtime = reference.stat().st_mtime_ns
        consensus = extended.read_bytes()
        self.assertTrue(consensus)
        sorted_records = fasta(reference)
        self.assertEqual(list(sorted_records.values()), sorted(sorted_records.values()))
        self.assertEqual([header[1:].split()[0] for header, seq in sorted_records.items() if seq == shared],
                         ['a_whole', 'z_whole', 'l|start', 'r|end'])
        self.assertIn('Reuse contig-end mappings for k = 21', resume(list(reversed(records))))
        self.assertEqual(reference.stat().st_mtime_ns, mtime)
        self.assertEqual(reference.read_bytes(), first)
        self.assertEqual(extended.read_bytes(), consensus)

    def test_independent_phase_lists_and_different_starting_k(self):
        output = self.assemble('independent phase lists', extra=[
            '--initial-k-list', '23,33,53', '--flanking-k-list', '31,41,61,81'])
        options = json.loads((output / 'options.json').read_text())
        self.assertEqual(options['initial_k_list'], [23, 33, 53])
        self.assertEqual(options['flanking_k_list'], [31, 41, 61, 81])
        log = (output / 'log').read_text()
        self.assertIn('Reduce edges for k = 23 using k = 33', log)
        self.assertIn('Restarting flanking assembly at k = 31 from k = 23', log)
        self.assertTrue((output / 'tmp/k23/23.edges.info').exists())
        self.assertTrue((output / 'tmp/flanking/k31/31.sdbg_info').exists())
        self.assertFalse((output / 'tmp/k21').exists())

    def test_extension_list_pools_once_then_flanks_with_full_contigs(self):
        for consensus_only in (False, True):
            with self.subTest(consensus_only=consensus_only):
                extra = ['--initial-k-list', '51', '--extension-k-list', '21,41,61',
                         '--flanking-k-list', '31,41,61']
                if not consensus_only:
                    extra.append('--flanking-read-edges')
                output = self.assemble(f'separate extension {consensus_only}', extra=extra, k_list=None)
                options = json.loads((output / 'options.json').read_text())
                self.assertEqual(options['extension_k_list'], [21, 41, 61])
                self.assertTrue(options['flanking_end_anchors'])

                intermediate = output / 'intermediate_contigs'
                extension = intermediate / 'extension'
                flanking = intermediate / 'flanking'
                pooled = flanking / 'k31.last-assembly.contigs.fa'
                sources = [intermediate / 'k51.contigs.fa'] + [extension / f'k{k}.contigs.fa' for k in (21, 41, 61)]
                expected_pool = [seq for source in sources for seq in fasta(source).values()]
                self.assertCountEqual(fasta(pooled).values(), expected_pool)
                self.assertEqual(list(flanking.glob('*.last-assembly.contigs.fa')), [pooled])
                self.assertFalse(list(flanking.glob('*.end-contigs.fa')))
                self.assertFalse(list(flanking.glob('*.cut-out.contigs.fa')))

                log = (output / 'log').read_text()
                self.assertIn('Start pooled flanking at k = 31 from extension k = 61', log)
                commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                            if 'command ' in line and '["--core"' in line]
                graphs = [args for args in commands if args[1] == 'seq2sdbg' and '--contig' in args
                          and '--contig-weights' not in args]
                backbones = [intermediate / 'k51.end-contigs.fa', extension / 'k21.end-contigs.fa',
                             extension / 'k41.end-contigs.fa', pooled, flanking / 'k31.contigs.fa',
                             flanking / 'k41.contigs.fa']
                self.assertEqual([args[args.index('--contig') + 1] for args in graphs], list(map(str, backbones)))
                self.assertEqual([args[args.index('--kmer_from') + 1] for args in graphs],
                                 ['51', '21', '41', '61', '31', '41'])
                self.assertEqual(['--input_prefix' in args for args in graphs],
                                 [False, not consensus_only, not consensus_only] * 2)
                refs = ['tmp/k51/k51.contig_ends.fa', 'tmp/extension/k21/k21.contig_ends.fa',
                        'tmp/extension/k41/k41.contig_ends.fa', 'tmp/flanking/k31/k31.contig_ends.fa',
                        'tmp/flanking/k41/k41.contig_ends.fa', 'tmp/flanking/k61/k61.contig_ends.fa']
                for graph, reference in zip(graphs, refs):
                    ends = output / reference
                    local = Path(graph[graph.index('--local_contig') + 1])
                    self.assertEqual(local.read_bytes(), ends.with_suffix('.extended.fa').read_bytes())
                    self.assertTrue(any(args[1] == 'minimap2' and str(ends) in args for args in commands))
                final_assemblies = [args[args.index('-o') + 1] for args in commands
                                    if args[1] == 'assemble' and '--is_final_round' in args]
                self.assertEqual(final_assemblies, [str(flanking / 'k61')])

                state = json.loads((output / 'checkpoints.native.json').read_text())
                self.assertIn('extension/assemble-k61', state)
                self.assertIn('flanking/assemble-k61', state)
                self.assertTrue(fasta(output / 'final.contigs.fa'))
                if consensus_only:
                    (output / 'done').unlink()
                    pooled.unlink()
                    self.invoke(['--continue', '-o', output])
                    self.assertTrue((output / 'done').exists())
                    self.assertIn('Reuse native checkpoint: extension/assemble-k61', (output / 'log').read_text())
                    self.assertCountEqual(fasta(pooled).values(), expected_pool)

    def test_initial_flanking_pool_keeps_short_contigs_for_mapping(self):
        output = self.assemble('unfiltered first flanking pool', k_list=None, extra=[
            '--initial-k-list', '51', '--extension-k-list', '21,31,41', '--flanking-k-list', '61,81'])
        intermediate = output / 'intermediate_contigs'
        sources = [intermediate / 'k51.contigs.fa'] + [intermediate / f'extension/k{k}.contigs.fa' for k in (21, 31, 41)]
        for path, label in ((sources[0], 'reduction'), (sources[-1], 'extension')):
            with path.open('a') as target:
                for length in (60, 61, 62):
                    target.write(f'>{label}_{length} flag=0 multi=5 len={length}\n{self.genome[200:200 + length]}\n')
            seqs = fasta(path).values()
            Path(str(path) + '.info').write_text(f'{len(seqs)} {sum(map(len, seqs))}\n')

        checkpoint = output / 'checkpoints.native.json'
        state = json.loads(checkpoint.read_text())
        new_key = 'flanking/cut-out-combine-k41-to-k61'
        old_key = 'flanking/cut-out-combine-min-length-k41-to-k61'
        state[old_key] = state.pop(new_key)
        checkpoint.write_text(json.dumps(state))
        (output / 'done').unlink()
        self.invoke(['--continue', '-o', output])

        pool = intermediate / 'flanking/k61.last-assembly.contigs.fa'
        records = fasta(pool)
        expected = [seq for path in sources for seq in fasta(path).values()]
        self.assertCountEqual(records.values(), expected)
        self.assertEqual(Path(str(pool) + '.info').read_text(), f'{len(expected)} {sum(map(len, expected))}\n')
        reference = fasta(output / 'tmp/flanking/k61/k61.contig_ends.fa')
        for path in (records, reference):
            names = {header.split()[0] for header in path}
            for label in ('prior_1|reduction', 'extension'):
                for length in (60, 61, 62):
                    self.assertIn(f'>{label}_{length}', names)
        state = json.loads(checkpoint.read_text())
        self.assertTrue(state[new_key])
        self.assertNotIn(old_key, state)

    def test_extension_list_can_start_from_reads_without_reduction(self):
        output = self.assemble('read-seeded extension', k_list='61,81', keep=False, extra=[
            '--extension-k-list', '21,31', '--flanking-k-list', '31', '--flanking-consensus-only'])
        log = (output / 'log').read_text()
        self.assertIn('Initial assembly k list: []', log)
        self.assertIn('Count and compact read edges with GGCAT for k = 21', log)
        self.assertIn('Start pooled flanking at k = 31 from extension k = 31', log)
        self.assertTrue((output / 'intermediate_contigs/extension/k31.contigs.fa').exists())
        self.assertTrue((output / 'intermediate_contigs/flanking/k31.contigs.fa').exists())
        self.assertTrue((output / 'tmp/extension/k21/k21.contig_ends.fa').exists())
        self.assertFalse((output / 'tmp/extension/k21/21.sdbg_info').exists())
        self.assertTrue(fasta(output / 'final.contigs.fa'))

    def test_flanking_uses_consensus_when_reaching_reduction_k(self):
        for reduction, target, anchored in [('51', 51, False), ('51,71', 61, True)]:
            with self.subTest(reduction=reduction, target=target, anchored=anchored):
                extra = ['--initial-k-list', reduction, '--flanking-k-list', f'21,31,{target},81',
                         '--flanking-consensus-only']
                if anchored:
                    extra.append('--flanking-stitched-anchors')
                output = self.assemble(f'flanking consensus {target}', k_list=None, extra=extra)
                donor = output / 'intermediate_contigs/k51.contigs.fa'
                local = output / 'intermediate_contigs/flanking/k31.local.fa'
                extended = output / 'tmp/flanking/k31/k31.contig_ends.extended.fa'
                self.assertTrue(fasta(donor))

                def verify():
                    self.assertEqual(local.read_bytes(), extended.read_bytes())
                    self.assertEqual(Path(str(local) + '.info').read_bytes(), Path(str(extended) + '.info').read_bytes())
                    self.assertNotEqual(local.read_bytes(), donor.read_bytes())
                    log = (output / 'log').read_text()
                    self.assertIn(f'Consensus local contigs for k = 31 -> {target}', log)
                    self.assertIn('Consensus local contigs for k = 21 -> 31', log)
                    self.assertIn(f'Consensus local contigs for k = {target} -> 81', log)

                    commands = [json.loads(line[line.index('["--core"'):]) for line in log.splitlines()
                                if 'command ' in line and '["--core"' in line]
                    graphs = [args for args in commands if args[1] == 'seq2sdbg'
                              and args[args.index('--output_prefix') + 1] == str(output / f'tmp/flanking/k{target}/{target}')]
                    self.assertTrue(graphs)
                    graphs_81 = [args for args in commands if args[1] == 'seq2sdbg'
                                 and args[args.index('--output_prefix') + 1] == str(output / 'tmp/flanking/k81/81')]
                    self.assertTrue(graphs_81)
                    self.assertTrue(all('--local_contig' in args for args in graphs_81))
                    backbone = (f'tmp/flanking/k{target}/{target}.anchors.fa' if anchored else
                                'intermediate_contigs/flanking/k31.contigs.fa')
                    local_input = output / f'tmp/flanking/k{target}/{target}.outward.fa' if anchored else local
                    for args in graphs:
                        self.assertEqual(args[args.index('--contig') + 1], str(output / backbone))
                        self.assertEqual(args[args.index('--local_contig') + 1], str(local_input))
                    return len(graphs)

                graph_builds = verify()
                if not anchored:
                    checkpoint = output / 'checkpoints.native.json'
                    state = json.loads(checkpoint.read_text())
                    consensus_step = f'flanking/consensus-local-read-support-primary-580-all-flash-v10-k31-k{target}'
                    old = f'flanking/reduction-local-k51-for-k31-to-k{target}'
                    state[old] = state.pop(consensus_step)
                    checkpoint.write_text(json.dumps(state))
                    local.write_bytes(donor.read_bytes())
                    Path(str(local) + '.info').write_bytes(Path(str(donor) + '.info').read_bytes())
                    (output / 'done').unlink()
                    self.invoke(['--continue', '-o', output])
                    self.assertGreater(verify(), graph_builds)
                    state = json.loads(checkpoint.read_text())
                    self.assertIn(consensus_step, state)
                    self.assertNotIn(old, state)

    def test_no_local_disables_local_input_at_reduction_k(self):
        output = self.assemble('no local at reduction k', k_list=None, extra=[
            '--initial-k-list', '51', '--flanking-k-list', '21,31,51', '--flanking-stitched-anchors',
            '--flanking-consensus-only', '--no-local'])
        self.assertTrue((output / 'tmp/flanking/k51/51.sdbg_info').exists())
        self.assertFalse((output / 'intermediate_contigs/flanking/k31.local.fa').exists())
        self.assertNotIn('Consensus local contigs for k = 31 -> 51', (output / 'log').read_text())

    def test_phase_override_is_independent_of_shared_option_order(self):
        for index, args in enumerate([
                ['--initial-k-list', '23,33,53', '--k-list', '21,39,59,79'],
                ['--k-list', '21,39,59,79', '--flanking-k-list', '31,41,61']]):
            output = self.assemble('phase override order ' + str(index), extra=args, k_list=None)
            options = json.loads((output / 'options.json').read_text())
            self.assertEqual(options['initial_k_list'], [23, 33, 53] if index == 0 else [21, 39, 59])
            self.assertEqual(options['flanking_k_list'], [21, 39, 59, 79] if index == 0 else [31, 41, 61])

    def test_reduction_keeps_counted_edges_without_preliminary_graphs(self):
        output = self.assemble('edges-only reduction', extra=[
            '-t', '1', '--initial-k-list', '21,31,41,51', '--flanking-consensus-only'])
        commands = [json.loads(line[line.index('["--core"'):])
                    for line in (output / 'log').read_text().splitlines()
                    if 'command ' in line and '["--core"' in line]
        graphs = [args for args in commands if args[1] == 'seq2sdbg']
        reductions = [args for args in commands if args[1:4] == ['prefixbf', '--mode', 'reduce']]
        merges = [args for args in commands if args[1:4] == ['prefixbf', '--mode', 'merge']]
        self.assertFalse(merges)
        self.assertFalse(list((output / 'tmp').glob('k*/merged_edges')))
        self.assertEqual(len(reductions), 3)
        for args, k, longer in zip(reductions, (21, 31, 41), (31, 41, 51)):
            source = 'tmp/k21/21' if k == 21 else f'tmp/k{k}/read_count/{k}'
            self.assertEqual(args[args.index('--short_prefix') + 1], str(output / source))
            self.assertEqual(args[args.index('--long_prefix') + 1],
                             str(output / f'tmp/k{longer}/read_count/{longer}'))
            self.assertEqual(args[args.index('--host_mem') + 1], '200000000')
            self.assertIn('--reduce_dedup', args)
            self.assertNotIn('--read_counted_shards', args)
        self.assertLess(commands.index(reductions[-1]), commands.index(graphs[0]))
        for args, k, source in zip(graphs[:4], (51, 41, 31, 21), (0, 51, 41, 31)):
            if source:
                self.assertEqual(args[args.index('--input_prefix') + 1],
                                 str(output / f'tmp/k{k}/reduced_edges/{k}'))
            else:
                self.assertNotIn('--input_prefix', args)
                self.assertEqual(args[args.index('--contig-weights') + 1],
                                 str(output / f'tmp/k{k}/read_count/{k}.read-unitigs.fa.weights'))
            self.assertEqual(args[args.index('--kmer_from') + 1], str(source))
            self.assertEqual(args[args.index('-k') + 1], str(k))
            if source:
                self.assertEqual(args[args.index('--contig') + 1],
                                 str(output / f'intermediate_contigs/k{source}.contigs.fa'))
            for flag in ('--bubble', '--addi_contig', '--local_contig'):
                self.assertNotIn(flag, args)
        assembles = [args for args in commands if args[1] == 'assemble']
        self.assertEqual([Path(args[args.index('-o') + 1]).name for args in assembles[:4]],
                         ['k51', 'k41', 'k31', 'k21'])
        self.assertTrue(all('--min_contig_len' not in args for args in assembles[:4]))
        end_of_descent = commands.index(assembles[3])
        self.assertTrue(all(args[1] not in ('minimap2', 'iterate', 'endconsensus')
                            for args in commands[:end_of_descent]))
        self.assertIn(str(output / 'intermediate_contigs/k21.contigs.fa'), graphs[4])
        for k in (31, 41, 51):
            prefix = output / 'tmp/k{}/read_count/{}'.format(k, k)
            self.assertTrue(Path(str(prefix) + '.edges.info').exists())
            self.assertTrue(list(prefix.parent.glob(str(k) + '.edges.[0-9]*')))
            self.assertFalse(Path(str(prefix) + '.sdbg_info').exists())
            self.assertFalse(any(args[args.index('--output_prefix') + 1] == str(prefix)
                                 for args in graphs))
        for k in (21, 31, 41, 51):
            self.assertTrue((output / 'tmp/k{}/assembly_graph/{}.sdbg_info'.format(k, k)).exists())

        # Native checkpoints from before this optimization may contain the
        # retired stages; resume must not require or rebuild their graphs.
        checkpoint = output / 'checkpoints.native.json'
        state = json.loads(checkpoint.read_text())
        state.update({'read-count-graph-k39': True, 'read-count-graph-k59': True})
        checkpoint.write_text(json.dumps(state))
        final = output / 'final.contigs.fa'
        before = final.read_bytes()
        final.unlink()
        (output / 'done').unlink()
        previous_log = (output / 'log').read_text()
        self.invoke(['--continue', '-o', output])
        self.assertEqual(final.read_bytes(), before)
        state = json.loads(checkpoint.read_text())
        self.assertFalse(any(key.startswith('read-count-graph-') for key in state))
        self.assertNotIn('Build graph for k =', (output / 'log').read_text()[len(previous_log):])

    def test_old_forward_merge_checkpoints_rebuild_reverse_reduction(self):
        output = self.assemble('reverse reduction upgrade')
        path = output / 'checkpoints.native.json'
        state = json.loads(path.read_text())
        for key in list(state):
            if key.startswith('reduce-counted-v4-k'):
                state[key.replace('reduce-counted-v4-k', 'reduce-dedup-v3-k')] = state.pop(key)
        stale = output / 'tmp/k39/merged_edges'
        stale.mkdir()
        (stale / '39.edges.info').write_text('obsolete; this must not be read')
        path.write_text(json.dumps(state))
        (output / 'done').unlink()
        (output / 'final.contigs.fa').unlink()
        self.invoke(['--continue', '-o', output])
        state = json.loads(path.read_text())
        self.assertIn('assemble-reverse-reduction-k21', state)
        self.assertIn('reverse-reduction-graph-k39-to-k21', state)
        self.assertIn('reduce-counted-v4-k21-k39', state)
        self.assertNotIn('reduce-dedup-v3-k21-k39', state)
        self.assertTrue(fasta(output / 'intermediate_contigs/k21.contigs.fa'))

    @unittest.skipUnless(ZLIB_ONLY, 'set MEGAHIT_TEST_NATIVE_ZLIB to test the no-pigz executable')
    def test_native_zlib_fallback(self):
        binary = self.root / 'klong-zlib'
        shutil.copy2(ZLIB_ONLY, binary)
        self.assertFalse(json.loads(self.invoke(['--native-info'], binary=binary).stdout)['bundled_pigz'])
        output = self.assemble('zlib-only', binary=binary)
        self.assertIn('native C zlib', (output / 'log').read_text())
        self.assertEqual(collections.Counter(fasta(output / 'tmp/flash/library.0.merged.fa.gz').values()),
                         collections.Counter(self.merged))

    def test_flash_unavailable_pigz_unpack_uses_zlib(self):
        if not json.loads(self.invoke(['--native-info']).stdout)['bundled_pigz']:
            self.skipTest('the binary has no bundled pigz to unpack')
        output = self.root / 'unavailable pigz directory'
        env = dict(self.environment, TMPDIR=str(self.root / 'missing parent'))
        self.invoke(['-1', self.first, '-2', self.second, '--no-lighter', '--no-samtools-consensus',
                     '--k-list', '61,79',
                     '-t', 2, '-m', '200000000', '-o', output], env=env)
        log = (output / 'log').read_text()
        self.assertIn('Optional pigz unavailable:', log)
        self.assertIn('native C zlib', log)
        self.assertEqual(collections.Counter(fasta(output / 'tmp/flash/library.0.merged.fa.gz').values()),
                         collections.Counter(self.merged))

    def test_no_local_original_only_and_single_end(self):
        source = self.root / 'single end.fa'
        source.write_text(''.join('>s{}\n{}\n'.format(i, seq) for i, (_, seq) in enumerate(self.left)))
        output = self.root / 'single-only'
        self.invoke(['-r', source, '--no-local', '--k-list', '61,79', '--min-contig-len', '80',
                     '-t', '2', '-m', '200000000', '-o', output])
        self.assertTrue((output / 'done').exists())
        self.assertFalse((output / 'tmp/reads.lib.bin').exists())
        self.assertFalse((output / 'tmp/flash').exists())
        self.assertNotIn('Restarting flanking', (output / 'log').read_text())

    def test_export_preservation_and_custom_scratch_cleanup(self):
        scratch = self.root / 'custom scratch'
        output = self.assemble('cleaned output', extra=['--tmp-dir', scratch], keep=False)
        options = json.loads((output / 'options.json').read_text())
        self.assertFalse(Path(options['temp_dir']).exists())
        self.assertTrue((output / 'tmp/flash/library.0.merged.fa.gz').exists())
        self.assertTrue((output / 'tmp/flanking/k21/k21.contig_ends.extended.fa').exists())
        self.assertTrue((output / 'tmp/flanking/k21/flank_mapping/reads.sam').exists())
        self.assertTrue((output / 'done').exists())

    def test_corrupt_compressed_input_does_not_publish_completion(self):
        corrupt = self.root / 'bad-input.fq.gz'
        corrupt.write_bytes(b'\x1f\x8binvalid data')
        output = self.root / 'failed input'
        result = self.invoke(['-r', corrupt, '--k-list', '21', '-m', '200000000', '-t', '1', '-o', output], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((output / 'done').exists())

    def test_continue_from_missing_flanking_consensus(self):
        output = self.assemble('resume before flanking consensus', k_list=None, extra=[
            '--initial-k-list', '51', '--flanking-k-list', '21,31'])
        flanking = output / 'intermediate_contigs/flanking'
        contigs = flanking / 'k21.contigs.fa'
        local = flanking / 'k21.local.fa'
        mapping = output / 'tmp/flanking/k21/flank_mapping'
        checkpoint = output / 'checkpoints.native.json'
        assembly_stage = 'flanking/assemble-k21'
        consensus_stage = 'flanking/consensus-local-read-support-primary-580-all-flash-v10-k21-k31'
        log = output / 'log'
        original_contigs = contigs.read_bytes()
        original_mtime = contigs.stat().st_mtime_ns
        self.assertTrue(original_contigs)

        def resume():
            (output / 'done').unlink()
            local.unlink()
            Path(str(local) + '.info').unlink()
            start = log.stat().st_size
            result = self.invoke(['--continue', '-o', output], check=False)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue((output / 'done').exists())
            self.assertTrue(local.exists())
            self.assertTrue(Path(str(local) + '.info').exists())
            self.assertTrue(json.loads(checkpoint.read_text())[assembly_stage])
            self.assertTrue(json.loads(checkpoint.read_text())[consensus_stage])
            return log.read_bytes()[start:].decode()

        # k21 finished, but work on its consensus has not started yet.
        shutil.rmtree(mapping)
        resumed = resume()
        self.assertIn(f'Reuse native checkpoint: {assembly_stage}', resumed)
        self.assertIn(f'Resume at native stage: {consensus_stage} (missing {local})', resumed)
        self.assertIn('Map assembly reads to k = 21 contig ends', resumed)
        self.assertIn('Build outward contig-end consensus at k = 21', resumed)
        self.assertIn('Assemble contigs from SdBG for k = 31', resumed)
        self.assertNotIn('Assemble contigs from SdBG for k = 21', resumed)
        self.assertEqual(contigs.stat().st_mtime_ns, original_mtime)

        def lose_assembly_checkpoint():
            state = json.loads(checkpoint.read_text())
            del state[assembly_stage]
            checkpoint.write_text(json.dumps(state))

        # The assembler finished, but the driver did not mark that checkpoint yet.
        lose_assembly_checkpoint()
        resumed = resume()
        self.assertIn(f'Recover completed native stage from outputs: {assembly_stage}', resumed)
        self.assertIn('Reuse contig-end mappings for k = 21', resumed)
        self.assertNotIn('Assemble contigs from SdBG for k = 21', resumed)
        self.assertEqual(contigs.stat().st_mtime_ns, original_mtime)
        self.assertEqual(contigs.read_bytes(), original_contigs)

        # A completion receipt cannot make modified output safe to reuse.
        lose_assembly_checkpoint()
        Path(str(contigs) + '.info').write_text('interrupted write\n')
        resumed = resume()
        self.assertIn(f'Resume at native stage: {assembly_stage} (no completion record)', resumed)
        self.assertNotIn(f'Recover completed native stage from outputs: {assembly_stage}', resumed)
        self.assertIn('Assemble contigs from SdBG for k = 21', resumed)
        self.assertNotEqual(Path(str(contigs) + '.info').read_text(), 'interrupted write\n')

    def test_failed_rerun_invalidates_old_checkpoint_tail(self):
        output = self.assemble('resume invalidation')
        (output / 'done').unlink()
        (output / 'final.contigs.fa').unlink()
        library = output / 'tmp/reads.lib.bin'
        library.unlink()
        blocker = output / 'tmp/reads.lib.tmp'
        blocker.mkdir()
        failed = self.invoke(['--continue', '-o', output], check=False)
        self.assertNotEqual(failed.returncode, 0)
        state = json.loads((output / 'checkpoints.native.json').read_text())
        self.assertFalse(state.get('read-library-flash-paired-v1', False))
        blocker.rmdir()
        library.write_bytes(b'partial data from an interrupted stage')
        self.invoke(['--continue', '-o', output])
        self.assertEqual(collections.Counter(binary_sequences(library)), collections.Counter(self.merged))
        self.assertTrue((output / 'done').exists())

    def test_rejects_legacy_checkpoints_and_bad_options(self):
        for options in [['--k-step', '0'], ['--k-list', '21,21'], ['--flash-min-overlap', '0'],
                        ['--flash-min-workers', '0'],
                        ['--merge-index', 'invalid'], ['--merge-dedup', 'invalid'],
                        ['--merge-sort-memory', '0'], ['--initial-k-list', '21,61'],
                        ['--flanking-k-list', '21,63'], ['--flanking-k-list', '21,31,31'],
                        ['--flanking-k-list', '31,21'], ['--initial-k', '22'],
                        ['--initial-k', '51,61'], ['--initial-k', '257'],
                        ['--flanking-k-list', ',']]:
            result = self.invoke(['-r', self.first, '-o', self.root / ('bad-' + options[0][2:])] + options, check=False)
            self.assertNotEqual(result.returncode, 0)
        legacy = self.root / 'legacy'
        legacy.mkdir()
        (legacy / 'options.json').write_text('{}')
        result = self.invoke(['--continue', '-o', legacy], check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Legacy Python checkpoints', result.stderr)
