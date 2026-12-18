"""Test the FASTQ-to-FASTA compressor used by the native FLASH workflow."""

import gzip
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest

CONVERTER = os.environ.get('KLONG_TEST_FASTQ_CONVERTER')
PIGZ = os.environ.get('KLONG_TEST_PIGZ')


def fastq(records):
    return ''.join('@{}\n{}\n+\n{}\n'.format(name, seq, 'I' * len(seq))
                   for name, seq in records)


def binary_sequences(path):
    result = []
    with open(path, 'rb') as source:
        while True:
            header = source.read(4)
            if not header:
                return result
            length, = struct.unpack('=I', header)
            count = (length + 15) // 16
            words = struct.unpack('=' + 'I' * count, source.read(4 * count))
            result.append(''.join('ACGT'[(words[i // 16] >> (30 - 2 * (i % 16))) & 3]
                                  for i in range(length)))


@unittest.skipUnless(CONVERTER, 'set KLONG_TEST_FASTQ_CONVERTER to the native test driver')
class FastaConversionTest(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory(prefix='klong-compression-')
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.source = self.root / 'reads.fastq'
        self.output = self.root / 'reads.fa.gz'

    def convert(self, pigz='', threads=2, env=None, check=True):
        return subprocess.run([CONVERTER, str(self.source), str(self.output), str(pigz), str(threads)],
                              capture_output=True, text=True, env=env, check=check, timeout=15)

    def compressor_script(self, body):
        script = self.root / 'test-pigz'
        script.write_text('#!/bin/sh\n' + body)
        script.chmod(0o700)
        return script

    def test_zlib_preserves_headers_sequences_and_empty_streams(self):
        self.source.write_bytes(b'@read description\r\nACGT\r\n+\r\nIIII\r\n'
                                b'@other\nTGCA\n+\nIIII')
        result = self.convert()
        self.assertIn('native C zlib', result.stderr)
        self.assertEqual(gzip.decompress(self.output.read_bytes()), b'>read description\nACGT\n>other\nTGCA\n')
        self.source.write_bytes(b'')
        self.convert()
        self.assertEqual(gzip.decompress(self.output.read_bytes()), b'')

    def test_threads_one_does_not_run_pigz(self):
        self.source.write_text(fastq([('read', 'ACGT')]))
        script = self.compressor_script('exit 7\n')
        result = self.convert(script, threads=1)
        self.assertIn('native C zlib', result.stderr)
        self.assertEqual(gzip.decompress(self.output.read_bytes()), b'>read\nACGT\n')

    @unittest.skipUnless(PIGZ and Path(PIGZ).is_file(), 'set KLONG_TEST_PIGZ to the built pigz executable')
    def test_pigz_preserves_content_and_receives_requested_threads(self):
        self.source.write_text(fastq([('read description', 'ACGT'), ('second', 'GATTACA')]))
        arguments = self.root / 'pigz-arguments'
        env = dict(os.environ, KLONG_TEST_ARGUMENTS=str(arguments))
        script = self.compressor_script(
            'printf "%s\\n" "$@" > "$KLONG_TEST_ARGUMENTS"\nexec "$KLONG_TEST_PIGZ" "$@"\n')
        self.convert(script, threads=4, env=env)
        self.assertEqual(arguments.read_text().splitlines(), ['-1', '-c', '-n', '-p', '4'])
        self.assertEqual(gzip.decompress(self.output.read_bytes()), b'>read description\nACGT\n>second\nGATTACA\n')
        self.source.write_bytes(b'')
        self.convert(script, env=env)
        self.assertEqual(gzip.decompress(self.output.read_bytes()), b'')

    def test_invalid_fastq_does_not_publish_partial_output(self):
        script = self.compressor_script('cat >/dev/null\n')
        for label, compressor in [('zlib', ''), ('pigz pipe', script)]:
            with self.subTest(backend=label):
                self.source.write_text(fastq([('valid', 'ACGT')]) + '@truncated\nACGT\n+\n')
                result = self.convert(compressor, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('FASTQ', result.stderr)
                self.assertFalse(self.output.exists())

    def test_compressor_start_and_exit_failures_remove_output(self):
        self.source.write_bytes(b'')
        failed_start = self.root / 'unavailable'
        failed_exit = self.compressor_script('printf partial\nexit 7\n')
        for compressor, status in [(failed_start, 127), (failed_exit, 7)]:
            with self.subTest(status=status):
                result = self.convert(compressor, check=False)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(f'exit {status}', result.stderr)
                self.assertFalse(self.output.exists())

    def test_early_compressor_exit_reaps_child(self):
        self.source.write_text(fastq((str(i), 'ACGT' * 40) for i in range(6000)))
        pid_path = self.root / 'pigz-pid'
        env = dict(os.environ, KLONG_TEST_COMPRESSOR_PID=str(pid_path))
        script = self.compressor_script('printf "%s" "$$" > "$KLONG_TEST_COMPRESSOR_PID"\nexit 7\n')
        result = self.convert(script, env=env, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.output.exists())
        with self.assertRaises(ProcessLookupError):
            os.kill(int(pid_path.read_text()), 0)
