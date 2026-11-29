"""Check selected-case orchestration and input integrity without a GPU."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]

class AccuracyRunnerTests(unittest.TestCase):
    def test_selection_resume_and_checksum(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            scripts = root/'scripts'; scripts.mkdir()
            shutil.copyfile(ROOT/'scripts/run_benchmark.py', scripts/'run_benchmark.py')
            (scripts/'run_predictor.sh').write_text('printf "##gff-version 3\\n" > "$3/prediction.gff3"\n')
            binary = root/'bin'; binary.mkdir()
            (binary/'nvidia-smi').write_text('#!/bin/sh\nexit 0\n')
            (binary/'nvidia-smi').chmod(0o755)
            timer = binary/'timer'
            timer.write_text('#!/bin/sh\nshift\nexec "$@"\n'); timer.chmod(0o755)
            (root/'samples.tsv').write_text('species\nA\nB\n')
            checks = {}
            for species in ['A', 'B']:
                dest = root/'inputs'/species; dest.mkdir(parents=True)
                for name, value in [('genome.fna', '>x\nATG\n'), ('codon_table.json', '{}')]:
                    path = dest/name; path.write_text(value)
                    checks[str(path.relative_to(root))] = hashlib.sha256(path.read_bytes()).hexdigest()
            (root/'input_sha256.json').write_text(json.dumps(checks))
            config = dict(environments={'tiberius': str(root/'env')}, gnu_time=str(timer),
                          carbon_dir='carbon', annevo_dir='annevo', tiberius_model='tiberius', helixer_model='helixer')
            (root/'paths.json').write_text(json.dumps(config))
            command = [sys.executable, str(scripts/'run_benchmark.py'), '--data', str(root),
                       '--config', str(root/'paths.json'), '--locks', str(root/'locks'),
                       '--gpus', '0', '--tools', 'tiberius', '--species', 'B', '--groups', 'genome']
            env = dict(os.environ, PATH=str(binary)+':'+os.environ['PATH'])
            result = subprocess.run(command, env=env, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr.decode())
            self.assertFalse((root/'out/tiberius/A').exists())
            complete = root/'out/tiberius/B/genome/COMPLETE'
            before = complete.stat().st_mtime_ns
            self.assertEqual(subprocess.run(command, env=env, capture_output=True).returncode, 0)
            self.assertEqual(before, complete.stat().st_mtime_ns)
            (root/'inputs/B/genome.fna').write_text('>x\nAAA\n')
            result = subprocess.run(command, env=env, capture_output=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('checksum mismatch', result.stderr.decode())
