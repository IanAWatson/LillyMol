#!/usr/bin/env python3
"""Exercise Ruby wrapper process failures and shell-sensitive arguments."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

HOME = Path(__file__).resolve().parents[3]
WRAPPER = HOME / 'contrib/bin/unique_molecules_parallel.rb'


@unittest.skipUnless(shutil.which('ruby'), 'Ruby is needed for the parallel wrapper')
class ParallelTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='parallel test ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.bin = self.root / 'bin'
        self.bin.mkdir()
        sorter = self.bin / 'msort_parallel'
        sorter.write_text('''#!/usr/bin/env python3
import os,sys
from pathlib import Path
if os.environ.get('FAIL_SORT'):
    raise SystemExit(6)
args=sys.argv
assert args[args.index('-i')+1] == 'ICTE'
prefix=args[args.index('-D')+1]
Path(prefix+'0.smi').write_text('CC a\\n')
Path(prefix+'1.smi').write_text('')
''')
        sorter.chmod(0o755)
        self.worker = self.root / 'worker with spaces'
        self.worker.write_text('''#!/usr/bin/env python3
import os,sys
from pathlib import Path
if os.environ.get('FAIL_WORKER'):
    raise SystemExit(7)
assert sys.argv[sys.argv.index('-s')+1] == '[N;H>0]'
assert sys.argv[sys.argv.index('-i')+1] == 'ICTE'
stem=sys.argv[sys.argv.index('-S')+1]
Path(stem+'.smi').write_text(Path(sys.argv[-1]).read_text())
''')
        self.worker.chmod(0o755)
        (self.root / 'input molecules.smi').write_text('CC a\nCC b\n')
        (self.root / 'previous.smi').write_text('C original\n')

    def run_wrapper(self, **extra):
        env = dict(os.environ, PATH=str(self.bin)+os.pathsep+os.environ['PATH'], **extra)
        return subprocess.run(['ruby', str(WRAPPER), '-thr', '2', '-exe', str(self.worker),
             '-tmpdir', 'temporary files', '-S', 'output molecules', '-s', '[N;H>0]',
             '-msort', '-i', 'ICTE', '-msort', '-i', 'ICTE',
             '-p', 'previous.smi', 'input molecules.smi'], cwd=self.root, env=env,
             capture_output=True, text=True)

    def test_spaces_metacharacters_previous_file_and_empty_partition(self):
        result = self.run_wrapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.root / 'output molecules.smi').read_text(), 'CC a\n')

    def test_failed_worker_does_not_replace_existing_output(self):
        (self.root / 'output molecules.smi').write_text('existing\n')
        result = self.run_wrapper(FAIL_WORKER='1')
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual((self.root / 'output molecules.smi').read_text(), 'existing\n')

    def test_failed_sorter_is_fatal(self):
        result = self.run_wrapper(FAIL_SORT='1')
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((self.root / 'output molecules.smi').exists())


if __name__ == '__main__':
    unittest.main()
