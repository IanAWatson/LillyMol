"""Python-only build routing and native wheel dependency selection."""
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest import mock

SRC = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('wheel_dependencies', SRC / 'stage_wheel_dependencies.py')
dependencies = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dependencies)


class TestPythonOnlyBuild(unittest.TestCase):
    def build(self, bdb=None, arch='x86_64', fail=False):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            src = root / 'src'
            src.mkdir()
            tools = root / 'tools'
            tools.mkdir()
            shutil.copyfile(SRC / 'build_linux.sh', src / 'build_linux.sh')
            (src / 'MODULE.bazel').write_text('# fixture\n')
            def executable(path, contents):
                path.write_text('#!/usr/bin/env bash\n' + contents + '\n')
                path.chmod(0o755)
            executable(tools / 'bazelisk', 'printf "bazel %s\\n" "$*" >> "$LOG"\nexit "${FAIL_BUILD:-0}"')
            executable(tools / 'git', 'echo deadbeef')
            executable(tools / 'uname', 'if [[ ${1:-} == -m ]]; then echo "$ARCH"; else echo Linux; fi')
            executable(src / 'build_third_party.sh', 'echo "bdb=${BUILD_BDB-unset}" >> "$LOG"')
            executable(src / 'output_user_root.sh', 'exit 0')
            executable(src / 'copy_shared_libraries.sh', 'echo "stage $1" >> "$LOG"')
            env = {k: v for k, v in os.environ.items() if not k.startswith('BUILD_')}
            env.update(REPO_HOME=str(root), PYTHON_ONLY='1', THREADS='2', BUILD_NATIVE='0',
                       BUILD_HARDWARE_POPCOUNT='1', BUILD_PYTHON_VERSION='3.15', ARCH=arch,
                       LOG=str(root / 'log'), PATH=str(tools) + os.pathsep + env['PATH'],
                       PYTHON_LIB_DIR=str(root / 'private-lib'), FAIL_BUILD='1' if fail else '0')
            if bdb is not None:
                env['BUILD_BDB'] = bdb
            result = subprocess.run(['bash', str(src / 'build_linux.sh')], cwd=src,
                                    env=env, capture_output=True, text=True)
            return result, (root / 'log').read_text()

    def test_bdb_opt_in_and_minimal_targets(self):
        for value in (None, '0', '1'):
            with self.subTest(bdb=value):
                result, log = self.build(value)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual('//nanobind:lillymol_bdb' in log, value == '1')
                self.assertIn('bdb=1' if value == '1' else 'bdb=unset', log)
                self.assertIn('--copt=-mpopcnt', log)
                self.assertNotIn('-march=native', log)
                self.assertIn('python_version=3.15', log)
                self.assertNotIn('//test:generated_protos', log)
                self.assertNotIn('//lillymol_protos:generated_protos', log)
                self.assertNotIn('Molecule_Tools:all', log)
                self.assertIn('//Molecule_Lib:substructure_py_proto', log)
                self.assertIn('private-lib', log)

    def test_arm_baseline_and_failure_propagation(self):
        result, log = self.build(arch='arm64')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn('-mpopcnt', log)
        result, log = self.build(fail=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn('stage ', log)


class TestDependencies(unittest.TestCase):
    def test_excludes_unreferenced_bdb_and_relocates_needed_libraries(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stage, source = root / 'stage', root / 'source'
            stage.mkdir()
            source.mkdir()
            (stage / 'lillymol.so').write_bytes(b'module')
            (source / 'libcore.so').write_bytes(b'core')
            (source / 'libdb.so').write_bytes(b'stale BDB')
            def run(args, env=None):
                name = Path(args[-1]).name
                if args[:2] == ['patchelf', '--print-needed']:
                    return 'libcore.so\nlibc.so.6\nld-linux-x86-64.so.2\n' if name == 'lillymol.so' else 'libc.so.6\n'
                if args[0] == 'ldd':
                    return f'libcore.so => {source}/libcore.so (0x1)\nlibc.so.6 => /usr/lib/libc.so.6 (0x2)\n/lib64/ld-linux-x86-64.so.2 (0x3)\n'
                return ''
            with mock.patch.object(dependencies, 'run', side_effect=run) as commands, \
                 mock.patch.object(dependencies.shutil, 'which', return_value='/tool/patchelf'):
                libraries = dependencies.stage_dependencies(stage, [source], ['lillymol'], 'linux')
            self.assertEqual(libraries, {'libcore.so'})
            self.assertFalse((stage / 'libdb.so').exists())
            self.assertEqual(json.loads((stage / 'wheel_private_libraries.json').read_text()), ['libcore.so'])
            self.assertEqual(sum(c.args[0][:2] == ['patchelf', '--set-rpath']
                                 for c in commands.call_args_list), 2)

    def test_macos_loader_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            stage, source = root / 'stage', root / 'source'
            stage.mkdir()
            source.mkdir()
            (stage / 'lillymol.so').write_bytes(b'module')
            (source / 'libcore.dylib').write_bytes(b'core')
            def run(args, env=None):
                if args[0] != 'otool':
                    return ''
                dep = '@rpath/libcore.dylib' if Path(args[-1]).name == 'lillymol.so' else '/usr/lib/libSystem.B.dylib'
                return f'{args[-1]}:\n\t{dep} (compatibility version 1.0.0, current version 1.0.0)\n'
            with mock.patch.object(dependencies, 'run', side_effect=run) as commands, \
                 mock.patch.object(dependencies.shutil, 'which', side_effect=lambda tool: None if tool == 'codesign' else '/tool/' + tool):
                dependencies.stage_dependencies(stage, [source], ['lillymol'], 'darwin')
            commands.assert_any_call(['install_name_tool', '-change', '@rpath/libcore.dylib',
                                      '@loader_path/libcore.dylib', str(stage / 'lillymol.so')])


if __name__ == '__main__':
    unittest.main()
