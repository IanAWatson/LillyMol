#!/usr/bin/env python3
"""Stage only the native dependencies of the explicitly selected wheel modules."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def run(args, env=None):
    result = subprocess.run(args, env=env, text=True, capture_output=True)
    if result.returncode:
        raise RuntimeError(f"{' '.join(map(str, args))}: {result.stderr.strip()}")
    return result.stdout


def stage_dependencies(stage, sources, modules, platform=sys.platform):
    mac = platform == 'darwin'
    patcher = 'install_name_tool' if mac else 'patchelf'
    if not shutil.which(patcher):
        raise RuntimeError(f'{patcher} is required to make wheel libraries relocatable')
    env = os.environ.copy()
    env['LD_LIBRARY_PATH'] = os.pathsep.join(map(str, [stage, *sources]))
    libraries = set()
    pending = [stage / f'{module}.so' for module in modules]
    visited = set()
    while pending:
        binary = pending.pop()
        if binary.name in visited:
            continue
        visited.add(binary.name)
        binary.chmod(binary.stat().st_mode | 0o200)
        if mac:
            needed = [line.strip().split(' (compatibility version', 1)[0]
                      for line in run(['otool', '-L', str(binary)]).splitlines()[1:]]
            resolved = {}
        else:
            needed = run(['patchelf', '--print-needed', str(binary)]).splitlines()
            resolved = {}
            for line in run(['ldd', str(binary)], env).splitlines():
                if ' => ' in line:
                    name, target = line.strip().split(' => ', 1)
                    if not target.startswith('not found'):
                        resolved[name] = Path(target.rsplit(' (', 1)[0])
                elif line.strip().startswith('/'):
                    target = Path(line.strip().rsplit(' (', 1)[0])
                    resolved[target.name] = target
        for dependency in needed:
            name = Path(dependency).name
            # Darwin install IDs can include the library's own name.
            if mac and name == binary.name:
                continue
            if mac and dependency.startswith(('/usr/lib/', '/System/Library/')):
                continue
            source = next((directory / name for directory in sources
                           if (directory / name).is_file()), None)
            if source is None:
                source = resolved.get(dependency)
                if source is None and Path(dependency).is_file():
                    source = Path(dependency)
                if source is not None and str(source).startswith(('/lib/', '/lib64/', '/usr/lib/')):
                    continue  # System runtime libraries are not wheel payload.
            if source is None or not source.is_file():
                raise RuntimeError(f'Cannot locate dependency {dependency} of {binary.name}')
            target = stage / name
            if not target.exists():
                shutil.copyfile(source, target)
            target.chmod(target.stat().st_mode | 0o200)
            libraries.add(name)
            pending.append(target)
            if mac:
                run(['install_name_tool', '-change', dependency, '@loader_path/' + name, str(binary)])
            elif dependency != name:
                run(['patchelf', '--replace-needed', dependency, name, str(binary)])
        if not mac:
            run(['patchelf', '--set-rpath', '$ORIGIN', str(binary)])
    if mac and shutil.which('codesign'):
        for name in sorted(visited):
            run(['codesign', '--force', '--sign', '-', str(stage / name)])
    (stage / 'wheel_private_libraries.json').write_text(json.dumps(sorted(libraries)))
    return libraries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', required=True, type=Path)
    parser.add_argument('--source', action='append', default=[], type=Path)
    parser.add_argument('modules', nargs='+')
    args = parser.parse_args()
    try:
        stage_dependencies(args.stage, args.source, args.modules)
    except (OSError, RuntimeError) as error:
        parser.exit(1, f'Wheel staging failed: {error}\n')


if __name__ == '__main__':
    main()
