"""Ponovi poredenja nakon dodavanja BH SIMD-a; svi solveri se mjere uzastopno."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    exe = args.build.resolve() / 'nbody_bench.exe'
    subprocess.run([sys.executable, str(Path(__file__).with_name('run_cpu_benchmarks.py')),
                    '--exe', str(exe), '--out', str(args.out / 'benchmark'),
                    '--sizes', '8192', '--threads', '1', '2', '4', '8',
                    '--steps', '5', '--repeats', '5', '--algorithm', 'direct', 'barnes_hut'], check=True)
    large_dir = args.out / 'large'
    large_dir.mkdir(exist_ok=True)
    observations, commands = [], []
    for n in (16384, 32768, 65536):
        for backend in ('openmp_simd', 'bh_openmp', 'bh_openmp_simd'):
            command = [str(exe), '--n', str(n), '--backend', backend, '--threads', '4',
                       '--steps', '3', '--repeats', '5', '--warmup', '1', '--theta', '0.5']
            print(f'large N={n} {backend}', flush=True)
            result = subprocess.run(command, text=True, encoding='utf-8', capture_output=True, check=True)
            observations.extend(csv.DictReader(result.stdout.splitlines()))
            commands.append(command)
            with (large_dir / 'raw.csv').open('w', newline='', encoding='utf-8') as f:
                writer = csv.DictWriter(f, fieldnames=list(observations[0]))
                writer.writeheader()
                writer.writerows(observations)
    (large_dir / 'commands.json').write_text(json.dumps(commands, indent=2), encoding='utf-8')
    print(f'Saved {len(observations)} large-N observations', flush=True)
    # Zavrsni kontrolni krug svih izvedbi, nakon iste zajednicke serije.
    verification, verification_commands = [], []
    parallel = {'openmp', 'openmp_simd', 'bh_openmp', 'bh_openmp_simd'}
    for backend in ('sequential', 'blocked', 'simd', 'openmp', 'openmp_simd',
                    'bh_sequential', 'bh_optimized', 'bh_openmp', 'bh_simd', 'bh_openmp_simd'):
        command = [str(exe), '--n', '8192', '--backend', backend,
                   '--threads', '4' if backend in parallel else '1',
                   '--steps', '5', '--repeats', '5', '--warmup', '1', '--theta', '0.5']
        print(f'verification N=8192 {backend}', flush=True)
        result = subprocess.run(command, text=True, encoding='utf-8', capture_output=True, check=True)
        verification.extend(csv.DictReader(result.stdout.splitlines()))
        verification_commands.append(command)
    with (args.out / 'verification-uniform.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(verification[0]))
        writer.writeheader()
        writer.writerows(verification)
    (args.out / 'verification-commands.json').write_text(
        json.dumps(verification_commands, indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
