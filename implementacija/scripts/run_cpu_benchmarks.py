"""Pokreni CPU mjerenja i izračunaj statistiku bez dodatnih Python biblioteka."""
import argparse
import csv
from itertools import product
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--out', type=Path, default=Path('results/local'))
    parser.add_argument('--sizes', type=int, nargs='+', default=[256, 1024, 2048])
    parser.add_argument('--threads', type=int, nargs='+', default=[1, 2, 4])
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--steps', type=int, default=3)
    parser.add_argument('--algorithm', nargs='+', choices=['direct', 'barnes_hut', 'fmm', 'all'],
                        default=['direct'])
    parser.add_argument('--theta', type=float, nargs='+', default=[0.5])
    parser.add_argument('--fmm-order', type=int, nargs='+', default=[4])
    parser.add_argument('--fmm-separation', type=float, nargs='+', default=[0.5])
    parser.add_argument('--leaf-capacity', type=int, default=8)
    parser.add_argument('--max-depth', type=int, default=32)
    parser.add_argument('--max-relative-error', type=float, default=0.05)
    args = parser.parse_args()
    if any(n <= 0 for n in args.sizes) or any(p <= 0 for p in args.threads) or args.repeats <= 0 or args.steps <= 0:
        parser.error('Veličine, niti, ponavljanja i koraci moraju biti pozitivni.')
    if len(set(args.threads)) != len(args.threads) or len(set(args.sizes)) != len(args.sizes):
        parser.error('Veličine i broj niti ne treba ponavljati u istom eksperimentu.')
    if len(set(args.algorithm)) != len(args.algorithm) or ('all' in args.algorithm and len(args.algorithm) > 1):
        parser.error('Odaberite sve algoritme opcijom all ili navedite različite algoritme.')
    if any(not 0 <= theta <= 1 for theta in args.theta) or len(set(args.theta)) != len(args.theta):
        parser.error('Theta vrijednosti moraju biti razlicite i u rasponu 0..1.')
    if any(not 1 <= p <= 6 for p in args.fmm_order) or len(set(args.fmm_order)) != len(args.fmm_order):
        parser.error('Redovi FMM-a moraju biti razliciti i u rasponu 1..6.')
    if any(not 0 <= s < 1 for s in args.fmm_separation) or len(set(args.fmm_separation)) != len(args.fmm_separation):
        parser.error('FMM kriteriji razdvajanja moraju biti razliciti i u rasponu [0,1).')
    if args.leaf_capacity <= 0 or not 1 <= args.max_depth <= 64 or not 0 < args.max_relative_error < float('inf'):
        parser.error('Neispravna velicina lista, dubina ili tolerancija.')
    args.out.mkdir(parents=True, exist_ok=True)
    exe = args.exe.resolve()
    observations = []
    commands = []
    # Svi algoritmi dobijaju iste velicine, seed iz programa i rasporede tijela.
    # Theta serija mijenja samo BH; Direct se ne mjeri ponovo za svaku theta.
    parallel_backends = {
        'direct': ['openmp', 'openmp_simd'],
        'barnes_hut': ['bh_openmp', 'bh_openmp_simd'],
        'fmm': ['fmm_openmp', 'fmm_openmp_simd'],
    }
    algorithms = parallel_backends if args.algorithm == ['all'] else args.algorithm
    for algorithm in algorithms:
        parameters = product(args.theta if algorithm == 'barnes_hut' else [0.5],
                             args.fmm_order if algorithm == 'fmm' else [4],
                             args.fmm_separation if algorithm == 'fmm' else [0.5])
        for theta, order, separation in parameters:
            for n in args.sizes:
                for distribution in ['uniform', 'clustered']:
                    for threads in args.threads:
                        # Serijske verzije mjere se jednom; naredni broj niti
                        # ponavlja samo paralelne verzije odgovarajuceg algoritma.
                        modes = ['all'] if threads == args.threads[0] else parallel_backends[algorithm]
                        for backend in modes:
                            command = [str(exe), '--n', str(n), '--threads', str(threads),
                                       '--distribution', distribution, '--repeats', str(args.repeats),
                                       '--steps', str(args.steps), '--backend', backend,
                                       '--algorithm', algorithm, '--theta', str(theta),
                                       '--leaf-capacity', str(args.leaf_capacity), '--max-depth', str(args.max_depth),
                                       '--max-relative-error', str(args.max_relative_error)]
                            if algorithm == 'fmm':
                                command.extend(['--fmm-order', str(order), '--fmm-separation', str(separation)])
                            commands.append(command)
                            settings = f'p={order} s={separation}' if algorithm == 'fmm' else f'theta={theta}'
                            print(f'{algorithm} {settings} N={n} {distribution} P={threads} {backend}', flush=True)
                            completed = subprocess.run(command, text=True, encoding='utf-8', capture_output=True)
                            if completed.returncode:
                                parser.exit(completed.returncode, completed.stderr)
                            rows = list(csv.DictReader(completed.stdout.splitlines()))
                            observations.extend(rows)
    with (args.out / 'raw.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(observations[0]))
        writer.writeheader()
        writer.writerows(observations)
    # Svaki red ostaje u raw.csv; za isti ulaz, verziju i broj niti
    # računamo medijanu i raspon, bez uklanjanja sporijih uzoraka.
    groups = {}
    for row in observations:
        key = (row['algorithm'], row['theta'], row.get('fmm_order', '0'), row.get('fmm_separation', '0'),
               row['n'], row['distribution'], row['backend'], row['threads'])
        groups.setdefault(key, []).append(row)
    medians = {key: statistics.median(float(r['seconds_per_step']) for r in rows)
               for key, rows in groups.items()}
    summary = []
    for key, rows in groups.items():
        algorithm, theta, order, separation, n, distribution, backend, threads = key
        timings = [float(r['seconds_per_step']) for r in rows]
        median = medians[key]
        serial = {'direct': 'sequential', 'barnes_hut': 'bh_sequential', 'fmm': 'fmm_sequential'}[algorithm]
        scenario = key[:-2]
        sequential = medians[(*scenario, serial, '1')]
        # Ubrzanje nitima poredimo sa odgovarajucom serijskom petljom.
        # BH koristi isti theta i ukljucuje gradnju stabla u oba vremena.
        serial_backend = {'openmp': 'sequential', 'openmp_simd': 'simd', 'bh_openmp': 'bh_optimized',
                          'bh_openmp_simd': 'bh_simd', 'fmm_openmp': 'fmm_optimized',
                          'fmm_openmp_simd': 'fmm_simd'}.get(backend, backend)
        matching_serial = medians[(*scenario, serial_backend, '1')]
        speedup = matching_serial / median
        direct = medians.get(('direct', '0.5', '0', '0', n, distribution, 'sequential', '1'))
        summary.append(dict(algorithm=algorithm, theta=theta, n=n, distribution=distribution, backend=backend, threads=threads,
                            repeats=len(rows), median_seconds=median,
                            min_seconds=min(timings), max_seconds=max(timings),
                            speedup_vs_sequential=sequential / median,
                            speedup_vs_matching_serial=speedup,
                            speedup_vs_direct=direct / median if direct is not None else '',
                            cpu_efficiency=speedup / int(threads) if backend in parallel_backends[algorithm] else '',
                            median_tree_seconds=statistics.median(float(r['tree_seconds_per_step']) for r in rows),
                            median_force_seconds=statistics.median(float(r['force_seconds_per_step']) for r in rows),
                            leaf_capacity=rows[0]['leaf_capacity'], max_depth=rows[0]['max_depth'],
                            max_relative_l2=max(float(r['relative_l2']) for r in rows),
                            fmm_order=order, fmm_separation=separation,
                            fmm_m2l_pairs=rows[0].get('fmm_m2l_pairs', '0'),
                            fmm_p2p_pairs=rows[0].get('fmm_p2p_pairs', '0'),
                            median_fmm_m2l_seconds=statistics.median(float(r.get('fmm_m2l_seconds_per_step', '0')) for r in rows)))
    with (args.out / 'summary.csv').open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    metadata = dict(platform=platform.platform(), processor=platform.processor(),
                    processor_identifier=os.environ.get('PROCESSOR_IDENTIFIER'),
                    logical_cpus=os.cpu_count(), executable=str(exe), commands=commands,
                    note='OpenMP/sequential, OpenMP+SIMD/simd, bh_openmp/bh_optimized, bh_openmp_simd/bh_simd, fmm_openmp/fmm_optimized, fmm_openmp_simd/fmm_simd. Ukupna vremena ukljucuju pripremu.')
    (args.out / 'metadata.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')
    print(f'Saved {len(observations)} observations and {len(summary)} summaries to {args.out}')


if __name__ == '__main__':
    main()
