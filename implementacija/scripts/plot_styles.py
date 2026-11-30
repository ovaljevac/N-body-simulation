"""Dosljedne oznake CPU izvedbi na grafikonima."""

PARALLEL_BACKENDS = ('openmp', 'openmp_simd', 'bh_openmp', 'bh_openmp_simd', 'fmm_openmp', 'fmm_openmp_simd')
COLORS = {
    'sequential': '#26364f', 'blocked': '#728097', 'simd': '#743eb0',
    'openmp': '#1656b0', 'openmp_simd': '#b32066',
    'bh_sequential': '#c66c19', 'bh_optimized': '#278239', 'bh_openmp': '#007f91',
    'bh_simd': '#a16207', 'bh_openmp_simd': '#0f766e',
    'fmm_sequential': '#9a3412', 'fmm_optimized': '#6d28d9', 'fmm_openmp': '#1e6091',
    'fmm_simd': '#4338ca', 'fmm_openmp_simd': '#b91c1c',
}
MARKERS = {
    'sequential': 'o', 'blocked': 's', 'simd': 'o',
    'openmp': '^', 'openmp_simd': 'D',
    'bh_sequential': 'P', 'bh_optimized': 'o', 'bh_openmp': 'v',
    'bh_simd': 's', 'bh_openmp_simd': 'D',
    'fmm_sequential': 'X', 'fmm_optimized': 'h', 'fmm_openmp': '*',
    'fmm_simd': 'p', 'fmm_openmp_simd': 'D',
}


def curve_style(backend):
    linestyle = '--' if backend in PARALLEL_BACKENDS else '-'
    if backend == 'blocked':
        linestyle = ':'
    return dict(color=COLORS[backend], marker=MARKERS[backend],
                linestyle=linestyle,
                markerfacecolor='white' if backend == 'blocked' else COLORS[backend],
                linewidth=1.8, markersize=5, zorder=4 if backend == 'blocked' else 3)
