#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""把 config.yaml 展开成 run_all.sh 可用的 KEY=VALUE 行。

用法（在 run_all.sh 里）：
    eval "$(python3 config/build_args.py config/config.yaml)"

输出的变量：
    CFG_PAIRS CFG_OUT CFG_PANEL CFG_GC CFG_UNSTABLE CFG_STAD CFG_PILEUP
    CFG_MINCOUNT CFG_GCLO CFG_GCHI CFG_GCBINS
    CFG_MINPC CFG_SIGMA
    CFG_BAFDEPTH CFG_BAFLO CFG_BAFHI CFG_RHOGRID CFG_DLOGL
    CFG_STATES CFG_L0 CFG_TRANSMAX CFG_MINPC CFG_SIGMA CFG_FALLBACK CFG_PRIORS
    CFG_WNONE CFG_WSTAD CFG_CMED
"""
import sys

try:
    import yaml
except ImportError:
    sys.stderr.write('需要 pyyaml：pip install pyyaml\n')
    sys.exit(1)


def q(v):
    return '"' + str(v).replace('"', '\\"') + '"'


def main():
    cfg = yaml.safe_load(open(sys.argv[1]))
    io = cfg.get('io', {})
    a = cfg.get('A_normalize', {})
    c = cfg.get('C_purity', {})
    d = cfg.get('D_cn', {})

    out = {
        'CFG_PAIRS': io.get('pairs_file', ''),
        'CFG_OUT': io.get('out_dir', 'outputs'),
        'CFG_PANEL': io.get('panel_bed', ''),
        'CFG_GC': io.get('gene_gc', ''),
        'CFG_UNSTABLE': io.get('unstable_genes', ''),
        'CFG_STAD': io.get('stad_prior', ''),
        'CFG_PILEUP': io.get('pileup_dir') or '',
        'CFG_MINCOUNT': a.get('min_count', 200),
        'CFG_GCLO': a.get('gc_lo', 0.30),
        'CFG_GCHI': a.get('gc_hi', 0.68),
        'CFG_GCBINS': a.get('gc_bins', 12),
        'CFG_BAFDEPTH': c.get('baf_min_depth', 20),
        'CFG_BAFLO': c.get('baf_lo', 0.35),
        'CFG_BAFHI': c.get('baf_hi', 0.65),
        'CFG_RHOGRID': ','.join(str(x) for x in c.get('rho_grid', [0.05, 0.85, 0.01])),
        'CFG_DLOGL': c.get('rho_ci_dlogl', 2.0),
        'CFG_STATES': ','.join(str(x) for x in d.get('cn_states', list(range(7)))),
        'CFG_L0': d.get('hmm_L0', 5e6),
        'CFG_TRANSMAX': d.get('transition_max', 0.5),
        'CFG_MINPC': d.get('min_pc', 1e-2),
        'CFG_ZGCWIN': d.get('zgc_window', 0.03),
        'CFG_ZGCMIN': d.get('zgc_min_controls', 30),
        'CFG_SIGMA': d.get('sigma_floor', 0.098),
        'CFG_FALLBACK': ','.join(str(x) for x in d.get('fallback_rho_grid', [0.3, 0.4, 0.5, 0.6, 0.7])),
        'CFG_PRIORS': ','.join(d.get('prior_modes', ['none', 'stad'])),
        'CFG_WNONE': (d.get('prior_weights') or {}).get('none', 1.0),
        'CFG_WSTAD': (d.get('prior_weights') or {}).get('stad', 1.0),
        'CFG_CMED': d.get('c_med', 2.0),
        'CFG_UNREL': d.get('unreliable_sigma', 0.45),
        'CFG_L0LIST': ','.join(str(x) for x in d.get('l0_sensitivity', [])),
    }
    for k, v in out.items():
        print(f'{k}={q(v)}')


if __name__ == '__main__':
    main()
