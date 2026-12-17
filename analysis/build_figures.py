#!/usr/bin/env python3
"""Build figures/source_data_main.csv and the four main figures from the frozen result files.

Every plotted value is read from a machine-readable file in results/ at run time; no headline value
is typed into this script. The source-data table is written first and the figures are drawn from
that table only, so the table and the figures cannot diverge.

    python analysis/build_figures.py            # writes the CSV, then PDF/PNG/TIFF in figures/generated

Colours were checked for colour-vision-deficiency separation (deutan/protan/tritan) and are paired
with direct labels, so identity never depends on colour alone.
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / 'results'
SRC = ROOT / 'figures' / 'source_data_main.csv'
OUT = ROOT / 'figures' / 'generated'

CONV, MATCH = '#6A5ACD', '#C26A00'                      # control designs
MODEL = {'SVD': '#0072B2', 'NeuralMF': '#D55E00', 'LightGCN': '#009E73'}
INK, MUTED, GRID = '#191919', '#666666', '#E3E3E3'

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.titlesize': 8, 'axes.labelsize': 7.5,
    'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.edgecolor': MUTED,
    'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'text.color': INK,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'lines.linewidth': 1.5,
    'lines.markersize': 4.5, 'axes.spines.top': False, 'axes.spines.right': False,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 600,
})


def J(name):
    return json.loads((RES / name).read_text())


def source_rows():
    rows = []

    def add(fig, panel, analysis, series, x, value, lower=None, upper=None, unit='', src=''):
        rows.append(dict(figure=fig, panel=panel, analysis=analysis, series=series, x=x, value=value,
                         lower=lower, upper=upper, unit=unit, source_result=f'results/{src}'))

    # Fig. 1a — degree-only AUROC (mean ± SD over split replicates)
    for fam, f in (('DTI', 'biosnap_dti_gate1_summary.json'), ('HuRI_PPI', 'huri_ppi_gate1_summary.json'),
                   ('Compound_Disease', 'hetionet_ctd_gate1_summary.json'), ('Disease_Gene', 'hetionet_dag_gate1_summary.json')):
        d = J(f)
        for s, k in (('Conventional', 'auc_random'), ('Matched', 'auc_degree_matched')):
            m, sd = d[f'{k}_mean'], d[f'{k}_sd']
            add(1, 'a', 'degree_only_auc', s, fam, m, m - sd, m + sd, 'AUROC (mean, SD)', f)
    # Fig. 1b — DTI four-model panel (five seeds)
    f = 'dti_fair_model_selection_panel_5seed_model_table.csv'
    t = pd.read_csv(RES / f).set_index('model')
    for key, lab in (('svd', 'SVD'), ('neuralmf', 'NeuralMF'), ('lightgcn', 'LightGCN'), ('graphban', 'GraphBAN')):
        for s, k in (('Conventional', 'auc_random'), ('Matched', 'auc_matched')):
            m, sd = t.loc[key, f'{k}_mean'], t.loc[key, f'{k}_sd']
            add(1, 'b', 'dti_panel_auc', s, lab, m, m - sd, m + sd, 'AUROC (mean, SD)', f)
    # Fig. 1c — BioGRID historical PPI models (single historical split)
    f = 'h4_biogrid_temporal_model_table.csv'
    t = pd.read_csv(RES / f).set_index('model')
    for lab in ('SVD', 'NeuralMF', 'LightGCN'):
        add(1, 'c', 'ppi_model_auc', 'Conventional', lab, t.loc[lab, 'auc_random'], unit='AUROC', src=f)
        add(1, 'c', 'ppi_model_auc', 'Matched', lab, t.loc[lab, 'auc_matched'], unit='AUROC', src=f)

    # Fig. 2a — DTI hypothesis turnover (H5b ensembles)
    f = 'h5b_ensemble_confirmatory_table.csv'
    t = pd.read_csv(RES / f)
    for _, r in t[t.family == 'DTI'].iterrows():
        add(2, 'a', 'dti_turnover', 'Cross_selected', int(r.k), r.cross_ht, unit='HT', src=f)
        add(2, 'a', 'dti_turnover', 'Within_NeuralMF', int(r.k), r.conventional_loo_ht_mean, unit='HT (LOO mean)', src=f)
        add(2, 'a', 'dti_turnover', 'Within_SVD', int(r.k), r.neutralized_loo_ht_mean, unit='HT (LOO mean)', src=f)
    # Fig. 2b — PPI hypothesis turnover (H7, which reproduces H5c at K <= 1,000 and adds K = 5,000)
    f = 'h7_ridi_identity_audit_summary.json'
    h7 = J(f)
    for k, r in h7['k'].items():
        add(2, 'b', 'ppi_turnover', 'Cross_selected', int(k), r['cross_selection']['turnover'], unit='HT', src=f)
        add(2, 'b', 'ppi_turnover', 'Within_NeuralMF', int(k), r['NeuralMF']['loo_pairwise_turnover_mean'], unit='HT (LOO mean)', src=f)
        add(2, 'b', 'ppi_turnover', 'Within_SVD', int(k), r['SVD']['loo_pairwise_turnover_mean'], unit='HT (LOO mean)', src=f)

    # Fig. 3a — later-recorded BioGRID relations in the top K (H4b, single fits)
    f = 'h4b_biogrid_future_yield_table.csv'
    for _, r in pd.read_csv(RES / f).iterrows():
        add(3, 'a', 'biogrid_future_hits', r.model, int(r.k), int(r.future_hits), unit='count', src=f)
    f = 'h8_biogrid_degree_only_yield_table.csv'
    for _, r in pd.read_csv(RES / f).iterrows():
        add(3, 'a', 'biogrid_future_hits', 'Degree_only', int(r.k), int(r.degree_only_hits), unit='count', src=f)
    # Fig. 3b — paired bootstrap recall difference (H4c)
    f = 'h4c_biogrid_future_uncertainty_paired.csv'
    for _, r in pd.read_csv(RES / f).iterrows():
        add(3, 'b', 'biogrid_recall_delta', 'SVD_minus_NeuralMF', int(r.k), r.svd_minus_neuralmf_recall,
            r.paired_boot_lo, r.paired_boot_hi, 'recall difference (95% CI)', f)
    # Fig. 3c — H7 paired ledger
    f = 'h7_ridi_identity_audit_summary.json'
    for k, r in h7['k'].items():
        c = r['cross_selection']
        add(3, 'c', 'biogrid_ledger', 'Entering', int(k), c['future_hits_entering_on_switch'], unit='count', src=f)
        add(3, 'c', 'biogrid_ledger', 'Leaving', int(k), c['future_hits_leaving_on_switch'], unit='count', src=f)

    # Fig. 4a — ChEMBL-supported pairs in the top K (H6)
    f = 'h6_chembl_dti_external_primary_table.csv'
    for _, r in pd.read_csv(RES / f).iterrows():
        add(4, 'a', 'chembl_hits', r.model, int(r.k), int(r.hits), unit='count', src=f)
    # Fig. 4b — SVD minus NeuralMF with bootstrap interval (H6b)
    f = 'h6b_chembl_dti_uncertainty_table.csv'
    t = pd.read_csv(RES / f)
    for _, r in t[t.analysis == 'primary_pchembl_ge_6'].iterrows():
        add(4, 'b', 'chembl_hit_delta', 'SVD_minus_NeuralMF', int(r.k), int(r.hit_difference),
            r.hit_difference_ci_low, r.hit_difference_ci_high, 'hit difference (95% CI)', f)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- drawing helpers
def klab(k):
    return f'{k // 1000}k' if k >= 1000 else str(k)


def panel(ax, letter, title):
    ax.set_title(f'{title}', loc='left', pad=6, color=INK)
    ax.text(-0.02, 1.045, letter, transform=ax.transAxes, fontsize=10, fontweight='bold', ha='right', va='bottom')
    ax.yaxis.grid(True, color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(length=2.5)


def save(fig, stem):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f'{stem}.pdf', bbox_inches='tight')
    fig.savefig(OUT / f'{stem}.png', dpi=600, bbox_inches='tight')
    fig.savefig(OUT / f'{stem}.tiff', dpi=600, bbox_inches='tight', pil_kwargs={'compression': 'tiff_lzw'})
    plt.close(fig)


def paired_bars(ax, d, order, labels):
    x = np.arange(len(order)); w = 0.36
    best = {}
    for s, col, off in (('Conventional', CONV, -w / 2), ('Matched', MATCH, w / 2)):
        dd = d[d.series == s].set_index('x').loc[order]
        v = dd.value.to_numpy(float)
        err = None if dd.lower.isna().all() else [v - dd.lower.to_numpy(float), dd.upper.to_numpy(float) - v]
        ax.bar(x + off, v - 0.5, w - 0.03, bottom=0.5, color=col, label='Conventional random control' if s == 'Conventional' else 'Degree-matched control',
               yerr=err, error_kw=dict(ecolor=INK, lw=0.6, capsize=1.5, capthick=0.6))
        top = v if err is None else v + err[1]
        for xi, vi, ti in zip(x + off, v, top):
            if vi >= 0.6:
                ax.text(xi, 0.505, f'{vi:.3f}'.lstrip('0'), rotation=90, ha='center', va='bottom', fontsize=6, color='white')
            else:
                ax.text(xi, ti + 0.008, f'{vi:.3f}'.lstrip('0'), rotation=90, ha='center', va='bottom', fontsize=6, color=INK)
        best[s] = (x[int(np.argmax(v))] + off, float(v.max()))
    ax.set_xticks(x, labels, fontsize=5.8)
    ax.set_ylim(0.5, 1.06); ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    return best


def fig1(df):
    fig, axes = plt.subplots(1, 3, figsize=(7.48, 2.75), gridspec_kw={'width_ratios': [4.3, 4.6, 3.2], 'wspace': 0.3})
    d = df[df.figure == 1]
    paired_bars(axes[0], d[d.panel == 'a'], ['DTI', 'HuRI_PPI', 'Compound_Disease', 'Disease_Gene'],
                ['Drug–\ntarget', 'Protein–\nprotein', 'Compound–\ndisease', 'Disease–\ngene'])
    panel(axes[0], 'a', 'Degree-only score')
    axes[0].set_ylabel('AUROC (chance = 0.5)')
    for ax, p, order, title in ((axes[1], 'b', ['SVD', 'NeuralMF', 'LightGCN', 'GraphBAN'], 'Drug–target models'),
                                (axes[2], 'c', ['SVD', 'NeuralMF', 'LightGCN'], 'Protein–protein models')):
        best = paired_bars(ax, d[d.panel == p], order, order)
        panel(ax, p, title)
        for s, col in (('Conventional', CONV), ('Matched', MATCH)):
            bx, by = best[s]
            ax.plot(bx, by + 0.04, marker='v', ms=4.5, color=col, mec='none', clip_on=False)
    h, l = axes[0].get_legend_handles_labels()
    h.append(plt.Line2D([], [], marker='v', ls='', color=MUTED, ms=4.5)); l.append('Highest AUROC under that control')
    fig.legend(h, l, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.12))
    save(fig, 'Figure1_structural_observability')


def lines(ax, d, spec, ks):
    x = np.arange(len(ks))
    for s, lab, col, mk in spec:
        dd = d[d.series == s].assign(k=lambda z: z.x.astype(int)).set_index('k').loc[ks]
        ax.plot(x, dd.value, color=col, marker=mk, label=lab, mec='white', mew=0.8, ms=6, clip_on=False)
    ax.set_xticks(x, [klab(k) for k in ks])
    ax.set_xlim(-0.25, len(ks) - 0.75)
    return x


def fig2(df):
    fig, axes = plt.subplots(1, 2, figsize=(7.48, 2.7), sharey=True, gridspec_kw={'width_ratios': [3, 4], 'wspace': 0.08})
    spec = [('Cross_selected', 'Between the two selected models', INK, 'o'),
            ('Within_NeuralMF', 'Refit NeuralMF (conventional choice)', MODEL['NeuralMF'], 's'),
            ('Within_SVD', 'Refit SVD (matched choice)', MODEL['SVD'], '^')]
    for ax, p, title in ((axes[0], 'a', 'Drug–target queue (BioSNAP)'), (axes[1], 'b', 'Protein–protein queue (BioGRID)')):
        d = df[(df.figure == 2) & (df.panel == p)]
        ks = sorted(d.x.astype(int).unique())
        x = lines(ax, d, spec, ks)
        cross = d[d.series == 'Cross_selected'].assign(k=lambda z: z.x.astype(int)).set_index('k').loc[ks].value
        for xi, v in zip(x, cross):
            ax.text(xi, v - 0.045, f'{v:.3f}', ha='center', va='top', fontsize=6.5)
        panel(ax, p, title)
        ax.set_xlabel('Queue size K')
        ax.set_ylim(0, 1.05)
    axes[0].set_ylabel('Share of top-K candidates replaced')
    axes[1].legend(frameon=False, loc='center right', bbox_to_anchor=(1.0, 0.52))
    save(fig, 'Figure2_hypothesis_identity')


def fig3(df):
    fig, axes = plt.subplots(1, 3, figsize=(7.48, 2.7), gridspec_kw={'wspace': 0.5})
    d = df[df.figure == 3]
    ax = axes[0]
    a = d[d.panel == 'a']; ks = sorted(a.x.astype(int).unique())
    x = lines(ax, a, [(m, m, MODEL[m], mk) for m, mk in (('SVD', '^'), ('NeuralMF', 's'), ('LightGCN', 'D'))], ks)
    dd = a[a.series == 'Degree_only'].assign(k=lambda z: z.x.astype(int)).set_index('k').loc[ks]
    ax.plot(x, dd.value, color=INK, ls=(0, (2, 2)), lw=1.1, marker='x', ms=6, mew=1.3, label='Degree only\n(no model)', zorder=6, clip_on=False)
    ax.set_yscale('symlog', linthresh=1); ax.set_ylim(-0.3, 9000)
    ax.set_yticks([0, 1, 10, 100, 500], ['0', '1', '10', '100', '500'])
    ax.legend(frameon=False, loc='upper left', ncol=2, handlelength=1.6, columnspacing=0.8, handletextpad=0.4, borderaxespad=0.1)
    ax.set_xlabel('Queue size K'); ax.set_ylabel('Later-recorded relations in top K')
    panel(ax, 'a', 'Recovery of later evidence')

    ax = axes[1]
    b = d[d.panel == 'b'].assign(k=lambda z: z.x.astype(int)).sort_values('k')
    xb = np.arange(len(b)); y = b.value.to_numpy(float) * 100
    ax.errorbar(xb, y, yerr=[y - b.lower.to_numpy(float) * 100, b.upper.to_numpy(float) * 100 - y], fmt='o', color=INK,
                ms=4.5, lw=1, capsize=2.5, capthick=1)
    ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    ax.set_xticks(xb, [klab(k) for k in b.k]); ax.set_ylim(-0.4, 7.5)
    ax.set_xlabel('Queue size K'); ax.set_ylabel('Recall, SVD − NeuralMF (points)')
    panel(ax, 'b', 'Paired difference (95% CI)')

    ax = axes[2]
    c = d[d.panel == 'c'].assign(k=lambda z: z.x.astype(int))
    ks = sorted(c.k.unique()); xc = np.arange(len(ks))
    ent = c[c.series == 'Entering'].set_index('k').loc[ks].value.to_numpy(float)
    lea = c[c.series == 'Leaving'].set_index('k').loc[ks].value.to_numpy(float)
    ax.bar(xc, ent, 0.55, color=MODEL['SVD'], label='Enter the queue')
    ax.bar(xc, -lea, 0.55, color=MODEL['NeuralMF'], label='Leave the queue')
    for xi, e, l in zip(xc, ent, lea):
        ax.text(xi, e + 2, f'{e:.0f}', ha='center', va='bottom', fontsize=6.5)
        ax.text(xi, -l - 2, f'{l:.0f}', ha='center', va='top', fontsize=6.5)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.set_xticks(xc, [klab(k) for k in ks]); ax.set_ylim(-32, 122)
    ax.set_yticks([-20, 0, 20, 40, 60, 80], ['20', '0', '20', '40', '60', '80'])
    ax.set_xlabel('Queue size K'); ax.set_ylabel('Later-recorded relations')
    ax.legend(frameon=False, loc='upper left')
    panel(ax, 'c', 'Switching NeuralMF → SVD')
    save(fig, 'Figure3_biogrid_later_evidence')


def fig4(df):
    fig, axes = plt.subplots(1, 2, figsize=(7.48, 2.7), gridspec_kw={'width_ratios': [5, 4], 'wspace': 0.3})
    d = df[df.figure == 4]
    ax = axes[0]
    a = d[d.panel == 'a'].assign(k=lambda z: z.x.astype(int)); ks = sorted(a.k.unique()); x = np.arange(len(ks)); w = 0.26
    for i, m in enumerate(('SVD', 'NeuralMF', 'LightGCN')):
        v = a[a.series == m].set_index('k').loc[ks].value.to_numpy(float)
        ax.bar(x + (i - 1) * w, v, w - 0.03, color=MODEL[m], label=m)
        for xi, vi in zip(x + (i - 1) * w, v):
            ax.text(xi, vi + 0.5, f'{vi:.0f}', ha='center', va='bottom', fontsize=6)
    lab = [klab(k) for k in ks]
    ax.set_xticks(x, lab); ax.set_ylim(0, 40)
    ax.set_xlabel('Queue size K'); ax.set_ylabel('ChEMBL-supported pairs in top K')
    ax.legend(frameon=False, loc='upper left')
    panel(ax, 'a', 'Independent-source support')

    ax = axes[1]
    b = d[d.panel == 'b'].assign(k=lambda z: z.x.astype(int)).sort_values('k')
    y = b.value.to_numpy(float); xb = np.arange(len(b))
    ax.errorbar(xb, y, yerr=[y - b.lower.to_numpy(float), b.upper.to_numpy(float) - y], fmt='o', color=INK, ms=4.5, lw=1,
                capsize=2.5, capthick=1)
    ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    lo, hi = float(b.lower.min()), float(b.upper.max())
    ax.set_ylim(lo - 3, hi + 3)
    ax.text(0.02, 0.97, 'SVD recovers more', transform=ax.transAxes, fontsize=6.5, color=MUTED, va='top')
    ax.text(0.02, 0.03, 'NeuralMF recovers more', transform=ax.transAxes, fontsize=6.5, color=MUTED, va='bottom')
    ax.set_xticks(xb, lab)
    ax.set_xlabel('Queue size K'); ax.set_ylabel('Difference in supported pairs,\nSVD − NeuralMF')
    panel(ax, 'b', 'Paired difference (95% CI)')
    save(fig, 'Figure4_chembl_independent_evidence')


if __name__ == '__main__':
    table = source_rows()
    table.to_csv(SRC, index=False, float_format='%.6g')
    df = pd.read_csv(SRC)
    fig1(df); fig2(df); fig3(df); fig4(df)
    print(f'Wrote {len(df)} source-data rows to {SRC} and figures to {OUT}')
