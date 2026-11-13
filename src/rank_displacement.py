#!/usr/bin/env python3
"""
rank_displacement.py
====================
Rank the accelerograms produced by the spectral matching (RUN4*.acc or
Corr_RUN4*.acc) according to their **final displacement**: the best signals
are those whose displacement comes back close to zero.

The folder to read can be taken directly from the project config
(``configs/config<SUFFIX>.json``): SUFFIX, BASE_DIR and TARGET_FILE are read
from it, so the script opens ``Output<SUFFIX>/`` exactly like
``Matching_handle.py`` does.  Without ``--config`` all the ``Output_*``
folders of the project are scanned; ``--suffix`` and ``--files`` still allow a
manual selection.

By default **every** accelerogram found in the folder is ranked.  The
``--num-files N`` option restricts the analysis to ``F001..FN`` (the config
``NUM_FILES`` key is not used as a cap, so all the available files are read
even when the config was generated for a smaller batch).

  1. reads the accelerograms with the existing RSPMatch reader
     (``signal_analysis.mytools.read_spectral_matched_RSPMATCH``);
  2. computes the displacement [cm] by double integration
     (``mytools.read_wave``: vel = int(a dt), disp = int(v dt));
  3. scores every signal with ``|d_end|`` (or ``|d_end| / max|d|``) and sorts
     the files from the best (displacement closest to zero) to the worst;
  4. writes, for each folder, a figure with
        left panel  : bar plot of the final displacement, sorted by score
        right panel : displacement time histories in the same order
     plus a summary figure with the ranking of all the folders, and a CSV with
     all the values.

Usage
-----
  python rank_displacement.py -c configs/config_XXX.json
  python rank_displacement.py                    # all the Output_* folders
  python rank_displacement.py -s Essex --top 10  # filter + 10 best per folder
  python rank_displacement.py -n 10              # only F001..F010
  python rank_displacement.py -f "Output_*/*.acc"  # explicit globs
  python rank_displacement.py -m ratio           # |d_end| / max|D|

The interpreter must provide obspy / stockwell / pyrotd / openquake, i.e. the
anaconda base python:  /Users/fiorella/anaconda3/bin/python
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# ---- existing routines of the RSPMatch toolchain -------------------------
sys.path.insert(0, str(HERE))
try:
    import signal_analysis
except ModuleNotFoundError as exc:                       # pragma: no cover
    sys.exit(f"❌ cannot import signal_analysis ({exc}).\n"
             f"   Use the interpreter that provides obspy/stockwell/pyrotd, "
             f"e.g. /Users/fiorella/anaconda3/bin/python")

G_CM_S2 = 980.0                      # *.tgt / .rsp in g, Corr_RUN4 *.acc in cm/s2
UNIT_DIV = {'Corr': G_CM_S2, 'RUN4': 1.0}
ACC_GLOB = {'Corr': 'Corr_RUN4_*.acc', 'RUN4': 'RUN4_*.acc'}

tool = signal_analysis.mytools()


# --------------------------------------------------------------------------
# config -> directory to read
# --------------------------------------------------------------------------
def load_config(path: str | Path) -> dict:
    """Read a project config JSON (same keys used by Matching_handle.py)."""
    cfg_path = Path(path)
    if not cfg_path.is_absolute():
        cfg_path = (ROOT / cfg_path).resolve()
    if not cfg_path.exists():
        sys.exit(f"❌ config file '{path}' not found")
    with open(cfg_path) as fh:
        cfg = json.load(fh)
    cfg['_path'] = str(cfg_path)
    return cfg


def file_number(path) -> int:
    """F-number of a RUNx<SUFFIX>_Fnnn.acc file (9999 if not found)."""
    m = re.search(r'_F(\d+)\.acc$', str(path))
    return int(m.group(1)) if m else 9999


def cap_files(files, num_files: int | None):
    """Keep only the first ``num_files`` signals (all of them if None).

    If the names carry an F-number, ``F001..F<num_files>`` are selected;
    otherwise the first ``num_files`` sorted paths are returned.
    """
    if num_files is None:
        return files
    if all(file_number(f) != 9999 for f in files):
        return [f for f in files if file_number(f) <= int(num_files)]
    return files[:int(num_files)]


def fmt_value(val: float) -> str:
    """Compact signed label: '%.2f' normally, scientific for tiny values."""
    if val != 0.0 and abs(val) < 1e-2:
        return f'{val:+.2e}'
    return f'{val:+.2f}'


def config_folder(cfg: dict, kind: str, num_files: int | None = None):
    """(suffix, files, info) for the Output folder described by a config.

    Every matching file is returned unless ``num_files`` is given, in which
    case only ``F001..F<num_files>`` are kept (the config ``NUM_FILES`` key is
    deliberately ignored, so all the files produced are ranked by default).
    """
    suffix = cfg.get('SUFFIX')
    if not suffix:
        sys.exit(f"❌ {cfg['_path']}: 'SUFFIX' key missing")

    base = Path(cfg.get('BASE_DIR', '.'))
    if not base.is_absolute():
        base = (ROOT / base).resolve()
    outdir = base / f'Output{suffix}'

    files = sorted(outdir.glob(ACC_GLOB[kind]))
    files = cap_files(files, num_files)       # F001..F<num_files> (or all)

    info = dict(config=cfg['_path'], output_dir=str(outdir),
                target=cfg.get('TARGET_FILE', f'target{suffix}.tgt'),
                num_files=num_files)
    return suffix, files, info


# --------------------------------------------------------------------------
# reading and displacement
# --------------------------------------------------------------------------
def read_acc(filename: str | Path):
    """Accelerogram -> (time, acc).

    ``Corr_*.acc`` files are written *without* padding, but their header keeps
    the npad of the originating RUN file: for those files the header npad is
    ignored (otherwise the first 2.7-5.8 s would be dropped and the double
    integration would restart with v=0, adding a spurious linear drift).
    """
    path = Path(filename)
    if path.name.startswith('Corr'):
        lines = path.read_text().splitlines()
        npts = int(lines[1].split()[0])
        dt = float(lines[1].split()[1])
        acc = np.array([float(x) for line in lines[3:] for x in line.split()])[:npts]
        return np.arange(len(acc)) * dt, acc

    with contextlib.redirect_stdout(io.StringIO()):       # silence its prints
        time, acc, tpad, tr = tool.read_spectral_matched_RSPMATCH(
            str(path), 'ACC', pad_win=0)
    return np.asarray(time), np.asarray(acc)


def displacement(filename: str | Path, kind: str):
    """Displacement [cm] by double integration of the accelerogram.

    The signal is used exactly as stored in the file (mytools.read_wave:
    vel = int(a dt), disp = int(v dt)); the baseline correction is NOT
    re-applied, because a Corr_RUN4 file is already baseline corrected.
    """
    time, acc = read_acc(filename)
    acc_cm = np.asarray(acc) / UNIT_DIV[kind] * G_CM_S2   # -> cm/s2
    time, acc_cm, vel, disp, delta = tool.read_wave(acc_cm, time)
    disp = np.asarray(disp)
    # trapezoidal integration drops 2 samples (vel: n-1, disp: n-2)
    return np.asarray(time[:len(disp)]), disp


# --------------------------------------------------------------------------
# analysis
# --------------------------------------------------------------------------
def analyse(files, kind: str, metric: str = 'final'):
    """Displacement of every file + score; returns the rows sorted by score."""
    rows = []
    for fpath in files:
        t, d = displacement(fpath, kind)
        d_final = float(d[-1])
        d_max = float(np.abs(d).max())
        score = abs(d_final) if metric == 'final' else abs(d_final) / max(d_max, 1e-12)
        rows.append(dict(file=Path(fpath).name, path=str(fpath),
                         d_final=d_final, d_max=d_max,
                         d_rms=float(np.sqrt(np.mean(d ** 2))),
                         score=float(score), t=t, d=d))
    rows.sort(key=lambda r: r['score'])      # best (closest to zero) first
    return rows


def find_folders(suffixes, kind, patterns):
    """{suffix: [files]} for the selected Output_* folders."""
    folders = {}
    if patterns:
        wanted = []
        for pat in patterns:
            wanted.extend(sorted(Path(ROOT).glob(pat)))
        for f in wanted:
            folders.setdefault('files', []).append(f)
        return folders

    for outdir in sorted((ROOT).glob('Output_*')):
        suffix = '_' + outdir.name[len('Output_'):]
        if suffixes and not any(s.lower() in suffix.lower() for s in suffixes):
            continue
        files = sorted(outdir.glob(ACC_GLOB[kind]))
        if files:
            folders[suffix] = files
    return folders


# --------------------------------------------------------------------------
# plots
# --------------------------------------------------------------------------
def plot_folder(suffix: str, rows, outdir: Path, metric: str,
                top: int | None = None, show: bool = True,
                info: dict | None = None):
    """Bars of the final displacement + displacement histories, sorted by score."""
    shown = rows[:top] if top else rows
    n = len(shown)
    if n == 0:
        return None

    names = [r['file'].replace('.acc', '') for r in shown]
    finals = np.array([r['d_final'] for r in shown])
    scores = np.array([r['score'] for r in shown])

    norm = Normalize(vmin=scores.min(), vmax=max(scores.max(), 1e-12))
    cmap = plt.get_cmap('viridis_r')                  # best = yellow, worst = violet
    colors = [cmap(norm(s)) for s in scores]

    fig, (axb, axd) = plt.subplots(
        1, 2, figsize=(17, max(4.8, 0.34 * n + 2.2)),
        gridspec_kw=dict(width_ratios=[1.0, 1.7]))

    # ---------------- left: final displacement, sorted -------------------
    ypos = np.arange(n)
    axb.barh(ypos, finals, color=colors, edgecolor='k', lw=0.4, height=0.72)
    axb.axvline(0.0, color='k', lw=1.1)
    axb.set_yticks(ypos)
    axb.set_yticklabels(names, fontsize=8)
    axb.invert_yaxis()                                # best on top
    axb.set_xlabel(r'final displacement $d_{end}$ [cm]', fontsize=11)
    axb.set_title('final displacement (sorted, best = closest to 0)',
                  fontsize=12)
    axb.grid(axis='x', ls=':', lw=0.4, alpha=0.6)

    span = max(np.abs(finals).max(), 1e-6)
    for y, val in zip(ypos, finals):
        axb.text(val + 0.02 * span * np.sign(val or 1.0), y,
                 fmt_value(val), va='center', fontsize=7.5,
                 ha='left' if val >= 0 else 'right')
    axb.set_xlim(-1.35 * span, 1.35 * span)

    # ---------------- right: displacement histories ----------------------
    for r, col in zip(shown, colors):
        axd.plot(r['t'], r['d'], color=col, lw=0.7, alpha=0.95)
    axd.axhline(0.0, color='k', lw=1.1, zorder=5)              # zero line
    axd.set_xlabel('Time [s]', fontsize=11)
    axd.set_ylabel(r'$D$ [cm]', fontsize=11)
    axd.set_title('displacement (same order: best = yellow, worst = violet)',
                  fontsize=12)
    axd.grid(ls=':', lw=0.4, alpha=0.6)
    axd.set_xlim(0.0, max(r['t'][-1] for r in shown))

    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cbar = fig.colorbar(sm, ax=axd, pad=0.01, fraction=0.035)
    cbar.set_label('score ' + (r'$|d_{end}|$ [cm]' if metric == 'final'
                               else r'$|d_{end}|/\max|D|$'), fontsize=9)

    best, worst = shown[0], shown[-1]
    subtitle = ''
    if info:
        subtitle = f"\n{info['config']}  ->  {info['output_dir']}"
    fig.suptitle(
        f'{suffix}  -  {n}/{len(rows)} signals  |  '
        f'best: {best["file"]} (d_end = {fmt_value(best["d_final"])} cm)  |  '
        f'worst: {worst["file"]} (d_end = {fmt_value(worst["d_final"])} cm)'
        + subtitle, fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.93))

    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(outdir / f'FIG_DISP{suffix}.{ext}', bbox_inches='tight',
                    dpi=140)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


def plot_summary(summary, outdir: Path, metric: str, show: bool = True):
    """Median score of every folder, sorted."""
    if not len(summary):
        return None
    labels = [s['suffix'] for s in summary]
    values = [s['median_score'] for s in summary]

    fig, ax = plt.subplots(figsize=(11, max(4.0, 0.30 * len(labels) + 1.8)))
    ypos = np.arange(len(labels))
    bars = ax.barh(ypos, values, color='#4c72b0', edgecolor='k', lw=0.4)
    ax.set_yticks(ypos)
    ax.set_yticklabels(labels, fontsize=9)
    ax.invert_yaxis()
    ax.axvline(0.0, color='k', lw=1.0)
    ax.set_xlabel('median score ' + (r'$|d_{end}|$ [cm]' if metric == 'final'
                                     else r'$|d_{end}|/\max|D|$'), fontsize=11)
    ax.set_title('folders ranked by the median final displacement '
                 '(best = closest to 0)', fontsize=13)
    ax.grid(axis='x', ls=':', lw=0.4, alpha=0.6)
    for b, v in zip(bars, values):
        ax.text(v * 1.01, b.get_y() + b.get_height() / 2, f'{v:.2f}',
                va='center', fontsize=8)
    ax.set_xlim(0, max(values) * 1.15 if max(values) > 0 else 1)
    fig.tight_layout()

    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(outdir / f'FIG_DISP_summary.{ext}', bbox_inches='tight',
                    dpi=140)
    if show:
        plt.show()
    else:
        plt.close(fig)
    return fig


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main(argv=None):
    parser = argparse.ArgumentParser(
        description='Rank the matched accelerograms by their final displacement.')
    parser.add_argument('-c', '--config', action='append', default=None,
                        metavar='JSON',
                        help='project config JSON (repeatable): SUFFIX, '
                             'BASE_DIR and TARGET_FILE are read from it to '
                             'open Output<SUFFIX>. If omitted, all the '
                             'Output_* folders are scanned.')
    parser.add_argument('-n', '--num-files', type=int, default=None,
                        metavar='N',
                        help='rank only the first N signals (F001..FN). '
                             'Default: every .acc file found.')
    parser.add_argument('-k', '--kind', default='Corr', choices=['Corr', 'RUN4'],
                        help="accelerograms to read: 'Corr' -> Corr_RUN4*.acc "
                             "(default), 'RUN4' -> RUN4*.acc")
    parser.add_argument('-s', '--suffix', action='append', default=None,
                        metavar='TXT',
                        help='keep only the Output_ folders whose suffix '
                             'contains TXT (repeatable)')
    parser.add_argument('-f', '--files', action='append', default=None,
                        metavar='GLOB',
                        help='explicit glob(s) of .acc files (repeatable), '
                             'instead of scanning Output_*')
    parser.add_argument('-m', '--metric', default='final',
                        choices=['final', 'ratio'],
                        help="score: 'final' -> |d_end| (default), "
                             "'ratio' -> |d_end| / max|D|")
    parser.add_argument('--top', type=int, default=None, metavar='N',
                        help='plot only the N best signals of every folder')
    parser.add_argument('-o', '--outdir', default=None, metavar='DIR',
                        help='output directory (default: Figures_DISP/<kind>, '
                             'so that the Corr and RUN4 figures do not '
                             'overwrite each other)')
    parser.add_argument('--no-show', action='store_true',
                        help='do not open the figures, only save them')
    args = parser.parse_args(argv)

    outdir = Path(args.outdir) if args.outdir else (ROOT / 'Figures_DISP' / args.kind)
    show = not args.no_show
    if not show:
        matplotlib.use('Agg')

    if args.num_files is not None and args.num_files < 1:
        sys.exit('❌ --num-files must be >= 1')

    # ---------------- which folders? -----------------------------------
    folders, infos = {}, {}
    if args.config:
        for cfg_path in args.config:
            cfg = load_config(cfg_path)
            suffix, files, info = config_folder(cfg, args.kind, args.num_files)
            if args.suffix and not any(s.lower() in suffix.lower()
                                       for s in args.suffix):
                continue
            if not files:
                print(f"[skip] {suffix}: no {ACC_GLOB[args.kind]} in "
                      f"{info['output_dir']}")
                continue
            folders[suffix] = files
            infos[suffix] = info
            limit = ('all files' if info['num_files'] is None
                     else f'F001..F{info["num_files"]:03d}')
            print(f"📂 {suffix}: {len(files)} files from {info['output_dir']} "
                  f"(config {Path(cfg_path).name}, {limit})")
    else:
        folders = find_folders(args.suffix, args.kind, args.files)
        if args.num_files is not None:
            folders = {s: cap_files(fs, args.num_files)
                       for s, fs in folders.items()}
            folders = {s: fs for s, fs in folders.items() if fs}

    if not folders:
        sys.exit(f'❌ no {ACC_GLOB[args.kind]} files found in {ROOT}')

    summary, table = [], []
    for suffix, files in folders.items():
        rows = analyse(files, args.kind, args.metric)
        scores = np.array([r['score'] for r in rows])

        print(f'\n=== {suffix}  ({len(rows)} signals, {args.kind}) ===')
        print(f'{"rank":>4s}  {"file":<45s} {"d_end [cm]":>11s} '
              f'{"max|d| [cm]":>11s} {"score":>10s}')
        for i, r in enumerate(rows, 1):
            print(f'{i:>4d}  {r["file"]:<45s} {r["d_final"]:>11.4g} '
                  f'{r["d_max"]:>11.4g} {r["score"]:>10.4g}')
            table.append(dict(suffix=suffix, kind=args.kind, rank=i,
                              file=r['file'],
                              d_final_cm=round(r['d_final'], 6),
                              d_max_cm=round(r['d_max'], 6),
                              d_rms_cm=round(r['d_rms'], 6),
                              score=round(r['score'], 6)))

        plot_folder(suffix, rows, outdir, args.metric, args.top, show,
                    infos.get(suffix))
        summary.append(dict(suffix=suffix, median_score=float(np.median(scores)),
                            best=rows[0]['file'], worst=rows[-1]['file']))

    summary.sort(key=lambda s: s['median_score'])
    plot_summary(summary, outdir, args.metric, show)

    # ---- CSV with everything -------------------------------------------
    outdir.mkdir(parents=True, exist_ok=True)
    csv_path = outdir / f'displacement_ranking_{args.kind}.csv'
    with open(csv_path, 'w') as fh:
        fh.write('suffix,kind,rank,file,d_final_cm,d_max_cm,d_rms_cm,score\n')
        for r in table:
            fh.write(f'{r["suffix"]},{r["kind"]},{r["rank"]},{r["file"]},'
                     f'{r["d_final_cm"]},{r["d_max_cm"]},{r["d_rms_cm"]},'
                     f'{r["score"]}\n')

    print(f'\n✅ figures in {outdir}')
    print(f'✅ ranking table in {csv_path}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
