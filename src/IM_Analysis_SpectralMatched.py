#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# Copyright (C) 2010-2022 Maria LANCIERI
# Adapted from IM_Analysis_SpectralMatched.py using Visualize.py reading logic
# Processes the last matched accelerogram (RUN4_SMS_F001.acc)

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

import warnings
warnings.filterwarnings('ignore')
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy.signal import welch
from scipy.integrate import cumulative_trapezoid
import sys
import os
import json

import glob

import signal_analysis
import plot_par as ppr

tool = signal_analysis.mytools()

# ---------- load config from JSON file (passed as terminal argument) ----------
if len(sys.argv) < 2:
    print("Usage: python IM_Analysis_SpectralMatched.py <config.json>")
    sys.exit(1)
CONFIG_FILE = sys.argv[1]
if not os.path.exists(CONFIG_FILE):
    print(f"❌ Config file '{CONFIG_FILE}' not found.")
    sys.exit(1)
with open(CONFIG_FILE) as f:
    CONFIG = json.load(f)

SUFFIX = CONFIG["SUFFIX"]
INPUT_DIR = f"Input{SUFFIX}"
OUTPUT_DIR = f"Output{SUFFIX}"
TARGET_FILE = CONFIG.get("TARGET_FILE", f"target{SUFFIX}.tgt")
NUM_FILES = CONFIG["NUM_FILES"]
NUM_RUNS = CONFIG["NUM_RUNS"]

# ---------- scenario parameters (embedded in project_config.json) ----------
SCENARIO = CONFIG["SCENARIO"]
_event_name, _event_data = next(iter(SCENARIO["events"].items()))
SCENARIO_MAG = _event_data["magBT"]
SCENARIO_DIST = np.sqrt(_event_data["Epi"]**2 + _event_data["depth"]**2)

# --------------------------------------------------------------------------
# Reading functions (from Visualize.py)
# --------------------------------------------------------------------------

def read_target(filename):
    """Read target spectrum file (skip 3 header lines, columns: freq, amp)."""
    freq = []
    amp = []
    with open(filename) as spectra:
        for _ in range(3):
            next(spectra)
        for line in spectra:
            line = line.split()
            freq.append(np.float64(line[0]))
            amp.append(np.float64(line[3]))
    return np.array(freq), np.array(amp)


def read_rspout(filename, index, tpad):
    """Read RSPM output .rsp file: spectral data + metadata."""
    freq, target, computed, initial, tpeak = [], [], [], [], []
    text, text2 = "", ""
    freq_min = freq_max = 0.0
    print(filename)
    with open(filename) as spectra:
        for iii, lll in enumerate(spectra):
            if iii == 5:
                ttt = lll.split("in")
                text = "%s in\n%s\n" % (ttt[0], ttt[1])
            if iii == 14:
                ttt = lll.split("=")
                text2 = "%s\n%s\n" % (ttt[0], ttt[1])
            # Frequency range of spectral matching
            try:
                check_freq = lll.split()[0]
                if check_freq == 'Frequency':
                    freq_min = float(lll.split()[5])
                    freq_max = float(lll.split()[6])
            except Exception:
                pass
            if iii > index:
                freq.append(np.float64(lll.split()[0]))
                target.append(np.float64(lll.split()[2]))
                computed.append(np.float64(lll.split()[3]))
                initial.append(np.float64(lll.split()[4]))
                tpeak.append(np.float64(lll.split()[6]))

    freq = np.array(freq)
    target = np.array(target)
    computed = np.array(computed)
    initial = np.array(initial)
    tpeak = np.array(tpeak) - tpad
    return freq, target, computed, initial, tpeak, freq_min, freq_max, text, text2


def save_corrected_acc(time_array, acc_array, output_filename, **kwargs):
    """Save baseline corrected acceleration in .acc file format."""
    npts = len(acc_array)
    for key in kwargs:
        if key == 'delta_t': delta_t = kwargs[key]
        if key == 'npad': npad = kwargs[key]
    with open(output_filename, 'w') as f:
        # Line 0: header
        f.write("Baseline Corrected Acceleration\n")
        # Line 1: npts delta_t npad
        f.write(f"{npts} {delta_t} {npad}\n")
        # Line 2: empty/header
        f.write("\n")
        # Lines 3+: acceleration values
        for acc_val in acc_array:
            f.write(f"{acc_val:.6e}\n")
    print(f"Saved baseline corrected acceleration to {output_filename}")


def plot_para(place, par, sigma, par_seed, par_mtc, ax, bb):
    """Plot parameter comparison with prediction +/- sigma."""
    if bb == 0:
        ax.errorbar(place, par, yerr=sigma, fmt='o', color='k')
        ax.plot(place, par_seed, marker='o', color='red')
        ax.plot(place, par_mtc, marker='o', color='blue')
    else:
        ax.errorbar(place, par, yerr=sigma, fmt='o', color='k', label='RFS V.II prediction')
        ax.scatter(place, par_seed, marker='o', color='red', label='seed')
        ax.scatter(place, par_mtc, marker='o', color='blue', label='matched')
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles, labels, loc='lower left', bbox_to_anchor=(1, -0.0))


def make_param_figure(*, out_pdf, title, pga_pred, sig_pga, pgv_pred, sig_pgv,
                      ari_pred, sig_ari, husid_pred, sig_husid,
                      cav_pred, sig_cav,
                      pga_seed, pgv_seed, BTari_seed, husid_seed, BTcav_seed,
                      time_seed, aritime_seed, acc_seed, freq_seed, psa_seed,
                      pga, pgv, BTari, husid, BTcav,
                      time, aritime, acc, vel, spo, spo_dii,
                      freq, psa, To, dso):
    """Parameter comparison figure: seed vs matched vs GMPE prediction.

    The very same layout is used for two different data sets:
        * the baseline corrected waveform  (Corr_RUN4_*.acc)  -> FIGURE 2
        * the uncorrected RUN4 waveform                       -> FIGURE 3
    ``title`` states which data set the panel refers to.
    """
    print("\n=== Parameter comparison figure ->", out_pdf, "===")
    fig2 = plt.figure(figsize=(16, 8))
    gs1 = gridspec.GridSpec(4, 8)
    gs1.update(left=0.07, right=0.98, top=0.88, bottom=0.10, wspace=0.9)
    fig2.suptitle(title, fontsize=20, y=0.98)

    ax1 = fig2.add_subplot(gs1[0, 2:4])

    plot_para(1, pga_pred, sig_pga, np.log10(pga_seed), np.log10(pga), ax1, 0)
    plot_para(2, pgv_pred, sig_pgv, np.log10(pgv_seed), np.log10(pgv), ax1, 0)
    plot_para(3, ari_pred, sig_ari, np.log10(BTari_seed), np.log10(BTari), ax1, 0)
    plot_para(4, husid_pred, sig_husid, np.log10(husid_seed), np.log10(husid), ax1, 0)
    plot_para(5, cav_pred, sig_cav, np.log10(BTcav_seed), np.log10(BTcav), ax1, 1)
    print('PGA plotted', pga_pred, pga_seed, pga)
    print('PGV plotted', pgv_pred, pgv_seed, pgv)
    print('Arias plotted', ari_pred, BTari_seed, BTari)
    print('Husid plotted', husid_pred, husid_seed, husid)
    print('CAVbk plotted', cav_pred, BTcav_seed, BTcav)

    ax1.set_xticks([1, 2, 3, 4, 5])
    ax1.set_xticklabels(['PGA', 'PGV', 'Arias', 'Husid', 'CAVbk'])
    ax1.set_ylabel('Log10 Par')

    # Arias intensity comparison
    ax2 = fig2.add_subplot(gs1[0, 0:2])
    ax2.plot(time_seed[:len(aritime_seed)],
             aritime_seed * pga**2 / pga_seed**2, color='red')
    ax2.plot(time[:len(aritime)], aritime[:len(time)], color='blue')
    ax2.set_ylabel('Arias Intensity')

    # Acceleration
    ax3 = fig2.add_subplot(gs1[1, 0:5])
    ax3.plot(time[:len(acc)], acc)
    ax3.plot(time_seed[:len(acc_seed)], acc_seed, color='k', alpha=0.5)

    ax3.axhline(0, color='grey', lw=0.5)
    ax3.set_ylabel(r'$Acc [cm/s^{2}]$')

    # Velocity
    ax4 = fig2.add_subplot(gs1[2, 0:5])
    ax4.plot(time[:len(vel)], vel)
    ax4.axhline(0, color='grey', lw=0.5)
    ax4.set_ylabel(r'$Vel [cm/s]$')

    # Displacement
    ax5 = fig2.add_subplot(gs1[3, 0:5])
    ax5.plot(time[:len(spo)], spo, label='spo (baseline)')
    ax5.plot(time[:len(spo_dii)], spo_dii, color='green', lw=1.5,
             label='double integration of the acceleration')
    ax5.axhline(0, color='grey', lw=0.5)
    ax5.set_ylabel(r'$Disp [cm]$')
    ax5.set_xlabel('Time [s]')
    ax5.legend(fontsize=10, loc='lower left')

    # Response spectra comparison
    ax6 = fig2.add_subplot(gs1[2:4, 5:8])
    ax6.loglog(To, dso, color='k')
    ax6.loglog(To, dso * 0.80, ls='--', color='k')
    ax6.loglog(To, dso * 1.20, ls='--', color='k')
    ax6.loglog(freq, psa, color='blue')
    ax6.loglog(freq_seed, psa_seed, color='red')
    ax6.grid('both', color='grey', lw=0.2)
    ax6.set_xlabel('Frequency [Hz]')
    ax6.set_ylabel(r'$Spectral\ Amplitude\ [cm/s^{2}]$')

    # Quality check traffic lights
    ax7 = fig2.add_subplot(gs1[0:1, 5:8])

    ari_norm = BTari_seed * pga**2 / pga_seed**2
    AriCrit = np.abs(ari_norm - BTari) / BTari
    ax7.scatter(1, 1, marker='o', color='red' if AriCrit > 0.2 else 'green')

    ax7.scatter(2, 1, marker='o',
                color='green' if (pga_pred - sig_pga <= np.log10(pga) <= pga_pred + sig_pga) else 'red')
    ax7.scatter(3, 1, marker='o',
                color='green' if (pgv_pred - sig_pgv <= np.log10(pgv) <= pgv_pred + sig_pgv) else 'red')
    ax7.scatter(4, 1, marker='o',
                color='green' if (ari_pred - 2 * sig_ari <= np.log10(BTari) <= ari_pred + 2 * sig_ari) else 'red')
    ax7.scatter(5, 1, marker='o',
                color='green' if (husid_pred - 2 * sig_husid <= np.log10(husid) <= husid_pred + 2 * sig_husid) else 'red')
    ax7.scatter(6, 1, marker='o',
                color='green' if (cav_pred - 2 * sig_cav <= np.log10(BTcav) <= cav_pred + 2 * sig_cav) else 'red')
    ax7.scatter(7, 1, marker='o',
                color='green' if np.max(np.abs(psa - dso) / dso) < 0.15 else 'red')

    ax7.set_xticks([1, 2, 3, 4, 5, 6, 7])
    ax7.set_xticklabels(['Diff-Arias', 'PGA', 'PGV', 'Arias', 'Husid', 'CAVbk', 'Spec_Tol'])
    ax7.set_yticks([])

    fig2.savefig(out_pdf)
    plt.close(fig2)
    print("Saved:", out_pdf)


# --------------------------------------------------------------------------
# Target spectrum (shared across all runs)
# --------------------------------------------------------------------------
target_path = f"{INPUT_DIR}/{TARGET_FILE}"
print("\n=== Reading target spectrum ===")

To, dso = read_target(target_path)
dso = dso * 980  # convert to cm/s2

TTo = 1/To[::-1]           # periods
ddso = dso[::-1]          # PSA for periods
print("Target spectrum loaded, shape:", np.shape(To))
print ("Periods:", TTo, "Freaquencies:", To)

# --------------------------------------------------------------------------
# Loop over all RUN{NUM_RUNS}{SUFFIX}_FXXX files in OUTPUT_DIR
# --------------------------------------------------------------------------
last_run_pattern = f"RUN{NUM_RUNS}{SUFFIX}_F*.acc"
acc_files = sorted(glob.glob(os.path.join(OUTPUT_DIR, last_run_pattern)))

for acc_file in acc_files:
    """
    for count, acc_file in enumerate(acc_files, 1):
        if count > 10:
            print("\n--- Limit of 10 accelerograms reached, stopping ---")
            break
    """  
    basename = os.path.basename(acc_file)
    run_prefix = f"RUN{NUM_RUNS}{SUFFIX}_F"
    suffix = basename.replace(run_prefix, "").replace(".acc", "")

    last_run_tag = f"RUN{NUM_RUNS}{SUFFIX}_F{suffix}"
    rsp_file = os.path.join(OUTPUT_DIR, f"{last_run_tag}.rsp")
    # Find the actual seed file (file{suffix}_STATION_CHANNEL.acc)
    seed_prefix = f"file{suffix}_"
    seed_candidates = [f for f in os.listdir(INPUT_DIR) if f.startswith(seed_prefix) and f.endswith(".acc")]
    seed_file = os.path.join(INPUT_DIR, seed_candidates[0]) if seed_candidates else os.path.join(INPUT_DIR, f"file{suffix}.acc")
    trace_name = last_run_tag
    figname = f"Figures{SUFFIX}/FIG_IM_{last_run_tag}.pdf"
    figname2 = f"Figures{SUFFIX}/Tmatch_{last_run_tag}.pdf"
    figname3 = f"Figures{SUFFIX}/TmatchRAW_{last_run_tag}.pdf"
    os.makedirs(f"Figures{SUFFIX}", exist_ok=True)

    print(f"\n{'='*60}")
    print(f"  Processing {trace_name}")
    print(f"{'='*60}")

    # --------------------------------------------------------------------------
    # Read the matched accelerogram
    # --------------------------------------------------------------------------
    print("\n=== Reading matched accelerogram ===")
    time_match, acc_match_raw, tpad_match, tr_match = \
        tool.read_spectral_matched_RSPMATCH(acc_file, "Matched", pad_win=0)

    # Baseline / filter / integrate matched
    time_mtc, acc_mtc, vel_mtc, spo_mtc, fminu_mtc, fmaxu_mtc = \
        tool.baseline(acc_match_raw, time_match, const=1/980,  fmin = 0.01, adj=1,
                     starget=dso, freq_target=To)

    # Save baseline corrected matched acceleration
    # npad = 0: the written array is already padding-free (the RUN file was
    # read with pad_win=0), so the header must not declare any padding,
    # otherwise every reader would strip the first samples again.
    dt_mtc_val = time_mtc[1] - time_mtc[0]
    corr_mtc_file = os.path.join(OUTPUT_DIR, f"Corr_{last_run_tag}.acc")
    save_corrected_acc(time_mtc, acc_mtc, corr_mtc_file, delta_t=dt_mtc_val, npad=0)

    # --------------------------------------------------------------------------
    # Displacement of the CORRECTED waveform by plain double integration
    # (same computation as rank_displacement.py / mytools.read_wave:
    #  vel = int(a dt), disp = int(v dt); no baseline re-applied)
    # --------------------------------------------------------------------------
    delta_dii = time_mtc[1] - time_mtc[0]
    vel_dii = cumulative_trapezoid(acc_mtc) * delta_dii
    spo_dii = cumulative_trapezoid(vel_dii) * delta_dii          # [cm]
    pgd_dii = np.max(np.abs(spo_dii))
    print(f"PGD from double integration of the corrected acc = {pgd_dii:.3f} cm"
          f"   (final displacement = {spo_dii[-1]:+.3f} cm)")

    # --------------------------------------------------------------------------
    # Determine index from .rsp file (Scale TH Flag = 0 -> index 37)
    # --------------------------------------------------------------------------
    index = 37  # default for flag=0 (no scaling)
    with open(rsp_file) as f:
        for lll in f:
            if 'Scale TH Flag' in lll:
                if int(lll.split('=')[1].strip()) != 0:
                    index = 38
                break
    print("Index:", index)

    # --------------------------------------------------------------------------
    # Read the RSP output for spectral comparison
    # --------------------------------------------------------------------------
    print("\n=== Reading RSP output ===")
    freq_rsp, targ_rsp, comp_rsp, ini_rsp, tpeak, \
        freq_min, freq_max, text, text2 = read_rspout(rsp_file, index, tpad_match)

    # --------------------------------------------------------------------------
    # Compute intensity measures on the matched waveform via tool
    # --------------------------------------------------------------------------
    print("\n=== Processing matched waveform ===")

    pga_mtc = tool.pga()
    pgv_mtc = tool.pgv()
    pgd_mtc = tool.pgd()


    dt_mtc = time_mtc[1] - time_mtc[0]
    freq_welch, trace_welch = welch(acc_mtc, fs=(1.0 / dt_mtc), nperseg=1024)

    scav_mtc, scavtime_mtc, cav_mtc, cavtime_mtc, \
        bcav_mtc, bcavtime_mtc, BTcav_mtc = tool.cav(unit='cm/s2')


    ari_mtc, aritime_mtc, husid_mtc, BTari_mtc = tool.arias(unit='cm/s2')

    stock, X, Y, extent = tool.stockwell(acc_mtc, time_mtc)

    freq_mtc = To
    psa_mtc, psv_mtc, freq_mtc = tool.response(freq=freq_mtc)
    spi_mtc = tool.specint('sa')
    hous_mtc = tool.specint('psv')


    #--------------------------------------------------------------------------
    # Read the seed (original) accelerogram
    # --------------------------------------------------------------------------
    print("\n=== Reading seed accelerogram ===")
    time_seed, acc_seed_raw, tpad_seed, tr_seed = \
        tool.read_spectral_matched_RSPMATCH(seed_file, "Seed")

    # Baseline / filter / integrate seed
    time_seed_out, acc_seed, vel_seed, spo_seed, fminu_seed, fmaxu_seed = \
        tool.baseline(acc_seed_raw, time_seed, base='non', const=1/980)

      # --------------------------------------------------------------------------
    # Compute intensity measures on the seed waveform
    # --------------------------------------------------------------------------
    print("\n=== Processing seed waveform ===")

    pga_seed = tool.pga()
    pgv_seed = tool.pgv()
    pgd_seed = tool.pgd()

    scav_seed, scavtime_seed, cav_seed, cavtime_seed, \
        bcav_seed, bcavtime_seed, BTcav_seed = tool.cav(unit='cm/s2')

    ari_seed, aritime_seed, husid_seed, BTari_seed = tool.arias(unit='cm/s2')

    freq_seed = To
    psa_seed, psv_seed, freq_seed = tool.response(freq=freq_seed)
    spi_seed = tool.specint('sa')
    hous_seed = tool.specint('psv')

    # --------------------------------------------------------------------------
    # Scenario parameters (from scenario JSON)
    # --------------------------------------------------------------------------
    mag = SCENARIO_MAG
    dist = SCENARIO_DIST

    pga_pred, sig_pga = tool.reg_pga(mag, dist)
    pgv_pred, sig_pgv = tool.reg_pgv(mag, dist, "roc")
    ari_pred, sig_ari = tool.reg_arias(mag, dist)
    cav_pred, sig_cav = tool.reg_cav(mag, dist)
    husid_pred, sig_husid = tool.reg_dur(mag, dist)

    # --------------------------------------------------------------------------
    # FIGURE 1: Detailed IM analysis of the matched waveform
    # --------------------------------------------------------------------------

    fig = plt.figure(1, figsize=(25, 16))
    gs = gridspec.GridSpec(4, 4)
    gs.update(left=0.1, right=0.95, bottom=0.05, top=0.95, hspace=0.3, wspace=0.4)
    fsz = 18

    # Acceleration time-history
    ax0 = fig.add_subplot(gs[0, 0:2])
    ppr.plot_wave(ax0, time_mtc[:len(acc_mtc)], acc_mtc)

    ppr.add_im(ax0, "PGA", pga_mtc, 'cm/s^{2}', 0.65, 0.8)
    ax0.set_ylabel(r'$Acceleration [cm/s^{2}]$', fontsize=fsz)
    ax0.set_xlabel(r'$Time [s]$', fontsize=fsz)
    ax0.set_title("%s" % trace_name, fontsize=20)
    ylim_acc = 1.2 * np.max(np.abs(acc_mtc))
    ax0.set_ylim(-ylim_acc, ylim_acc)

    # Stockwell spectrogram
    ax00 = fig.add_subplot(gs[1, 0:2])
    ax00.set_ylabel(r'$Frequency [Hz]$', fontsize=fsz)
    ax00.set_xlabel(r'$Time [s]$', fontsize=fsz)
    cmap_plot = ppr.ccmap(plt.cm.plasma_r)
    ax00.imshow(np.abs(stock), interpolation="nearest", extent=extent, cmap=cmap_plot)
    print("Stock ext:", extent)
    ax00.axis('tight')
    ax00.set_yscale('log')
    ax00.tick_params(axis='both', labelsize=18)
    ax00.set_xlim(extent[0], extent[1])
    ax00.set_ylim(0.1, extent[3])

    # Velocity
    ax1 = fig.add_subplot(gs[2, 0:2])
    ppr.plot_wave(ax1, time_mtc[:len(vel_mtc)], vel_mtc)
    ppr.add_im(ax1, "PGV", pgv_mtc, 'cm/s', 0.65, 0.8)
    ax1.set_ylabel(r'$Velocity [cm/s]$', fontsize=fsz)
    ax1.set_xlabel(r'$Time [s]$', fontsize=fsz)
    ylim_vel = 1.2 * np.max(np.abs(vel_mtc))
    ax1.set_ylim(-ylim_vel, ylim_vel)

    # Displacement
    ax2 = fig.add_subplot(gs[3, 0:2])
    ppr.plot_wave(ax2, time_mtc[:len(spo_mtc)], spo_mtc)
    ax2.lines[-1].set_label('baseline corrected (spo_mtc)')
    ax2.plot(time_seed_out[:len(spo_seed)], spo_seed, color='red', alpha=0.5,
             label='seed (baseline non)')
    ax2.plot(time_mtc[:len(spo_dii)], spo_dii, color='green', lw=1.5,
             label='double integration of corrected acc')
    ppr.add_im(ax2, "PGD", pgd_mtc, 'cm', 0.65, 0.8)
    ppr.add_im(ax2, "PGD dbl", pgd_dii, 'cm', 0.65, 0.62)
    ax2.set_ylabel(r'$Displacement [cm]$', fontsize=fsz)
    ax2.set_xlabel(r'$Time [s]$', fontsize=fsz)
    ylim_spo = 1.2 * max(np.max(np.abs(spo_mtc)), np.max(np.abs(spo_dii)),
                         np.max(np.abs(spo_seed)))
    ax2.set_ylim(-ylim_spo, ylim_spo)
    ax2.legend(fontsize=13, loc='lower left', framealpha=0.9)

    # CAV
    ax3 = fig.add_subplot(gs[0, 2])
    ppr.plot_wave(ax3, time_mtc[:len(bcavtime_mtc)], bcavtime_mtc[:len(time_mtc)], color="r")
    ppr.add_im(ax3, "BCAV", bcav_mtc, 'cm/s', 0.05, 0.75)
    ppr.plot_wave(ax3, time_mtc[:len(scavtime_mtc)], scavtime_mtc[:len(time_mtc)], color="b")
    ppr.add_im(ax3, "SCAV", scav_mtc, 'cm/s', 0.05, 0.90)
    ppr.plot_wave(ax3, time_mtc[:len(cavtime_mtc)], cavtime_mtc[:len(time_mtc)])
    ppr.add_im(ax3, "CAV", cav_mtc, 'cm/s', 0.05, 0.60)
    ax3.set_ylabel(r'$CAV [cm/s]$', fontsize=fsz)
    ax3.set_xlabel(r'$Time [s]$', fontsize=fsz)
    ax3.set_ylim(bottom=0)

    # PSD
    ax4 = fig.add_subplot(gs[1, 2])
    ax4.set_xscale('log')
    ppr.plot_wave(ax4, freq_welch, trace_welch)
    ax4.axvspan(0.05, fminu_mtc, facecolor='grey', alpha=0.5)
    ax4.axvspan(fmaxu_mtc, 50, facecolor='grey', alpha=0.5)
    ax4.set_ylabel(r'$PSD Amplitude [cm/s]$', fontsize=fsz)
    ax4.set_xlabel(r'$Frequence [Hz]$', fontsize=fsz)
    ax4.set_ylim(bottom=0)
    ax4.set_xlim(0.05, 50)

    # Response spectrum log-log
    ax5 = fig.add_subplot(gs[2, 2])
    ax5.set_xscale('log')
    ax5.set_yscale('log')
    ppr.plot_wave(ax5, freq_mtc, psa_mtc, yscale='log')
    ppr.plot_wave(ax5, To, dso, yscale='log')
    ax5.axvspan(0.05, fminu_mtc, facecolor='grey', alpha=0.5)
    ax5.axvspan(fmaxu_mtc, 50, facecolor='grey', alpha=0.5)
    ax5.set_ylabel(r'$SA [cm/s^{2}]$', fontsize=fsz)
    ax5.set_xlabel(r'$Frequency [Hz]$', fontsize=fsz)
    ax5.set_ylim(bottom=0)
    ax5.grid(which='both')
    ax5.set_xlim(0.05, 50)

    # Arias intensity
    ax6 = fig.add_subplot(gs[0, 3])
    ppr.plot_wave(ax6, time_mtc[:len(aritime_mtc)], aritime_mtc[:len(time_mtc)])
    ppr.add_im(ax6, "Arias", ari_mtc, 'cm/s', 0.55, 0.1)
    ppr.add_im(ax6, "Husid", husid_mtc, "s", 0.55, 0.3)
    ax6.set_ylabel(r'$Arias [cm/s]$', fontsize=fsz)
    ax6.set_xlabel(r'$Time [s]$', fontsize=fsz)
    ax6.set_ylim(bottom=0)

    # Spectral intensity (SA vs period)
    ax7 = fig.add_subplot(gs[1, 3])
    ax7.set_xscale('log')
    ppr.plot_wave(ax7, 1.0 / freq_mtc[::-1], psa_mtc[::-1])
    ppr.int_surf(ax7, 0.1, 2.5, 1.0 / freq_mtc[::-1], psa_mtc[::-1])
    ppr.add_im(ax7, "SPI", spi_mtc, 'cm/s', 0.55, 0.9)
    ax7.set_ylabel(r'$SA [cm/s^{2}]$', fontsize=fsz)
    ax7.set_xlabel(r'$Period [s]$', fontsize=fsz)
    ax7.set_ylim(bottom=0)

    # Housner intensity
    ax8 = fig.add_subplot(gs[2, 3])
    ax8.set_xscale('log')
    ppr.plot_wave(ax8, 1.0 / freq_mtc[::-1], psv_mtc[::-1])
    ppr.int_surf(ax8, 0.1, 2.5, 1.0 / freq_mtc[::-1], psv_mtc[::-1])
    ppr.add_im(ax8, "HI", hous_mtc, 'cm', 0.55, 0.9)
    ax8.set_ylabel(r'$PSV  [cm/s]$', fontsize=fsz)
    ax8.set_xlabel(r'$Period [s]$', fontsize=fsz)
    ax8.set_ylim(bottom=0)

    # Response spectrum linear (SA vs period)
    ax5b = fig.add_subplot(gs[3, 2])
    ax5b.set_xscale('log')
    ax5b.set_yscale('linear')
    ppr.plot_wave(ax5b, 1.0 / freq_mtc[::-1], psa_mtc[::-1], yscale='linear')
    ppr.plot_wave(ax5b, TTo, ddso, yscale='lin')
    ax5b.axvspan(0.03, 4, facecolor='grey', alpha=0.5)
    ax5b.set_ylabel(r'$SA [cm/s^{2}]$', fontsize=fsz)
    ax5b.set_xlabel(r'$Period [s]$', fontsize=fsz)
    ax5b.set_ylim(bottom=0)
    ax5b.grid(which='both')
    ax5b.set_xlim(0.001, 200)

    plt.savefig(figname)
    plt.close()
    print("Saved:", figname)

    # --------------------------------------------------------------------------
    # FIGURE 2: parameter comparison on the CORR waveform
    #           (= RUN{NUM_RUNS} after baseline correction, i.e. Corr_RUN*.acc)
    # --------------------------------------------------------------------------
    make_param_figure(
        out_pdf=figname2,
        title=(f"{last_run_tag}  —  CORR: RUN{NUM_RUNS} waveform with "
               f"baseline correction"),
        pga_pred=pga_pred, sig_pga=sig_pga,
        pgv_pred=pgv_pred, sig_pgv=sig_pgv,
        ari_pred=ari_pred, sig_ari=sig_ari,
        husid_pred=husid_pred, sig_husid=sig_husid,
        cav_pred=cav_pred, sig_cav=sig_cav,
        pga_seed=pga_seed, pgv_seed=pgv_seed, BTari_seed=BTari_seed,
        husid_seed=husid_seed, BTcav_seed=BTcav_seed,
        time_seed=time_seed, aritime_seed=aritime_seed, acc_seed=acc_seed,
        freq_seed=freq_seed, psa_seed=psa_seed,
        pga=pga_mtc, pgv=pgv_mtc, BTari=BTari_mtc, husid=husid_mtc,
        BTcav=BTcav_mtc,
        time=time_mtc, aritime=aritime_mtc, acc=acc_mtc, vel=vel_mtc,
        spo=spo_mtc, spo_dii=spo_dii,
        freq=freq_mtc, psa=psa_mtc, To=To, dso=dso,
    )

    # --------------------------------------------------------------------------
    # FIGURE 3: same figure, but on the RUN{NUM_RUNS} waveform WITHOUT the
    #           baseline correction (base='non': detrend + taper only, the same
    #           treatment applied to the seed waveform)
    # --------------------------------------------------------------------------
    print(f"\n=== Re-processing RUN{NUM_RUNS} without baseline correction ===")
    time_run, acc_run_raw, tpad_run, tr_run = \
        tool.read_spectral_matched_RSPMATCH(acc_file, "Matched", pad_win=0)

    time_run, acc_run, vel_run, spo_run, fminu_run, fmaxu_run = \
        tool.baseline(acc_run_raw, time_run, base='non', const=1/980)

    pga_run = tool.pga()
    pgv_run = tool.pgv()
    pgd_run = tool.pgd()

    scav_run, scavtime_run, cav_run, cavtime_run, \
        bcav_run, bcavtime_run, BTcav_run = tool.cav(unit='cm/s2')

    ari_run, aritime_run, husid_run, BTari_run = tool.arias(unit='cm/s2')

    psa_run, psv_run, freq_run = tool.response(freq=To)

    delta_run = time_run[1] - time_run[0]
    vel_dii_run = cumulative_trapezoid(acc_run) * delta_run
    spo_dii_run = cumulative_trapezoid(vel_dii_run) * delta_run
    print(f"PGD (RUN{NUM_RUNS}, no correction) = {np.max(np.abs(spo_run)):.3f} cm"
          f"   double integration = {np.max(np.abs(spo_dii_run)):.3f} cm")

    make_param_figure(
        out_pdf=figname3,
        title=(f"{last_run_tag}  —  RUN{NUM_RUNS}: raw waveform, NO baseline "
               f"correction"),
        pga_pred=pga_pred, sig_pga=sig_pga,
        pgv_pred=pgv_pred, sig_pgv=sig_pgv,
        ari_pred=ari_pred, sig_ari=sig_ari,
        husid_pred=husid_pred, sig_husid=sig_husid,
        cav_pred=cav_pred, sig_cav=sig_cav,
        pga_seed=pga_seed, pgv_seed=pgv_seed, BTari_seed=BTari_seed,
        husid_seed=husid_seed, BTcav_seed=BTcav_seed,
        time_seed=time_seed, aritime_seed=aritime_seed, acc_seed=acc_seed,
        freq_seed=freq_seed, psa_seed=psa_seed,
        pga=pga_run, pgv=pgv_run, BTari=BTari_run, husid=husid_run,
        BTcav=BTcav_run,
        time=time_run, aritime=aritime_run, acc=acc_run, vel=vel_run,
        spo=spo_run, spo_dii=spo_dii_run,
        freq=freq_run, psa=psa_run, To=To, dso=dso,
    )
