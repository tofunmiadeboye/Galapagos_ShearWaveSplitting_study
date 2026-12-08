# Ensure all necessary libraries and modules are imported
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from obspy import UTCDateTime
import sks_snr_band as sb

# SNR of every Good and Fair split in the splitting table, at every station
# (minus any in Exclude_Stations). For each split the
# same analysis as plot_sks_snr_single_event.py is run (STFT noise/signal power,
# skew-normal fit), on HH1 and HH2. Splits whose peak SNR on Flag_Channel is below
# Min_Peak_SNR (the same 2 dB cut as panel d), or that have no fit at all, are flagged.
# Waveforms: input/waveforms/<STA>/, origins: input/event_origins_<STA>.csv
# Run: python3 plot_sks_snr_all_splits.py
Split_Table = sb.Input_dir / 'splitting_results.xlsx'
Exclude_Stations = []   # stations to leave out, e.g. ['G31', 'G32']
Channels = ['HH1', 'HH2']      # horizontal channels analysed
Flag_Channel = 'HH1'           # channel used for the flag and for the band panel (as in panel d)
Min_Peak_SNR = 2.0             # dB; splits below this are flagged

C_QUALITY = {'Good': '#0072B2', 'Fair': '#D55E00'}
M_QUALITY = {'Good': 'o', 'Fair': 's'}

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 10,
    'font.weight': 'bold', 'axes.titleweight': 'bold', 'axes.labelweight': 'bold',
    'xtick.labelsize': 8.5, 'ytick.labelsize': 7.5, 'legend.fontsize': 8.5,
    'axes.linewidth': 0.6, 'grid.linewidth': 0.4, 'grid.alpha': 0.35,
    'legend.frameon': False, 'savefig.dpi': 400,
})

# Function to read the Good and Fair splits from the splitting table
def read_splits():
    df = pd.read_excel(Split_Table, sheet_name='Sheet1')
    df['Manual'] = df['Manual'].astype(str).str.strip()
    df = df[df['Manual'].isin(['Good', 'Fair']) & ~df['Station'].isin(Exclude_Stations)]
    df['time'] = pd.to_datetime(df['Date'], format='%d-%b-%Y %H:%M:%S')
    return df.sort_values(['Station', 'time', 'Phase'], kind='stable').reset_index(drop=True)

# Function to find the waveform (event ID) of a split: the file of that station
# starting within 60 s after the event time given in the table
def find_event(station, table_time):
    for event in sb.list_events(station, Flag_Channel):
        if -30 < UTCDateTime(event) - table_time < 60:
            return event
    return None

# Function to run the SNR analysis of one split on each channel
def analyse_split(row):
    station = row['Station']
    table_time = UTCDateTime(pd.to_datetime(row['Date'], format='%d-%b-%Y %H:%M:%S').isoformat())
    event = find_event(station, table_time)
    out = dict(station=station, date=table_time.strftime('%Y-%m-%d %H:%M:%S'), event=event,
               phase=row['Phase'], quality=row['Manual'], magnitude=float(row['Mw']),
               distance_deg=float(row['Distance']), backazimuth=float(row['Backazimuth']))
    if event is None:
        print(f'  {station} {row["Date"]}: no waveform found')
        return out
    origin_time, depth_km = sb.load_origins(station)[event]
    out['depth_km'] = depth_km      # catalog depth used for the travel times
    for ch in Channels:
        trace = sb.load_trace(station, event, ch)
        windows = sb.phase_windows(trace, origin_time, depth_km)
        fit = None
        if windows is not None:
            spec = sb.snr_spectrum(trace, windows['noise'], windows['signal'])
            fit = sb.fit_snr_band(spec['freqs'], spec['snr'])
        out[f'peak_snr_db_{ch}'] = fit['peak_snr'] if fit else np.nan
        out[f'peak_freq_hz_{ch}'] = fit['peak_freq'] if fit else np.nan
        out[f'band_lo_hz_{ch}'] = fit['band_lo'] if fit else np.nan
        out[f'band_hi_hz_{ch}'] = fit['band_hi'] if fit else np.nan
    snr = out[f'peak_snr_db_{Flag_Channel}']
    out['flag'] = 'no fit' if np.isnan(snr) else (f'< {Min_Peak_SNR:g} dB' if snr < Min_Peak_SNR else '')
    return out

# Function to save the results to a CSV file
def save_table(results, path):
    keys = list(dict.fromkeys(k for r in results for k in r))
    with open(path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        for r in results:
            writer.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v) for k, v in r.items()})

# Function to plot peak SNR (left) and recommended band (right), one row per split
def plot(results, path):
    n = len(results)
    fig, (ax_snr, ax_band) = plt.subplots(
        1, 2, sharey=True, figsize=(sb.mm2in(sb.DOUBLE_COLUMN_MM), sb.mm2in(30 + 4.1 * n)),
        gridspec_kw=dict(width_ratios=[1, 1.25], wspace=0.06))
    y = np.arange(n)[::-1]    # first split at the top

    # light grey bands behind alternate stations, so splits of one station read together
    stations = [r['station'] for r in results]
    shade, prev = False, None
    for yi, sta in zip(y, stations):
        if sta != prev:
            shade, prev = not shade, sta
        if shade:
            for ax in (ax_snr, ax_band):
                ax.axhspan(yi - 0.5, yi + 0.5, color='#000000', alpha=0.045, lw=0, zorder=0)

    other = [c for c in Channels if c != Flag_Channel][0]
    snr_vals = []
    for yi, r in zip(y, results):
        c, m = C_QUALITY[r['quality']], M_QUALITY[r['quality']]
        s1, s2 = r.get(f'peak_snr_db_{Flag_Channel}', np.nan), r.get(f'peak_snr_db_{other}', np.nan)
        snr_vals += [v for v in (s1, s2) if not np.isnan(v)]
        if not (np.isnan(s1) or np.isnan(s2)):
            ax_snr.plot([s1, s2], [yi, yi], color='#999999', lw=0.6, zorder=2)
        if not np.isnan(s2):
            ax_snr.scatter(s2, yi, s=22, marker=m, facecolor='white', edgecolor=c, lw=0.9, zorder=3)
        if not np.isnan(s1):
            ax_snr.scatter(s1, yi, s=24, marker=m, color=c, edgecolor='white', lw=0.4, zorder=4)
        lo, hi = r.get(f'band_lo_hz_{Flag_Channel}', np.nan), r.get(f'band_hi_hz_{Flag_Channel}', np.nan)
        if not np.isnan(lo):
            ax_band.plot([lo, hi], [yi, yi], color=c, lw=1.6, solid_capstyle='round', zorder=3)
            ax_band.scatter(r[f'peak_freq_hz_{Flag_Channel}'], yi, s=20, marker=m, color=c,
                            edgecolor='black', lw=0.3, zorder=4)
        if r['flag']:
            ax_snr.text(0.985, yi, r['flag'], transform=ax_snr.get_yaxis_transform(),
                         ha='right', va='center', fontsize=7.5, color='#333333')

    # panel a) peak SNR; the region below the threshold is shaded
    xmin = min(min(snr_vals) - 1.5, -1)
    xmax = max(snr_vals) + 1.5
    ax_snr.axvspan(xmin, Min_Peak_SNR, color=sb.C_GUIDE, alpha=0.16, lw=0, zorder=1)
    ax_snr.axvline(Min_Peak_SNR, color=sb.C_GUIDE, lw=0.8, ls='--', zorder=1)
    ax_snr.axvline(0, color='black', lw=0.5, zorder=1)
    ax_snr.set_xlim(xmin, xmax)
    ax_snr.set_xlabel('Peak SNR (dB)')
    ax_snr.set_title('a) Peak SNR of the fit', loc='left')
    ax_snr.grid(True, axis='x', ls=':')

    # panel b) recommended band on Flag_Channel
    fit_lo, fit_hi = sb.FIT_BAND
    ax_band.set_xscale('log')
    ax_band.set_xlim(fit_lo * 0.8, fit_hi * 1.25)
    for edge in (fit_lo, fit_hi):
        ax_band.axvline(edge, color=sb.C_GUIDE, lw=0.7, ls='--', alpha=0.6)
    ax_band.set_xlabel('Frequency (Hz)')
    ax_band.set_title(f'b) Recommended band ({int(sb.BAND_COVERAGE * 100)}%), {Flag_Channel}', loc='left')
    ax_band.grid(True, axis='x', which='both', ls=':')

    labels = [f'{r["station"]}  {UTCDateTime(r["date"]).strftime("%d %b %Y")}  {r["phase"]}'
              for r in results]
    ax_snr.set_yticks(y)
    ax_snr.set_yticklabels(labels)
    ax_snr.set_ylim(-0.7, n - 0.3)
    ax_snr.tick_params(axis='y', length=0)
    ax_band.tick_params(axis='y', length=0)

    # event information to the right of panel b: epicentral distance, magnitude, depth
    columns = [('Δ (°)', lambda r: f'{r["distance_deg"]:.0f}'),
               ('M$_\\mathbf{w}$', lambda r: f'{r["magnitude"]:.1f}'),
               ('Depth\n(km)', lambda r: f'{r["depth_km"]:.0f}' if 'depth_km' in r else '–')]
    for i, (head, value) in enumerate(columns):
        x = 1.07 + 0.13 * i
        ax_band.text(x, 1.005, head, transform=ax_band.transAxes, ha='center', va='bottom',
                     fontsize=8.5, fontweight='bold')
        for yi, r in zip(y, results):
            ax_band.text(x, yi, value(r), transform=ax_band.get_yaxis_transform(),
                         ha='center', va='center', fontsize=7.5, fontweight='normal')

    n_good = sum(r['quality'] == 'Good' for r in results)
    n_flag = sum(bool(r['flag']) for r in results)
    handles = [Line2D([], [], ls='', marker=M_QUALITY[q], color=C_QUALITY[q], markersize=6,
                      label=f'{q} ({n_good if q == "Good" else n - n_good})') for q in ('Good', 'Fair')]
    handles += [Line2D([], [], ls='', marker='o', color='#555555', markersize=6, label=f'{Flag_Channel} (filled)'),
                Line2D([], [], ls='', marker='o', markerfacecolor='white', markeredgecolor='#555555',
                       markersize=6, label=f'{other} (open)')]
    fig.legend(handles=handles, loc='upper center', ncol=4,
               bbox_to_anchor=(0.55, 1.0 - sb.mm2in(8) / fig.get_figheight()),
               handletextpad=0.3, columnspacing=1.4)
    fig.suptitle(f'SKS SNR of all Good and Fair splits: {n} splits at '
                 f'{len(set(stations))} stations, {n_flag} below {Min_Peak_SNR:g} dB or without a fit '
                 f'on {Flag_Channel}', fontsize=10, y=1.0 - sb.mm2in(3) / fig.get_figheight())
    fig.subplots_adjust(left=0.2, right=0.84, bottom=sb.mm2in(14) / fig.get_figheight(),
                        top=1 - sb.mm2in(22) / fig.get_figheight())
    fig.savefig(path)
    plt.close(fig)
    print(f'Saved {path}')

# Function to main function to analyse every split, save the table and plot
def main():
    results = [analyse_split(row) for _, row in read_splits().iterrows()]
    sb.FIG_DIR.mkdir(exist_ok=True)
    base = sb.FIG_DIR / 'sks_snr_all_splits'
    save_table(results, base.with_suffix('.csv'))
    plot(results, base.with_suffix('.pdf'))
    flagged = [r for r in results if r['flag']]
    print(f'\n{len(results)} Good/Fair splits; {len(flagged)} flagged on {Flag_Channel}:')
    for r in flagged:
        other = r.get(f'peak_snr_db_{Channels[1]}', np.nan)
        print(f'  {r["station"]} {r["date"]} {r["phase"]:4s} {r["quality"]:4s}  '
              f'{Flag_Channel} {r.get(f"peak_snr_db_{Flag_Channel}", np.nan):6.2f} dB, '
              f'{Channels[1]} {other:6.2f} dB  ({r["flag"]})')

if __name__ == '__main__':
    main()
