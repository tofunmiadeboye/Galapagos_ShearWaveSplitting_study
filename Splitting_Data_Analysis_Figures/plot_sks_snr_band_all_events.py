# Ensure all necessary libraries and modules are imported
import argparse
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import sks_snr_band as sb

# Set station code, channel, and minimum peak SNR for analysis... 
Station_Name = 'G31' # station code, e.g. 'G31', 'G32', 'G33', 'G34', 'G35'
Channels = 'HH1' # channel code, e.g. 'HH1', 'HH2', 'HHZ', 'EH1', 'EH2', 'EHZ'
Min_Peak_SNR = 2.0 # minimum peak SNR (dB) to include in the plot

# Set up matplotlib parameters for consistent styling... 
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.size': 13, 'axes.titlesize': 14, 'axes.labelsize': 14,
    'font.weight': 'bold', 'axes.titleweight': 'bold', 'axes.labelweight': 'bold',
    'xtick.labelsize': 12, 'ytick.labelsize': 12, 'legend.fontsize': 11,
    'axes.linewidth': 0.6, 'lines.linewidth': 1.0,
    'grid.linewidth': 0.4, 'grid.alpha': 0.35, 'legend.frameon': False,
    'savefig.dpi': 400,
})

# Function to analyze all events for a given station and channel, returning results with peak SNR and recommended frequency band
def analyse_all_events():
    origins = sb.load_origins(Station_Name)
    number_of_events = 0 # count the number of candidate events that pass the initial criteria
    results = []
    for event in sb.list_events(Station_Name, Channels):
        trace = sb.load_trace(Station_Name, event, Channels)
        if not sb.is_candidate(trace):
            continue
        number_of_events += 1
        if event not in origins:
            continue
        try:
            windows = sb.phase_windows(trace, *origins[event])
            if windows is None:
                continue
            spec = sb.snr_spectrum(trace, windows['noise'], windows['signal'])
            fit = sb.fit_snr_band(spec['freqs'], spec['snr'])
        except Exception as e:
            print(f'  {event}: failed ({e})')
            continue
        if fit is None:
            continue
        sac = trace.stats.sac
        results.append(dict(event=event, magnitude=float(sac.mag), distance_deg=float(sac.gcarc),
                            peak_snr_db=fit['peak_snr'], peak_freq_hz=fit['peak_freq'],
                            band_lo_hz=fit['band_lo'], band_hi_hz=fit['band_hi']))
    print(f'{Station_Name} {Channels}: {number_of_events} candidate events, '
          f'{len(results)} with a skew-normal fit')
    return results

# Function to save the results to a CSV file
def save_table(results, path):
    with open(path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        writer.writeheader()
        for r in results:
            writer.writerow({k: (f'{v:.4f}' if isinstance(v, float) else v) for k, v in r.items()})

# Function to plot the SNR vs. recommended frequency band for all events
def plot(results, path):
    shown = [r for r in results if r['peak_snr_db'] >= Min_Peak_SNR]
    print(f'{len(shown)} events with peak SNR >= {Min_Peak_SNR} dB are plotted')

    fig, ax = plt.subplots(figsize=(sb.mm2in(sb.DOUBLE_COLUMN_MM), sb.mm2in(95)))
    fig.suptitle(f'SNR characteristics of events from station {Station_Name}',
                 fontsize=14, fontweight='bold', y=0.98)

    norm = mcolors.Normalize(vmin=min(r['magnitude'] for r in shown),
                             vmax=max(r['magnitude'] for r in shown))
    cmap = plt.cm.viridis

    for r in shown:
        color = cmap(norm(r['magnitude']))
        snr = r['peak_snr_db']
        # recommended band, with end caps
        ax.plot([r['band_lo_hz'], r['band_hi_hz']], [snr, snr],
                color=color, lw=1.4, alpha=0.9, solid_capstyle='round')
        cap = 0.05 * snr
        for edge in (r['band_lo_hz'], r['band_hi_hz']):
            ax.plot([edge, edge], [snr - cap, snr + cap], color=color, lw=1.0)
        ax.scatter(r['peak_freq_hz'], snr, color=color, s=22,
                   zorder=5, edgecolor='black', linewidth=0.3)

    fit_lo, fit_hi = sb.FIT_BAND
    ax.set_xscale('log')
    ax.set_xlim(fit_lo * 0.8, fit_hi * 1.5)
    ax.set_ylim(bottom=Min_Peak_SNR)
    ax.set_xlabel('Frequency (Hz)')
    ax.set_ylabel('Peak SNR (dB)')

    # you can limit the range of the fitting band
    ax.axvline(fit_lo, color=sb.C_GUIDE, lw=0.7, ls='--', alpha=0.6)
    ax.axvline(fit_hi, color=sb.C_GUIDE, lw=0.7, ls='--', alpha=0.6)
    ax.grid(True, which='both', ls=':')
    ax.text(0.02, 0.95, f'n = {len(shown)} events', transform=ax.transAxes,
            fontsize=12, fontweight='bold', va='top', ha='left')
    ax.text(-0.07, 1.04, 'd)', transform=ax.transAxes,
            fontsize=16, fontweight='bold', va='bottom', ha='right')

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, pad=0.015)
    cbar.set_label(r'Magnitude ($\mathregular{M_w}$)', fontsize=14, fontweight='normal')
    cbar.ax.yaxis.set_major_locator(MultipleLocator(0.4))
    cbar.ax.tick_params(labelsize=8)
    for t in cbar.ax.get_yticklabels():
        t.set_fontweight('bold')

    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(path)
    plt.close(fig)
    print(f'Saved {path}')

# Function to main function to load origins and plot for each channel
def main():
    global Station_Name, Channels, Min_Peak_SNR
    parser = argparse.ArgumentParser(description='Peak SNR vs recommended frequency band for all events at one station.')
    parser.add_argument('station', nargs='?', default=Station_Name, help=f'station code (default {Station_Name})')
    parser.add_argument('--channel', default=Channels, help=f'channel code (default {Channels})')
    parser.add_argument('--min-snr', type=float, default=Min_Peak_SNR, help=f'minimum peak SNR in dB (default {Min_Peak_SNR})')
    args = parser.parse_args()
    Station_Name, Channels, Min_Peak_SNR = args.station, args.channel, args.min_snr
    results = analyse_all_events()
    if not results:
        raise SystemExit('No event gave a usable fit')
    sb.FIG_DIR.mkdir(exist_ok=True)
    base = sb.FIG_DIR / f'sks_snr_band_{Station_Name}_{Channels}'
    save_table(results, base.with_suffix('.csv'))
    plot(results, base.with_suffix('.pdf'))


if __name__ == '__main__':
    main()
