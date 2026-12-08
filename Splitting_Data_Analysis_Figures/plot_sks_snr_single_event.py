# Ensure all necessary libraries and modules are imported
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sks_snr_band as sb

# Set station code, the two events to compare, and channels to analyze.
# Each event is shown in its own column: a "Good" and a "Fair" split recorded
# at the same station. At G31 the splits are
#   Good: 20230520T015107 (Mw 7.1, SKS), 20230726T124441 (Mw 6.4, SKS), 20231122T044741 (Mw 6.7, SKKS)
#   Fair: 20230918T132127 (Mw 6.3, SKS)
# At G32:
#   Good: 20230520T015107 (Mw 7.2, SKS)
#   Fair: 20231122T044741 (Mw 6.7, SKKS)
# G51 and G52 have only a Fair split, so their figure has a single column:
#   G51 Fair: 20230403T030702 (Mw 6.6, SKS)
#   G52 Fair: 20240414T205633 (Mw 6.5, SKS)
# Splits with peak SNR below 2 dB on HH1 (from plot_sks_snr_all_splits.py):
#   G01 Good: 20240417T141451 (Mw 6.3, SKS), Fair: 20240404T031634 (Mw 6.1, SKS)
#   G13 Fair: 20240123T143351 (Mw 6.3, SKS)
#   G19 Good: 20231127T214651 (Mw 6.5, SKS)
#   G45 Fair: 20240108T204848 (Mw 6.7, SKKS)
# At G41:
#   Good: 20230520T015107 (Mw 7.2, SKS), Fair: 20240323T202214 (Mw 6.9, SKS)
# (split quality, event ID) for each station: left column, right column
Station_Events = {
    'G31': [('Good', '20230520T015107'), ('Fair', '20230918T132127')],
    'G32': [('Good', '20230520T015107'), ('Fair', '20231122T044741')],
    'G51': [('Fair', '20230403T030702')],
    'G52': [('Fair', '20240414T205633')],
    'G01': [('Good', '20240417T141451'), ('Fair', '20240404T031634')],
    'G13': [('Fair', '20240123T143351')],
    'G19': [('Good', '20231127T214651')],
    'G45': [('Fair', '20240108T204848')],
    'G41': [('Good', '20230520T015107'), ('Fair', '20240323T202214')],
}
# Station code: G31 by default, or give it when running, e.g. python3 plot_sks_snr_single_event.py G32
Station_Name = sys.argv[1] if len(sys.argv) > 1 else 'G31'
Events = Station_Events[Station_Name]
# Stations whose Good and Fair SNR panels use the same y-axis scale, so the two
# events can be compared directly; every other station scales each panel to its own data
Same_SNR_Scale = ['G41']
Channels = ['HH1', 'HH2', 'HHZ'] # station channels, e.g. 'HH1', 'HH2', 'HHZ', 'EH1', 'EH2', 'EHZ'

# Font sizes match panel d (plot_sks_snr_band_all_events.py: titles and axis labels
# 14 pt, ticks 12 pt, legend 11 pt, text 12 pt), multiplied by FONT_SCALE. This
# figure is wider than panel d (340 vs 183 mm) and is shrunk when placed next to
# it in Figure 3, so FONT_SCALE > 1 makes the text come out the same size there.
# Set FONT_SCALE = 1.0 if both PDFs are placed at 100%.
FONT_SCALE = 1.25
FS_LABEL, FS_TICK, FS_LEGEND, FS_TEXT = (FONT_SCALE * v for v in (14, 12, 11, 12))

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.weight': 'bold', 'font.size': FS_TEXT,
    'axes.titlesize': FS_LABEL, 'axes.titleweight': 'bold',
    'axes.labelsize': FS_LABEL, 'axes.labelweight': 'bold',
    'xtick.labelsize': FS_TICK, 'ytick.labelsize': FS_TICK, 'legend.fontsize': FS_LEGEND,
    'axes.linewidth': 0.7,
    'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
    'xtick.minor.width': 0.5, 'ytick.minor.width': 0.5,
    'lines.linewidth': 1.1, 'grid.linewidth': 0.4, 'grid.alpha': 0.35,
    'legend.frameon': False, 'savefig.dpi': 400,
})

FIG_WIDTH_MM, FIG_HEIGHT_MM = 340, 160   # wide panels; two columns side by side
xlimit = (0.008, 6)   # Limiting the x-axis (frequency) range (in Hz); the spectra span 0.01-5 Hz

# Function to compute the spectra, SNR and skew-normal fit of one event on one channel
def analyse(event, channel, origins):
    if event not in origins:
        raise KeyError(f'{event} is not in {sb.origins_file(Station_Name)}')
    origin_time, depth_km = origins[event]
    trace = sb.load_trace(Station_Name, event, channel)
    windows = sb.phase_windows(trace, origin_time, depth_km)
    if windows is None:
        raise RuntimeError(f'{event}: SKS is not predicted within the trace')
    spec = sb.snr_spectrum(trace, windows['noise'], windows['signal'])
    fit = sb.fit_snr_band(spec['freqs'], spec['snr'])
    sac = trace.stats.sac
    return dict(event=event, windows=windows, spec=spec, fit=fit,
                mag=float(sac.mag), date=origin_time.strftime('%d %b %Y'))

# Function to print the numbers quoted in the text for one event
def report(quality, channel, r):
    w, fit = r['windows'], r['fit']
    print(f'\n--- {quality}: {r["event"]} {channel} ---')
    print(f'SKS arrival   : {w["sks"]:.1f} s from trace start')
    print(f'Noise window  : {w["noise"][0]:.1f} - {w["noise"][1]:.1f} s')
    print(f'Signal window : {w["signal"][0]:.1f} - {w["signal"][1]:.1f} s')
    if fit is None:
        print('No skew-normal fit (SNR <= 0 dB in the fitting band, or no convergence)')
        return
    amp, a, loc, scale, _ = fit['params']
    print(f'Recommended band ({int(sb.BAND_COVERAGE*100)}%): '
          f'{fit["band_lo"]:.4f} - {fit["band_hi"]:.4f} Hz, peak at {fit["peak_freq"]:.4f} Hz')
    print(f'Peak SNR of the fit: {fit["peak_snr"]:.2f} dB')
    print(f'Fit parameters: amplitude {amp:.3f}, skewness {a:.3f}, '
          f'location {loc:.3f}, width {scale:.3f} (log10 Hz)')
    print(f'Fit above {sb.SNR_THRESHOLD_DB} dB: {fit["above_lo"]:.3f} - {fit["above_hi"]:.3f} Hz')

# Function to plot the Good and Fair events side by side for one channel
def plot_channel(channel, origins):
    results = []
    for quality, event in Events:
        r = analyse(event, channel, origins)
        report(quality, channel, r)
        results.append((quality, r))

    # a single-event station (e.g. only a Fair split) gets one column of half the width
    n_col = len(results)
    width_mm = FIG_WIDTH_MM if n_col > 1 else FIG_WIDTH_MM / 2
    fig, axes = plt.subplots(2, n_col,
                             figsize=(sb.mm2in(width_mm), sb.mm2in(FIG_HEIGHT_MM)),
                             sharex=True, squeeze=False,
                             gridspec_kw=dict(height_ratios=[1, 1.35], hspace=0.34, wspace=0.13))
    fit_lo, fit_hi = sb.FIT_BAND
    pct = int(sb.BAND_COVERAGE * 100)

    snr_limits = []   # y-range of each SNR panel
    for col, (quality, r) in enumerate(results):
        spec, fit = r['spec'], r['fit']
        first = col == 0

        # a) The Noise and Signal PSD
        ax = axes[0, col]
        ax.loglog(spec['freqs'], spec['psd_noise'], color=sb.C_NOISE, lw=1.0, label='Pre-SKS noise')
        ax.loglog(spec['freqs'], spec['psd_signal'], color=sb.C_SIGNAL, lw=1.1, label='SKS window')
        ax.set_title(f'{quality} split\n{r["date"]} (M$_\\mathbf{{w}}$ {r["mag"]:.1f})')
        if first:
            ax.set_ylabel(r'Power (counts$^2$ Hz$^{-1}$)')

        # b) SNR over the full frequency range, with the skew-normal fit overlaid,
        #    the recommended band shaded and the peak frequency marked
        ax = axes[1, col]
        in_band = (spec['freqs'] >= fit_lo) & (spec['freqs'] <= fit_hi)
        # SNR inside the fit window drawn clearly; outside it, lighter for context
        ax.semilogx(spec['freqs'][in_band], spec['snr'][in_band], color='#555555', lw=1.3,
                    label=f'SNR ({fit_lo}–{fit_hi} Hz)', zorder=3)
        ax.semilogx(spec['freqs'][~in_band], spec['snr'][~in_band], color='#555555', lw=0.7,
                    alpha=0.45, zorder=2)
        ax.axhline(0, color='black', lw=0.6, ls='--')
        ax.axhline(sb.SNR_THRESHOLD_DB, color=sb.C_GUIDE, lw=0.7, ls=':')
        if fit is not None:
            ax.semilogx(fit['freq_fit'], fit['curve'], color=sb.C_FIT, lw=2.0,
                        label='Skew-normal fit', zorder=4)
            # recommended band: the central 90% of the fitted skew-normal distribution
            # (not a confidence interval)
            ax.axvspan(fit['band_lo'], fit['band_hi'], color=sb.C_BAND, alpha=0.22,
                       label=f'{pct}% band', zorder=1)
            ax.axvline(fit['peak_freq'], color=sb.C_SIGNAL, lw=1.2, ls=':', zorder=5)
            info = (f'Recommended band:\n{fit["band_lo"]:.3f}–{fit["band_hi"]:.3f} Hz\n'
                    f'Peak SNR: {fit["peak_snr"]:.1f} dB')
        else:
            info = 'No skew-normal fit'
        ax.set_xlabel('Frequency (Hz)')
        if first:
            ax.set_ylabel('SNR (dB)')

        # each SNR panel is scaled to its own data, so a weak (Fair) record fills
        # its panel; every plotted SNR value (inside and outside the fit window)
        # is included, and the top of the panel is left empty for the text
        shown = (spec['freqs'] >= xlimit[0]) & (spec['freqs'] <= xlimit[1])
        vals = list(spec['snr'][shown]) + [0.0, sb.SNR_THRESHOLD_DB]
        if fit is not None:
            vals += list(fit['curve'])
        snr_limits.append((min(vals), max(vals)))
        # in the empty top of the panel, so nothing sits on a curve:
        # recommended band and peak SNR on the left, legend stacked on the right
        ax.text(0.015, 0.96, info, transform=ax.transAxes, fontsize=FS_TEXT,
                fontweight='bold', va='top', ha='left', linespacing=1.25)
        ax.legend(loc='upper right', ncol=1, fontsize=FS_LEGEND, handlelength=1.6,
                  labelspacing=0.3, borderaxespad=0.4)

    # y-range of the SNR panels: shared by both columns, or each panel's own
    if Station_Name in Same_SNR_Scale:
        shared = (min(l for l, _ in snr_limits), max(h for _, h in snr_limits))
        snr_limits = [shared] * len(snr_limits)
    for ax, (lo, hi) in zip(axes[1], snr_limits):
        pad = 0.06 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad + 0.80 * (hi - lo))

    for ax in axes.flat:
        ax.set_xlim(*xlimit)
        ax.grid(True, which='both', ls='--')
    # PSD legend in one row in the empty space at the top of each spectra panel
    for ax in axes[0]:
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi * (hi / lo) ** 0.30)
        ax.legend(loc='upper right', ncol=2, fontsize=FS_LEGEND, handlelength=1.6,
                  columnspacing=1.2, borderaxespad=0.4)

    fig.align_ylabels(axes[:, 0])
    # same physical left margin for one or two columns
    fig.subplots_adjust(left=0.075 if n_col > 1 else 0.15, right=0.99 if n_col > 1 else 0.98,
                        top=0.88, bottom=0.12)
    sb.FIG_DIR.mkdir(exist_ok=True)
    # e.g. sks_snr_G31_good_vs_fair_HH1.pdf, or sks_snr_G51_fair_HH1.pdf for a single event
    label = '_vs_'.join(q.lower() for q, _ in results)
    out = sb.FIG_DIR / f'sks_snr_{Station_Name}_{label}_{channel}.pdf'
    fig.savefig(out)
    plt.close(fig)
    print(f'Saved {out}')

# Function to main function to load origins and plot for each channel
def main():
    origins = sb.load_origins(Station_Name)
    for channel in Channels:
        plot_channel(channel, origins)

if __name__ == '__main__':
    main()
