# Ensure all necessary libraries and modules are imported
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sks_snr_band as sb

# Set station code, event ID, and channels to analyze
Station_Name = 'G31' #station code, e.g. 'G31', 'G32', 'G33', 'G34', 'G35'
Event_IDs = '20230520T015107' # eventIDs, e.g. '20230520T015107', if your want to analyse a single event
Channels = ['HH1', 'HH2', 'HHZ'] # station channels, e.g. 'HH1', 'HH2', 'HHZ', 'EH1', 'EH2', 'EHZ'

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.weight': 'bold', 'font.size': 9,
    'axes.titlesize': 10, 'axes.titleweight': 'bold',
    'axes.labelsize': 9, 'axes.labelweight': 'bold',
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'axes.linewidth': 0.7,
    'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
    'xtick.minor.width': 0.5, 'ytick.minor.width': 0.5,
    'lines.linewidth': 1.1, 'grid.linewidth': 0.4, 'grid.alpha': 0.35,
    'legend.frameon': False, 'savefig.dpi': 400,
})

xlimit = (0.005, 10)  # Limiting the x-axis (frequency) range (in Hz) 

# Function to add panel labels to subplots
def panel_label(ax, letter, x=-0.13, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes,
            fontsize=12, fontweight='bold', va='bottom', ha='right')

# Function to analyze and plot the SNR for a specific channel of a single event
def plot_channel(channel, origin_time, depth_km):
    trace = sb.load_trace(Station_Name, Event_IDs, channel)
    windows = sb.phase_windows(trace, origin_time, depth_km)
    if windows is None:
        raise RuntimeError('SKS is not predicted within the trace')
    spec = sb.snr_spectrum(trace, windows['noise'], windows['signal'])
    fit = sb.fit_snr_band(spec['freqs'], spec['snr'])
    fit_lo, fit_hi = sb.FIT_BAND

    print(f'\n--- {channel} ---')
    print(f'SKS arrival   : {windows["sks"]:.1f} s from trace start')
    print(f'Noise window  : {windows["noise"][0]:.1f} - {windows["noise"][1]:.1f} s')
    print(f'Signal window : {windows["signal"][0]:.1f} - {windows["signal"][1]:.1f} s')
    if fit is None:
        print('No skew-normal fit (SNR <= 0 dB in the fitting band, or no convergence)')
    else:
        amp, a, loc, scale, _ = fit['params']
        print(f'Recommended band ({int(sb.BAND_COVERAGE*100)}%): '
              f'{fit["band_lo"]:.4f} - {fit["band_hi"]:.4f} Hz, peak at {fit["peak_freq"]:.4f} Hz')
        print(f'Peak SNR of the fit: {fit["peak_snr"]:.2f} dB')
        print(f'Fit parameters: amplitude {amp:.3f}, skewness {a:.3f}, '
              f'location {loc:.3f}, width {scale:.3f} (log10 Hz)')
        print(f'Fit above {sb.SNR_THRESHOLD_DB} dB: {fit["above_lo"]:.3f} - {fit["above_hi"]:.3f} Hz')

    fig, axes = plt.subplots(3, 1, figsize=(sb.mm2in(sb.DOUBLE_COLUMN_MM), sb.mm2in(150)),
                             sharex=True)
    fig.suptitle(f'{Event_IDs}  ·  {sb.NETWORK}.{Station_Name}.{channel}  (pre-SKS noise)',
                 fontsize=10, fontweight='bold', y=0.98)

 # a)
    # a) The Noise and Signal PSD
    ax = axes[0]
    ax.loglog(spec['freqs'], spec['psd_noise'], color=sb.C_NOISE, lw=1.0, label='Pre-SKS noise')
    ax.loglog(spec['freqs'], spec['psd_signal'], color=sb.C_SIGNAL, lw=1.2, label='SKS window')
    ax.set_ylabel(r'Power (counts$^2$ Hz$^{-1}$)')
    ax.set_title('Noise vs. signal power spectral density', fontsize=9, fontweight='bold')
    panel_label(ax, 'a)')

 # b)
    # b) SNR Over the full frequency range, with the fitting band highlighted
    ax = axes[1]
    ax.semilogx(spec['freqs'], spec['snr'], color=sb.C_FIT, lw=1.1, label='SNR')
    ax.axhline(0, color='black', lw=0.6, ls='--')
    ax.axhline(sb.SNR_THRESHOLD_DB, color=sb.C_GUIDE, lw=0.7, ls=':',
               label=f'{sb.SNR_THRESHOLD_DB} dB threshold')
    ax.axvspan(fit_lo, fit_hi, color=sb.C_GUIDE, alpha=0.10,
               label=f'Fit window ({fit_lo}–{fit_hi} Hz)')
    ax.set_ylabel('SNR (dB)')
    ax.set_title('Signal-to-noise ratio', fontsize=9, fontweight='bold')
    panel_label(ax, 'b)')

 # c)
    # c) The Skew-normal Fit within the fitting band
    ax = axes[2]
    in_band = (spec['freqs'] >= fit_lo) & (spec['freqs'] <= fit_hi)
    ax.semilogx(spec['freqs'][in_band], spec['snr'][in_band], color=sb.C_FIT, lw=0.9, alpha=0.55,
                label='SNR (fit window)')
    ax.axhline(0, color='black', lw=0.5, ls='--')
    if fit is not None:
        ax.semilogx(fit['freq_fit'], fit['curve'], color=sb.C_FIT, lw=1.6, label='Skew-normal fit')
        ax.axvspan(fit['band_lo'], fit['band_hi'], color=sb.C_BAND, alpha=0.22,
                   label=f'{int(sb.BAND_COVERAGE*100)}% CI')
        ax.axvline(fit['peak_freq'], color=sb.C_SIGNAL, lw=1.0, ls=':',
                   label=f'Peak {fit["peak_freq"]:.3f} Hz')
        ax.text(0.009, 0.82,
                f'Recommended band: {fit["band_lo"]:.3f}–{fit["band_hi"]:.3f} Hz\n'
                f'Peak SNR: {fit["peak_snr"]:.2f} dB',
                transform=ax.transAxes, fontsize=7.5, fontweight='bold', va='bottom', ha='left')
    ax.set_xlabel('Frequency (Hz)')
    ax.set_ylabel('SNR')
    ax.set_title(f'Skew-normal fit, {fit_lo}–{fit_hi} Hz window', fontsize=9, fontweight='bold')
    panel_label(ax, 'c)')

    for ax in axes:
        ax.set_xlim(*xlimit)
        ax.legend(loc='upper right', handlelength=1.4)
        ax.grid(True, which='both', ls='--')

    fig.align_ylabels(axes)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    sb.FIG_DIR.mkdir(exist_ok=True)
    out = sb.FIG_DIR / f'sks_snr_{Station_Name}_{Event_IDs}_{channel}.pdf'
    fig.savefig(out)
    plt.close(fig)
    print(f'Saved {out}')

# Function to main function to load origins and plot for each channel
def main():
    origins = sb.load_origins(Station_Name)
    if Event_IDs not in origins:
        raise KeyError(f'{Event_IDs} is not in {sb.origins_file(Station_Name)}')
    origin_time, depth_km = origins[Event_IDs]
    for channel in Channels:
        plot_channel(channel, origin_time, depth_km)

if __name__ == '__main__':
    main()
