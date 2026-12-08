# This is a shared functions for the SKS signal-to-noise analysis. 
# Imported by fetch_event_origins.py, plot_sks_snr_single_event.py and plot_sks_snr_band_all_events.py.
# What does this script do? and why is it imported by the other scripts?
# 1. Predict the SKS and S arrival times with TauP(iasp91) from the event origin time and depth.
# 2. Compute a spectrogram (short-timeFourier transform (STFT)), 100 s windows) and average its power over a pre-SKS noise window and over a signal window.
# 3. Signal-to-noise ratio is calculated using the 10log10(signalpower/ noise power).
# 4. Fit a skew-normal curve to the SNR as a function of log10(frequency) within the fitting band. The central 90% of the fitted skew-normal distribution is the recommended filter band for that event.

import csv
from pathlib import Path
import librosa
import numpy as np
from obspy import UTCDateTime, read
from obspy.taup import TauPyModel
from scipy.optimize import curve_fit
from scipy.special import erf
from scipy.stats import skewnorm

HERE = Path(__file__).resolve().parent
Input_dir = HERE / 'input'
Fig_dir = HERE / 'figures'

network = '3H'

# ---- Parameters can be changed.. ---------------------------------------------------
stft_window = 100                   # The spectrogram window length (s)
noise_window = (-800, -100)         # noise window, seconds relative to SKS
signal_window_before = 100          # signal window: this many seconds up to S
signal_window_no_s= (-50, 200)      # used instead, relative to SKS, if S is absent
skew_fit_band = (0.005, 0.5)        # Hz, band in which the skew-normal is fitted
snr_threshold = 1.0
band_coverage = 0.90                # central fraction of the fitted distribution
minimum_magnitude = 6.0             # Minimum magnitude of candidate events, read from the SAC header
epicentral_distance = (85.0, 150.0) # epicentral distance (deg)
taup = TauPyModel(model='iasp91')   # TauP travel-time calculator

# ---- Figure style (color) ------------------------------------------------------------
C_NOISE = '#0072B2'
C_SIGNAL = '#D55E00'
C_FIT = '#000000'
C_BAND = '#D55E00'
C_GUIDE = '#767676'
DOUBLE_COLUMN_MM = 183

# Upper-case names used by the plotting scripts
NETWORK = network
FIG_DIR = Fig_dir
FIT_BAND = skew_fit_band
SNR_THRESHOLD_DB = snr_threshold
BAND_COVERAGE = band_coverage


# Function to convert mm to inches
def mm2in(mm):
    return mm / 25.4

# Function to return the path to the waveform directory for a given station. The directory is located in input/waveforms/<STATION>.
def waveform_dir(station):
    return Input_dir / 'waveforms' / station

# Function to return the path to the waveform file for a given station, event, and channel. The file is named '<EVENT>.<NETWORK>.<STATION>.<CHANNEL>.sac' and is located in the input/waveforms/<STATION> directory.
def waveform_path(station, event, channel):
    return waveform_dir(station) / f'{event}.{network}.{station}.{channel}.sac'

# Function to return the path to the CSV file containing event origins for a given station. The file is named 'event_origins_<STATION>.csv' and is located in the input directory.
def origins_file(station):
    return Input_dir / f'event_origins_{station}.csv'

# Function to load a single trace from the waveform file for a given station, event, and channel. Returns an ObsPy Trace object.
def load_trace(station, event, channel):
    return read(str(waveform_path(station, event, channel)))[0]

# Function to list all events (file-name prefixes) of a given station and channel, based on the waveform files in the input directory. Returns a list of event names.
def list_events(station, channel):
    """ Event names (file-name prefix) of every waveform of this channel."""
    files = sorted(waveform_dir(station).glob(f'*.{channel}.sac'))
    return [f.name.split('.')[0] for f in files]

# Function to check if a trace meets the magnitude and distance criteria, read from the SAC header. Returns True if the trace is a candidate event, False otherwise.
def is_candidate(trace):
    """Magnitude and distance criteria, read from the SAC header."""
    sac = trace.stats.sac
    mag, dist = getattr(sac, 'mag', None), getattr(sac, 'gcarc', None)
    return (mag is not None and mag >= minimum_magnitude and dist is not None
            and epicentral_distance[0] <= dist <= epicentral_distance[1])

# Function to load the origin time and depth of each event from the catalog table written by fetch_event_origins.py. Returns a dictionary mapping event names to (UTCDateTime, depth_km) tuples.
def load_origins(station):
    """Origin time and depth of each event, from the catalog table written by fetch_event_origins.py. 
       Returns {event: (UTCDateTime, depth_km)}."""
    path = origins_file(station)
    if not path.exists():
        raise FileNotFoundError(f'{path} not found; run fetch_event_origins.py first')
    origins = {}
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            origins[row['event']] = (UTCDateTime(row['origin_time']), float(row['depth_km']))
    return origins

# Function to calculate the noise and signal windows in seconds from the start of the trace, based on the predicted SKS and S arrival times. Returns None if SKS is not predicted within the trace.
def phase_windows(trace, origin_time, depth_km):
    """Noise and signal windows in seconds from the start of the trace.
    Returns None if SKS is not predicted within the trace."""
    trace_len = trace.stats.npts / trace.stats.sampling_rate
    t_origin = origin_time - trace.stats.starttime
    arrivals = taup.get_travel_times(source_depth_in_km=depth_km,
                                      distance_in_degree=float(trace.stats.sac.gcarc),
                                      phase_list=['P', 'S', 'SKS', 'SKKS'])
    first = {}
    for arr in arrivals:
        first.setdefault(arr.name, arr.time + t_origin)

    t_sks, t_s = first.get('SKS'), first.get('S')
    if t_sks is None or not (0 <= t_sks <= trace_len):
        return None

# Function to calculate the noise and signal windows in seconds from the start of the trace, based on the predicted SKS and S arrival times. Returns None if SKS is not predicted within the trace.
    def clip(lo, hi):
        return max(0, lo), min(trace_len, hi)

    noise = clip(t_sks + noise_window[0], t_sks + noise_window[1])
    if t_s is not None:
        signal = clip(t_s - signal_window_before, t_s)
    else:
        signal = clip(t_sks + signal_window_no_s[0], t_sks + signal_window_no_s[1])
    return dict(sks=t_sks, noise=noise, signal=signal)

# Function to calculate the power spectrum of a trace
def skewnorm_curve(x, amp, a, loc, scale, c):
    """Skew-normal shaped curve with amplitude amp and baseline c."""
    return amp * np.exp(-0.5 * ((x - loc) / scale) ** 2) \
        * (1 + erf(a * (x - loc) / (scale * np.sqrt(2)))) + c

# Function to calculate the power spectrum of a trace
def snr_spectrum(trace, noise_window, signal_window):
    """Power spectra of the noise and signal windows and their ratio in dB."""
    sr = trace.stats.sampling_rate
    x = trace.data.astype(float)

    n_fft = int(round(2 ** np.ceil(np.log2(stft_window * sr))))
    hop = n_fft // 4
    S = np.abs(librosa.stft(x, n_fft=n_fft, hop_length=hop, win_length=n_fft))
    freqs = librosa.fft_frequencies(sr=sr, n_fft=n_fft)
    times = librosa.frames_to_time(np.arange(S.shape[1]), sr=sr, hop_length=hop)

# Function to calculate the mean power in a given time window from the spectrogram
    def mean_power(t_start, t_end):
        cols = (times >= t_start) & (times <= t_end)
        if not cols.any():
            raise ValueError(f'No spectrogram frames in [{t_start:.0f}, {t_end:.0f}] s')
        return np.mean(S[:, cols] ** 2, axis=1)

    psd_noise = mean_power(*noise_window)
    psd_signal = mean_power(*signal_window)
    snr = 10 * np.log10(np.maximum(psd_signal, 1e-30) / np.maximum(psd_noise, 1e-30))

    positive = freqs > 0
    return dict(freqs=freqs[positive], psd_noise=psd_noise[positive],
                psd_signal=psd_signal[positive], snr=snr[positive])

# Function to fit the skew-normal curve to SNR against log10(frequency) within the fitting band. Returns None if the SNR never exceeds 0 dB there or the fit does not converge.
def fit_snr_band(freqs, snr):
    """Fit the skew-normal curve to SNR against log10(frequency) within
    skew_fit_band. Returns None if the SNR never exceeds 0 dB there or the fit
    does not converge."""
    in_band = (freqs >= skew_fit_band[0]) & (freqs <= skew_fit_band[1])
    freq_fit, snr_fit = freqs[in_band], snr[in_band]
    log_freq = np.log10(freq_fit)
    if snr_fit.max() <= 0:
        return None

    span = log_freq[-1] - log_freq[0]
    p0 = [snr_fit.max(), 0.0, log_freq[np.argmax(snr_fit)], span / 4.0, snr_fit.min()]
    bounds = ([0, -10, log_freq[0], 1e-4, -np.inf],
              [np.inf, 10, log_freq[-1], span, 0])
    try:
        params, _ = curve_fit(skewnorm_curve, log_freq, snr_fit, p0=p0, bounds=bounds, maxfev=8000)
    except (RuntimeError, ValueError):
        return None
    amp, a, loc, scale, c = params

    # Recommended band is the central fraction of the fitted skew-normal distribution
    tail = (1.0 - band_coverage) / 2.0
    lo, hi = skewnorm.ppf([tail, 1.0 - tail], a, loc=loc, scale=scale)
    band_lo, band_hi = 10 ** np.clip([lo, hi], log_freq[0], log_freq[-1])

    dense = np.linspace(log_freq[0], log_freq[-1], 4000)
    peak_freq = 10 ** dense[np.argmax(skewnorm.pdf(dense, a, loc=loc, scale=scale))]

    # Band where the fitted skew-normal curve is above the SNR threshold
    above = skewnorm_curve(dense, *params) > snr_threshold
    if above.any():
        above_lo = 10 ** dense[np.argmax(above)]
        above_hi = 10 ** dense[len(above) - 1 - np.argmax(above[::-1])]
    else:
        above_lo = above_hi = np.nan

    curve = skewnorm_curve(log_freq, *params)
    return dict(freq_fit=freq_fit, curve=curve, params=params,
                band_lo=band_lo, band_hi=band_hi, peak_freq=peak_freq,
                peak_snr=curve.max(), above_lo=above_lo, above_hi=above_hi)
