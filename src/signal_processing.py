import numpy as np
from scipy import signal

def process_strain(times, strain, fs, gps_center, bandpass_low=35, bandpass_high=350, crop_window=0.5):
    """
    Whitens the strain using Welch PSD and applies a zero-phase Butterworth bandpass filter.
    """
    # 1. Power Spectral Density (PSD) & Whitening in Frequency Domain
    freqs, psd = signal.welch(strain, fs=fs, nperseg=int(fs * 4))
    hf = np.fft.rfft(strain)
    fft_freqs = np.fft.rfftfreq(len(strain), d=1.0/fs)
    interp_psd = np.interp(fft_freqs, freqs, psd)
    white_hf = hf / np.sqrt(interp_psd / (2.0 / fs))
    white_strain = np.fft.irfft(white_hf, n=len(strain))

    # 2. Zero-phase Bandpass Filter (35 - 350 Hz)
    sos = signal.butter(4, [bandpass_low, bandpass_high], btype='bandpass', fs=fs, output='sos')
    bp_strain = signal.sosfiltfilt(sos, white_strain)

    # 3. Crop around merger
    mask = (times >= gps_center - crop_window) & (times <= gps_center + crop_window)
    return times[mask], bp_strain[mask], white_strain

def compute_spectrogram(times, white_strain, fs, gps_center, window=0.25):
    """
    Computes high-resolution Short-Time Fourier Transform (STFT) spectrogram around the chirp.
    """
    mask = (times >= gps_center - window) & (times <= gps_center + window)
    sub_strain = white_strain[mask]
    f, t, Sxx = signal.spectrogram(sub_strain, fs=fs, nperseg=int(fs*0.06), noverlap=int(fs*0.055))
    t_rel = t - window
    return t_rel, f, Sxx
