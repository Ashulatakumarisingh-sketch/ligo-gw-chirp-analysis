import os
import numpy as np
import matplotlib.pyplot as plt
from src.data_loader import fetch_ligo_event_data
from src.signal_processing import process_strain, compute_spectrogram
from src.chirp_mass_est import estimate_chirp_mass, gw_frequency_evolution

def run_gw_pipeline():
    os.makedirs("results", exist_ok=True)
    (t_h1_raw, h1_raw), (t_l1_raw, l1_raw), gps, fs = fetch_ligo_event_data("GW150914", window=16)

    t_h1, h1_bp, h1_white = process_strain(t_h1_raw, h1_raw, fs, gps)
    t_l1, l1_bp, _ = process_strain(t_l1_raw, l1_raw, fs, gps)

    # Plot 1: Waveform Coincidence
    plt.figure(figsize=(9, 4))
    plt.plot(t_h1 - gps, h1_bp, label='LIGO Hanford (H1)', color='#1f77b4', lw=1.8)
    plt.plot(t_l1 - gps + 0.0069, -l1_bp, '--', label='LIGO Livingston (L1, shifted +6.9 ms & inverted)', color='#ff7f0e', lw=1.8)
    plt.xlim(-0.15, 0.10)
    plt.xlabel(f'Time (seconds) relative to GPS {gps}')
    plt.ylabel('Whitened Strain (σ)')
    plt.title('GW150914: Coincident Binary Black Hole Merger Signal (H1 vs L1)')
    plt.legend()
    plt.grid(True, alpha=0.4)
    plt.tight_layout()
    plt.savefig("results/gw150914_waveform_coincidence.png", dpi=300)
    print("Saved results/gw150914_waveform_coincidence.png")

    # Plot 2: Spectrogram & GR Chirp Mass Fit
    t_rel, freqs, Sxx = compute_spectrogram(t_h1_raw, h1_white, fs, gps)
    m_chirp, m_err, t_c = estimate_chirp_mass(t_rel, freqs, Sxx)

    print(f"\n--- ASTROPHYSICAL PARAMETER ESTIMATION ---")
    print(f"Estimated Chirp Mass (M_chirp): {m_chirp:.2f} ± {m_err:.2f} M_sun")
    print(f"LIGO Published Value (Abbott et al. 2016): ~28.3 M_sun\n")

    plt.figure(figsize=(9, 5))
    plt.pcolormesh(t_rel, freqs, Sxx, shading='gouraud', cmap='viridis')
    plt.colorbar(label='Spectral Power Density')
    t_fit = np.linspace(-0.12, -0.005, 100)
    plt.plot(t_fit, gw_frequency_evolution(t_fit, t_c, m_chirp), color='cyan', lw=2, ls='--', label=f'GR Fit: M_chirp = {m_chirp:.1f} M☉')
    plt.ylim(25, 350)
    plt.xlim(-0.20, 0.10)
    plt.xlabel(f'Time (seconds) relative to GPS {gps}')
    plt.ylabel('Frequency (Hz)')
    plt.title('GW150914 Time-Frequency Spectrogram & General Relativity Chirp Fit')
    plt.legend(loc='upper left')
    plt.tight_layout()
    plt.savefig("results/gw150914_spectrogram_fit.png", dpi=300)
    print("Saved results/gw150914_spectrogram_fit.png")

if __name__ == "__main__":
    run_gw_pipeline()
