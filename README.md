# 🔭 Gravitational Wave Signal Processing & Chirp Mass Estimation (LIGO GW150914)

An end-to-end observational astrophysics pipeline that extracts the binary black hole merger signal **GW150914** from raw **LIGO Open Science Center (GWOSC)** strain data and estimates the system's **Chirp Mass ($\mathcal{M}$)** using Post-Newtonian General Relativity.

![Waveform Coincidence](results/gw150914_waveform_coincidence.png)

## 🔬 Signal Processing & Physics Methodology

1. **Noise Suppression (Whitening & Bandpass Filtering):**
   Raw interferometer strain $h(t)$ is dominated by low-frequency seismic noise and high-frequency quantum shot noise. Using the detector's Amplitude Spectral Density $S_n(f)$, the strain is whitened in the frequency domain:
   $$\tilde{h}_{\text{white}}(f) = \frac{\tilde{h}(f)}{\sqrt{S_n(f) / 2}}$$
   followed by a zero-phase bandpass filter ($35\text{–}350\text{ Hz}$) and multi-detector coincidence verification (accounting for the $6.9\text{ ms}$ light-travel time between LIGO Hanford and Livingston).

2. **Chirp Mass Estimation via General Relativity:**
   During the inspiral phase, gravitational radiation carries away orbital energy, causing the frequency $f(t)$ to sweep upward ("chirp"). Fitting the leading-order Post-Newtonian trajectory:
   $$f(t) = \frac{1}{\pi} \left(\frac{5}{256}\right)^{3/8} \left(\frac{G \mathcal{M}}{c^3}\right)^{-5/8} (t_c - t)^{-3/8}$$
   yields the binary **Chirp Mass**:
   $$\mathcal{M} = \frac{(m_1 m_2)^{3/5}}{(m_1 + m_2)^{1/5}} \approx 28\text{–}30\,M_\odot$$

![Spectrogram Fit](results/gw150914_spectrogram_fit.png)

## 🚀 How to Run
```bash
git clone https://github.com<your-username>/ligo-gw-chirp-analysis.git
cd ligo-gw-chirp-analysis
pip install -r requirements.txt
python main.py
```

## 📚 References
- B. P. Abbott et al. (LIGO Scientific Collaboration and Virgo Collaboration), *Observation of Gravitational Waves from a Binary Black Hole Merger*, Phys. Rev. Lett. **116**, 061102 (2016).
