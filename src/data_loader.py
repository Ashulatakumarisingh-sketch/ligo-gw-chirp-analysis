import os
import requests
import h5py
import numpy as np
from gwosc.datasets import event_gps
from gwosc.locate import get_event_urls

def fetch_ligo_event_data(event_name="GW150914", window=16):
    """
    Fetches open gravitational wave strain data directly from GWOSC HDF5 files
    for LIGO Hanford (H1) and LIGO Livingston (L1).
    """
    os.makedirs("data", exist_ok=True)
    gps = event_gps(event_name)
    
    def get_detector_strain(det):
        # Fetch 4096s 4kHz HDF5 file URL (most reliable on GWOSC)
        urls = get_event_urls(event_name, detector=det)
        hdf5_urls = [u for u in urls if u.endswith('.hdf5') and '4KHZ' in u.upper()]
        if not hdf5_urls:
            hdf5_urls = [u for u in urls if u.endswith('.hdf5')]
        hdf5_url = hdf5_urls[0]
        
        local_path = f"data/{event_name}_{det}.hdf5"
        
        # Delete corrupted/HTML file if present from previous run
        if os.path.exists(local_path) and os.path.getsize(local_path) < 1_000_000:
            os.remove(local_path)
            
        if not os.path.exists(local_path):
            print(f"Downloading {det} HDF5 strain data from GWOSC (approx 125 MB, please wait)...")
            r = requests.get(hdf5_url, stream=True)
            r.raise_for_status()
            with open(local_path, 'wb') as f:
                for chunk in r.iter_content(chunk_size=8192):
                    f.write(chunk)
                
        with h5py.File(local_path, 'r') as f:
            strain = f['strain']['Strain'][:]
            dt = f['strain']['Strain'].attrs['Xspacing']
            t0 = f['strain']['Strain'].attrs['Xstart']
            
        times = t0 + np.arange(len(strain)) * dt
        mask = (times >= gps - window) & (times <= gps + window)
        return times[mask], strain[mask], 1.0 / dt

    print(f"Loading {event_name} (GPS: {gps}) data...")
    t_h1, h1_strain, fs = get_detector_strain("H1")
    t_l1, l1_strain, _ = get_detector_strain("L1")
    return (t_h1, h1_strain), (t_l1, l1_strain), gps, fs
