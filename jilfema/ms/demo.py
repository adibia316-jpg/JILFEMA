"""Deterministic synthetic LC-HRMS scans for learning peak and fragment inspection."""
import numpy as np
from jilfema.ms.io import Run, Spectrum


def peak_inspection_run():
    scans = []
    for i, rt in enumerate(np.linspace(1, 6, 151)):
        a = 1e5*np.exp(-0.5*((rt-2.2)/0.12)**2)
        b = 7e4*np.exp(-0.5*((rt-4.2)/0.16)**2)
        scans.append(Spectrum(mz=np.array([150., 300.1234, 450.2]), intensity=np.array([40., a+20, b+20]),
                              rt=float(rt), ms_level=1, function=1, polarity='positive', scan_id=f'MS1-{i}'))
        for precursor, intensity, fragments in [(300.1234, a, [120.05, 150.07, 282.112835]),
                                                 (450.2, b, [180.08, 250.12, 432.189435])]:
            centre = 2.2 if precursor == 300.1234 else 4.2
            ratios = np.array([.6+.15*np.tanh((rt-centre)/.15), .3, 1.])
            scans.append(Spectrum(mz=np.array(fragments), intensity=intensity*ratios+1,
                                  rt=float(rt), ms_level=2, function=2, precursor_mz=precursor,
                                  collision_energy=25., polarity='positive', scan_id=f'MS2-{precursor}-{i}'))
    return Run('Synthetic LC-HRMS demo', scans, 'synthetic', info={'Synthetic': True})
