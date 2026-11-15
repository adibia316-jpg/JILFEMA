"""Spectrum display helpers: finite signal points, without changing source arrays."""
import numpy as np


def points(spectrum):
    mz, intensity = np.asarray(spectrum.mz, float), np.asarray(spectrum.intensity, float)
    if mz.ndim != 1 or intensity.ndim != 1 or mz.shape != intensity.shape:
        raise ValueError('Spectrum mass and intensity arrays must have matching one-dimensional shapes.')
    valid = np.isfinite(mz) & np.isfinite(intensity) & (mz > 0) & (intensity >= 0)
    order = np.argsort(mz[valid], kind='stable')
    return mz[valid][order], intensity[valid][order], int((~valid).sum())


def relative(intensity):
    intensity = np.asarray(intensity, float)
    maximum = intensity.max() if len(intensity) else 0.
    return intensity / maximum * 100 if maximum > 0 else np.zeros_like(intensity)


def base_peak(spectrum):
    mz,y=np.asarray(spectrum.mz,float),np.asarray(spectrum.intensity,float)
    if mz.shape!=y.shape or mz.ndim!=1:return np.nan
    valid=np.isfinite(mz)&np.isfinite(y)&(mz>0)&(y>0)
    if not valid.any():return np.nan
    return float(mz[valid][np.argmax(y[valid])])
