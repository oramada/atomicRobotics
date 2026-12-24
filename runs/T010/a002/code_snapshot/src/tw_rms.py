"""Correct time-weighted RMS utilities for T010 a001 (correction only).

Definition (pre-registered in T010 a001 pre_registration.md):

    E_tw = sqrt( (1/T) * integral_0^T (1/m) sum_{j=1..m} (y_j^a(t) - y_j^b(t))^2 dt )

Trapezoidal quadrature on the natural common nominal time grid of the two series
(no interpolation), endpoint half weights, T = t_last - t_first.  Spatial average
is taken over all m scalar components: m = 9 for x, v, w (3 particles x 3
coordinates) and m = 3 for z (3 particles).  The integrand is the spatial mean
square s(t) itself; it must NOT be squared again.

Invalid inputs never return zero as a pass: empty, non-finite, single distinct
time or conflicting duplicate samples raise ValueError.
"""
import sys
sys.dont_write_bytecode = True

import math

import numpy as np

DUP_TOL = 1e-12


def _as_2d(D):
    D = np.asarray(D, float)
    if D.ndim == 1:
        D = D.reshape(D.shape[0], 1)
    if D.ndim != 2:
        raise ValueError("D must be 1-D or 2-D (n, m)")
    return D


def prepare(t, D):
    """Sort by time, merge duplicate times (identical rows), require >=2 distinct times."""
    t = np.asarray(t, float)
    D = np.asarray(D, float)
    if t.ndim != 1:
        raise ValueError("t must be 1-D")
    if D.shape[0] != t.shape[0]:
        raise ValueError("t and D length mismatch")
    if t.size == 0:
        raise ValueError("empty sample: time-weighted RMS undefined")
    if not (np.all(np.isfinite(t)) and np.all(np.isfinite(D))):
        raise ValueError("non-finite sample")
    order = np.argsort(t, kind="stable")
    t = t[order]
    D = D[order]
    keep_t = [float(t[0])]
    keep_rows = [D[0].copy()]
    for i in range(1, len(t)):
        if t[i] - keep_t[-1] <= DUP_TOL * max(1.0, abs(t[i])):
            ref = keep_rows[-1]
            scale = max(1.0, float(np.max(np.abs(ref))), float(np.max(np.abs(D[i]))))
            if float(np.max(np.abs(D[i] - ref))) > 1e-12 * scale:
                raise ValueError("conflicting duplicate time samples at t=%r" % float(t[i]))
            continue
        keep_t.append(float(t[i]))
        keep_rows.append(D[i].copy())
    if len(keep_t) < 2:
        raise ValueError("fewer than two distinct times: time-weighted RMS undefined")
    return np.array(keep_t, float), np.array(keep_rows, float)


def spatial_mean_sq(D):
    D2 = _as_2d(D)
    return np.mean(D2 * D2, axis=1)


def plain_rms(D):
    D2 = _as_2d(D)
    if D2.shape[0] == 0:
        raise ValueError("empty sample")
    if not np.all(np.isfinite(D2)):
        raise ValueError("non-finite sample")
    return float(np.sqrt(np.mean(D2 * D2)))


def tw_rms_trap(t, D):
    """Correct trapezoidal time-weighted RMS; raises on invalid input."""
    D = np.asarray(D, float)
    if D.ndim > 2:
        D = D.reshape(D.shape[0], -1)
    tt, DD = prepare(t, D)
    s = spatial_mean_sq(DD)
    dt = np.diff(tt)
    integral = float(np.sum(0.5 * (s[:-1] + s[1:]) * dt))
    dur = float(tt[-1] - tt[0])
    if dur <= 0.0:
        raise ValueError("zero duration")
    val = integral / dur
    if val < 0.0 and abs(val) < 1e-300:
        val = 0.0
    return float(math.sqrt(val))


def tw_rms_pwlin(t, D):
    """Piecewise-linear-in-time integral of |D(t)|^2 / m (same as T009 a003)."""
    D = np.asarray(D, float)
    if D.ndim > 2:
        D = D.reshape(D.shape[0], -1)
    tt, DD = prepare(t, D)
    m = DD.shape[1]
    integral = 0.0
    for k in range(len(tt) - 1):
        dt = tt[k + 1] - tt[k]
        Da, Db = DD[k], DD[k + 1]
        integral += dt * float(np.dot(Da, Da) + np.dot(Da, Db) + np.dot(Db, Db)) / (3.0 * m)
    return float(math.sqrt(integral / (tt[-1] - tt[0])))
