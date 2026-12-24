"""Offline design of a short-wavelength absorber for a red photonic glass.
Uses the diffusive-absorption law fitted to Tidy3D runs (red281_dye*_s15_x):
    R_dyed(lambda) = R_0(lambda) * exp(-sqrt(alpha * Lp)),  alpha = 4 pi k / lambda,  Lp = 5.0 um (3.9 um film, d 281 nm)
Size scaling: d -> s*d moves R_0(lambda) -> R_0(lambda/s) and Lp -> s*Lp (film thickness kept at the same number of layers)."""
import numpy as np, sys
sys.path.insert(0, __file__.rsplit('/', 1)[0]); from film_colour import L as LW, xyz, lab
LP0 = 5.0
def gauss_E(lam_um, kmax, E0, FW):
    E = 1.23984 / lam_um; return kmax * np.exp(-(E - E0) ** 2 / (2 * (FW / 2.355) ** 2))
def edge(lam_um, kmax, lam_e, width):          # long-pass edge absorber: k = kmax below lam_e, logistic fall-off
    return kmax / (1 + np.exp((lam_um - lam_e) / width))
def predict(w_um, R0, k_of_lam, s=1.0):
    lam = w_um * s; R = R0 * np.exp(-np.sqrt(4 * np.pi * k_of_lam(lam) / lam * LP0 * s)); return lam, R
def colour(lam_um, R):
    Ri = np.interp(LW, lam_um * 1000, R, left=R[0], right=R[-1]); l, a, b = lab(xyz(Ri))
    return np.hypot(a, b), l, np.degrees(np.arctan2(b, a)) % 360
