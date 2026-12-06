"""Compare MakeDensity batch outputs of two runs with the same events.

usage: compare.py run_ref run_new
Prints the paired change of dE/deta at |eta_s| < 0.5, the largest change of
the mean in unit eta_s bins (|eta_s| < 5, bins with more than 1 GeV), the
per-event change of the energy on the eta_s grid, and the mean |change of
eps_2| at |eta_s| < 0.5 together with the mean |eps_2|.
"""
import sys
import numpy as np

N = 72


def rows(fn, per_event):
    a = np.fromfile(fn, dtype=np.float32)
    eta = a[:N]
    return eta, a[N:].reshape(-1, per_event)


ref, new = sys.argv[1], sys.argv[2]
eta, e0 = rows(ref + "/ed_etas_distribution_N_72.dat", N)
_, e1 = rows(new + "/ed_etas_distribution_N_72.dat", N)
e0, e1 = e0.astype(float), e1.astype(float)
mid = np.abs(eta) < 0.5
d = e1[:, mid].mean(axis=1) - e0[:, mid].mean(axis=1)
m = e0[:, mid].mean()
deta = eta[1] - eta[0]
E0, E1 = e0.sum(axis=1) * deta, e1.sum(axis=1) * deta
rel = np.abs(E1 - E0) / E0
worst = 0.
for lo in range(-5, 5):
    s = (eta >= lo) & (eta < lo + 1)
    b = e0[:, s].mean()
    if b * 1 > 1.:
        worst = max(worst, abs(e1[:, s].mean() / b - 1))
_, c0 = rows(ref + "/ecc_ed_n_2_Neta_72.dat", 2 * N)
_, c1 = rows(new + "/ecc_ed_n_2_Neta_72.dat", 2 * N)
z0 = c0[:, :N] + 1j * c0[:, N:]
z1 = c1[:, :N] + 1j * c1[:, N:]
print(f"{new.rstrip('/').split('/')[-1]:>16s}: {len(d)} ev, dE/deta(|eta|<0.5) "
      f"{d.mean() / m * 100:+.2f} +- {d.std() / np.sqrt(len(d)) / m * 100:.2f}%, "
      f"max bin change {worst * 100:.1f}%, grid energy change: max {rel.max():.1e}, "
      f"events > 1e-3: {np.sum(rel > 1e-3)}; mean |d eps2| {np.abs(z1 - z0)[:, mid].mean():.4f} "
      f"(|eps2| {np.abs(z0)[:, mid].mean():.2f})")
