"""
N=64 quasi-static ramp test.
T ∈ {120, 600, 3000}, h_f=1, sigma=0.04, 4 seeds per (protocol, T).
Identical physics to the N=32 run; only N and L scale up (L=64).

Key diagnostic:
  - If GAP(T=3000) is still large → barriers scale with N², finite-size artifact at N=32,
    strong claim holds (protocol-dependent metastable topology).
  - If GAP(T=3000) → 0 → kinetic trapping at all sizes, reframe path.
"""
import numpy as np
from skimage.measure import euler_number
import json, time

def run3d(seed, protocol, N=64, L=64.0, T=120.0, dt=0.1,
          eps=1.1, sigma=0.04, phibar=0.0, h_f=1.0, lam0=0.1, lam_f=1.0):
    rng = np.random.default_rng(seed)
    dx = L / N
    phi = phibar + 0.05 * rng.standard_normal((N, N, N))
    k = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    kx, ky, kz = np.meshgrid(k, k, k, indexing='ij')
    k2 = kx**2 + ky**2 + kz**2

    nsteps = int(T / dt)
    thalf = T / 2.0

    def sched(t):
        if protocol == 'P1':
            if t < thalf:
                return h_f * (t / thalf), lam0
            return h_f, lam0 + (lam_f - lam0) * ((t - thalf) / thalf)
        if protocol == 'P2':
            if t < thalf:
                return 0.0, lam0 + (lam_f - lam0) * (t / thalf)
            return h_f * ((t - thalf) / thalf), lam_f
        return h_f * (t / T), lam0 + (lam_f - lam0) * (t / T)

    for n in range(nsteps):
        h, lam = sched(n * dt)
        stiff = eps**2 * (kx**2 + (1.0 + h) * (ky**2 + kz**2))
        nlh = np.fft.fftn(phi**3)
        phih = np.fft.fftn(phi)
        denom = 1.0 + dt * (k2 * stiff - k2 * lam + sigma)
        phih = (phih - dt * k2 * nlh) / denom
        phi = np.real(np.fft.ifftn(phih))
        phi -= phi.mean() - phibar
        phi = np.clip(phi, -3, 3)

    b = phi > 0
    return int(euler_number(b, connectivity=3)), float(b.mean())


T_vals = [120, 600, 3000]
seeds  = [42, 7, 13, 99]
protos = ['P1', 'P2', 'EQ']
h_f    = 1.0

results = {T: {p: [] for p in protos} for T in T_vals}

print(f"N=64 quasi-static sweep: h_f={h_f}, sigma=0.04, N=64")
print(f"T values: {T_vals}")
print(f"Seeds: {seeds}")
total_runs = len(T_vals) * len(protos) * len(seeds)
print(f"Total runs: {total_runs}\n")

total_start = time.time()

for T in T_vals:
    print(f"\n{'='*60}")
    print(f"T = {T}  (N=64)")
    print(f"{'='*60}")
    for proto in protos:
        chis = []
        for s in seeds:
            t0 = time.time()
            chi, ff = run3d(s, proto, N=64, L=64.0, T=float(T), h_f=h_f)
            elapsed = time.time() - t0
            print(f"  {proto} seed={s}: chi={chi:5d}  ff={ff:.3f}  t={elapsed:.1f}s")
            chis.append(chi)
            results[T][proto].append(chi)
        mean = np.mean(chis)
        sd   = np.std(chis)
        print(f"  {proto} MEAN={mean:7.2f}  SD={sd:.2f}")

    gap = np.mean(results[T]['P2']) - np.mean(results[T]['P1'])
    print(f"\n  >>> GAP (P2 - P1) = {gap:.2f}  "
          f"[P1={np.mean(results[T]['P1']):.2f}, "
          f"P2={np.mean(results[T]['P2']):.2f}, "
          f"EQ={np.mean(results[T]['EQ']):.2f}]")

total_elapsed = time.time() - total_start
print(f"\nTotal time: {total_elapsed/60:.1f} min")

output = {
    'T_vals': T_vals,
    'seeds': seeds,
    'h_f': h_f,
    'N': 64,
    'sigma': 0.04,
    'results': {str(T): results[T] for T in T_vals},
    'summary': {
        str(T): {
            proto: {
                'mean': float(np.mean(results[T][proto])),
                'sd':   float(np.std(results[T][proto])),
                'values': results[T][proto]
            }
            for proto in protos
        }
        for T in T_vals
    }
}

with open('/home/ubuntu/ok3d_n64_results.json', 'w') as f:
    json.dump(output, f, indent=2)
print("\nSaved to ok3d_n64_results.json")

print("\n" + "="*70)
print("SUMMARY TABLE: N=64, mean χ (n=4 seeds)")
print("="*70)
print(f"{'T':>6}  {'P1 mean':>9}  {'P2 mean':>9}  {'EQ mean':>9}  {'GAP P2-P1':>10}")
print("-"*70)
for T in T_vals:
    p1m = np.mean(results[T]['P1'])
    p2m = np.mean(results[T]['P2'])
    eqm = np.mean(results[T]['EQ'])
    gap = p2m - p1m
    print(f"{T:>6}  {p1m:>9.2f}  {p2m:>9.2f}  {eqm:>9.2f}  {gap:>10.2f}")
print("="*70)
print("\nN=32 reference (from ok3d_quasistatic_results.json):")
print(f"{'T':>6}  {'GAP (N=32)':>12}")
for T, gap in [(120,-9.50),(600,-3.00),(3000,-4.00)]:
    print(f"{T:>6}  {gap:>12.2f}")
print("\nVerdict:")
print("  N=64 GAP(T=3000) >> N=32 GAP(T=3000) → finite-size effect, strong claim holds")
print("  N=64 GAP(T=3000) ≈ N=32 GAP(T=3000) → kinetic trapping at all sizes, reframe")
