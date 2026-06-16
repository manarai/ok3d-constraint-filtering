"""
3D Ohta-Kawasaki test of constraint-filtering non-commutativity — v3.
True OK model: sigma = 0.04 (long-range term active, wavelength selection).
N=32 for speed (topology qualitatively identical to N=48 at these parameters).
Panel A: h_f = 3, 6 seeds per protocol.
Panel B: h_f sweep [1,2,3,4,6,9], 4 seeds per point, mean ± sd.
"""
import numpy as np
from skimage.measure import euler_number
import json, time

def run3d(seed, protocol, N=32, L=32.0, T=120.0, dt=0.1,
          eps=1.1, sigma=0.04, phibar=0.0, h_f=3.0, lam0=0.1, lam_f=1.0):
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
        # EQ: ramp both together
        return h_f * (t / T), lam0 + (lam_f - lam0) * (t / T)

    for n in range(nsteps):
        h, lam = sched(n * dt)
        stiff = eps**2 * (kx**2 + (1.0 + h) * (ky**2 + kz**2))
        nlh = np.fft.fftn(phi**3)
        phih = np.fft.fftn(phi)
        # True OK semi-implicit:
        # dphi/dt = nabla^2(-eps^2 nabla^2 phi + phi^3 - lam*phi) - sigma*(phi - phibar)
        # => phih_{n+1} = (phih - dt*k2*nlh) / (1 + dt*(k2*stiff - k2*lam + sigma))
        denom = 1.0 + dt * (k2 * stiff - k2 * lam + sigma)
        phih = (phih - dt * k2 * nlh) / denom
        phi = np.real(np.fft.ifftn(phih))
        phi -= phi.mean() - phibar
        phi = np.clip(phi, -3, 3)

    b = phi > 0
    return euler_number(b, connectivity=3), float(b.mean())


# ── Panel A: h_f = 3, 6 seeds ────────────────────────────────────────────────
print("=== Panel A: h_f=3, sigma=0.04, N=32, 6 seeds ===")
panel_a = {}
seeds_a = [42, 7, 13, 99, 17, 55]
for proto in ['P1', 'P2', 'EQ']:
    chis = []
    for s in seeds_a:
        t0 = time.time()
        chi, ff = run3d(s, proto, h_f=3.0)
        elapsed = time.time() - t0
        print(f"  {proto} seed={s}: chi={chi}, ff={ff:.3f}, t={elapsed:.1f}s")
        chis.append(int(chi))
    panel_a[proto] = chis
    print(f"  {proto} mean={np.mean(chis):.2f}")

print("\nPanel A results:", json.dumps(panel_a))

# ── Panel B: h_f sweep, 4 seeds, mean±sd ─────────────────────────────────────
print("\n=== Panel B: h_f sweep, sigma=0.04, N=32, 4 seeds per point ===")
hf_vals = [1, 2, 3, 4, 6, 9]
seeds_b = [42, 7, 13, 99]
panel_b = {proto: {'mean': [], 'sd': []} for proto in ['P1', 'P2', 'EQ']}

for hf in hf_vals:
    print(f"\n  h_f = {hf}")
    for proto in ['P1', 'P2', 'EQ']:
        chis = []
        for s in seeds_b:
            chi, ff = run3d(s, proto, h_f=float(hf))
            print(f"    {proto} seed={s}: chi={chi}")
            chis.append(int(chi))
        m = float(np.mean(chis))
        sd = float(np.std(chis))
        panel_b[proto]['mean'].append(m)
        panel_b[proto]['sd'].append(sd)
        print(f"    {proto} mean={m:.2f} sd={sd:.2f}")

print("\nPanel B results:", json.dumps({'hf_vals': hf_vals, 'data': panel_b}))

# Save results
results = {
    'panel_a': panel_a,
    'panel_b': {'hf_vals': hf_vals, 'data': panel_b},
    'seeds_a': seeds_a,
    'seeds_b': seeds_b,
    'sigma': 0.04,
    'N': 32,
    'h_f_panel_a': 3.0
}
with open('/home/ubuntu/ok3d_results_v2.json', 'w') as f:
    json.dump(results, f, indent=2)
print("\nSaved to ok3d_results_v2.json")
