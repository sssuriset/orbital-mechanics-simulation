"""Compare three numerical integrators against an elliptic Kepler orbit."""
from pathlib import Path
import argparse
import csv
import math
import time

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

G = 6.674e-11            # m^3 kg^-1 s^-2
M = 5.972e24            # kg
MU = G * M              # m^3 s^-2
R_EARTH = 6.371e6       # m
R0 = np.array([7e6, 0.]) # m
V0 = np.array([0., 7500.]) # m/s
METHODS = ('Explicit Euler', 'Semi-implicit Euler', 'Velocity Verlet')
DT_VALUES = (1, 5, 10, 30, 60, 120, 300)
SEVEN_DAYS = 7 * 24 * 3600
ROOT = Path(__file__).resolve().parent


def accel(r, mu=MU):
    """Acceleration from a fixed central point mass."""
    radius = math.hypot(r[0], r[1])
    if radius == 0:
        raise ValueError('Point-mass gravity is singular at the origin.')
    return -mu / radius**3 * r


def energy(r, v, mu=MU):
    """Specific mechanical energy (J/kg); works for arrays of states."""
    radius = np.linalg.norm(r, axis=-1)
    return 0.5 * np.sum(v*v, axis=-1) - mu/radius


def angmom(r, v):
    """Signed z-component of specific angular momentum (m^2/s)."""
    return r[..., 0]*v[..., 1] - r[..., 1]*v[..., 0]


def orbital_elements(r0=R0, v0=V0, mu=MU):
    """Find the semimajor axis, eccentricity vector and Keplerian period."""
    r0, v0 = np.asarray(r0, float), np.asarray(v0, float)
    radius = np.linalg.norm(r0)
    if mu <= 0 or radius == 0:
        raise ValueError('Positive gravitational parameter and nonzero radius required.')
    eps = energy(r0, v0, mu)
    h = angmom(r0, v0)
    if eps >= 0 or h == 0:
        raise ValueError('Reference requires a bound, nonradial orbit.')
    a = -mu/(2*eps)
    evec = ((np.dot(v0, v0) - mu/radius)*r0 - np.dot(r0, v0)*v0)/mu
    e = np.linalg.norm(evec)
    if e >= 1:
        raise ValueError('Reference requires eccentricity < 1.')
    return a, e, evec, 2*np.pi*np.sqrt(a**3/mu)


def solve_kepler(mean_anomaly, eccentricity):
    """Solve E - e sin(E) = M on [-pi, pi] with bracketed Newton steps."""
    if not 0 <= eccentricity < 1:
        raise ValueError('Eccentricity must be in [0, 1).')
    M_wrapped = (np.asarray(mean_anomaly, float) + np.pi) % (2*np.pi) - np.pi
    # For e < 1 the function is strictly increasing on this interval.
    lo = np.full_like(M_wrapped, -np.pi)
    hi = np.full_like(M_wrapped, np.pi)
    E = M_wrapped.copy()
    for _ in range(60):
        f = E - eccentricity*np.sin(E) - M_wrapped
        # Keep already converged elements fixed during the vectorized solve.
        done = np.isclose(f, 0, rtol=0, atol=2e-14)
        if np.all(done):
            return E
        lo = np.where(f < 0, E, lo)
        hi = np.where(f > 0, E, hi)
        E_new = E - f/(1 - eccentricity*np.cos(E))
        E_new = np.where((E_new > lo) & (E_new < hi), E_new, (lo+hi)/2)
        E = np.where(done, E, E_new)
    raise RuntimeError('Kepler equation did not converge.')


def kepler_reference(t, r0=R0, v0=V0, mu=MU):
    """Keplerian position and velocity at specified physical times.

    The two-dimensional basis points toward periapsis and along orbital
    motion. Circular orbits instead use the initial radial direction.
    """
    r0, v0 = np.asarray(r0, float), np.asarray(v0, float)
    a, e, evec, _ = orbital_elements(r0, v0, mu)
    p = evec/e if e > 1e-12 else r0/np.linalg.norm(r0)
    q = np.sign(angmom(r0, v0))*np.array([-p[1], p[0]])
    b = a*np.sqrt(1-e*e)
    E0 = np.arctan2(np.dot(r0, q)/b, np.dot(r0, p)/a + e)
    n = np.sqrt(mu/a**3)
    mean = E0 - e*np.sin(E0) + n*np.asarray(t)
    E = solve_kepler(mean, e)
    E_dot = n/(1-e*np.cos(E))
    r = (a*(np.cos(E)-e))[..., None]*p + (b*np.sin(E))[..., None]*q
    v = (-a*np.sin(E)*E_dot)[..., None]*p + (b*np.cos(E)*E_dot)[..., None]*q
    return r, v


def simulate(method, dt, duration, r0=R0, v0=V0, mu=MU):
    """Integrate for the requested duration, with a shortened last step."""
    if method not in METHODS:
        raise ValueError(f'Unknown method: {method}')
    if not np.isfinite(dt) or not np.isfinite(duration) or dt <= 0 or duration <= 0:
        raise ValueError('Step and duration must be positive and finite.')
    # Every method/reference is evaluated at exactly the same physical endpoint.
    nsteps = max(1, int(np.ceil(duration/dt - 1e-12)))
    times = np.minimum(np.arange(nsteps+1)*dt, duration)
    times[-1] = duration
    positions = np.empty((nsteps+1, 2))
    velocities = np.empty_like(positions)
    r, v = np.asarray(r0, float).copy(), np.asarray(v0, float).copy()
    positions[0], velocities[0] = r, v
    a = accel(r, mu)
    start = time.perf_counter()
    for i in range(nsteps):
        h = times[i+1] - times[i]
        if method == 'Explicit Euler':
            r_new = r + h*v
            v_new = v + h*a
            a_new = accel(r_new, mu)
        elif method == 'Semi-implicit Euler':
            v_new = v + h*a
            r_new = r + h*v_new
            a_new = accel(r_new, mu)
        else:  # Velocity Verlet
            r_new = r + h*v + 0.5*h*h*a
            a_new = accel(r_new, mu)
            v_new = v + 0.5*h*(a+a_new)
        r, v, a = r_new, v_new, a_new
        positions[i+1], velocities[i+1] = r, v
    return times, positions, velocities, time.perf_counter()-start


def first_revolution(t, r):
    """Interpolate first return to the initial ray after one complete turn."""
    theta = np.unwrap(np.arctan2(r[:, 1], r[:, 0]))
    direction = np.sign(theta[-1]-theta[0])
    if direction == 0:
        return np.nan
    swept = direction*(theta-theta[0])
    idx = np.flatnonzero(swept >= 2*np.pi)
    if not idx.size or idx[0] == 0:
        return np.nan
    i = idx[0]
    if i == len(t)-1 and swept[i] == swept[i-1]:
        return np.nan
    f = (2*np.pi-swept[i-1])/(swept[i]-swept[i-1])
    return t[i-1]+f*(t[i]-t[i-1])


def metrics(method, dt, duration):
    t, r, v, runtime = simulate(method, dt, duration)
    r_ref, v_ref = kepler_reference(t)
    en, h = energy(r, v), angmom(r, v)
    enerr = 100*(en-en[0])/abs(en[0])
    herr = 100*(h-h[0])/abs(h[0])
    error = np.linalg.norm(r-r_ref, axis=1)
    # Time-weighted RMS includes the shortened final step correctly.
    rms = np.sqrt(np.trapezoid(error**2, t)/duration)
    turn = first_revolution(t, r)
    radius = np.linalg.norm(r, axis=1)
    T = orbital_elements()[3]
    row = dict(method=method, dt_s=dt, duration_s=duration, steps=len(t)-1,
               final_position_error_m=float(error[-1]), rms_position_error_m=float(rms),
               max_position_error_m=float(np.max(error)),
               final_velocity_error_m_s=float(np.linalg.norm(v[-1]-v_ref[-1])),
               final_energy_error_pct=float(enerr[-1]), max_abs_energy_error_pct=float(np.max(abs(enerr))),
               final_angmom_error_pct=float(herr[-1]), max_abs_angmom_error_pct=float(np.max(abs(herr))),
               first_revolution_s=float(turn), first_revolution_error_pct=float(100*(turn-T)/T),
               min_sampled_altitude_km=float((np.min(radius)-R_EARTH)/1000),
               entered_earth_at_sample=bool(np.any(radius<R_EARTH)),
               final_specific_energy_J_kg=float(en[-1]), runtime_s=runtime)
    return row, (t, r, r_ref, enerr, herr, error)


def save_csv(path, rows):
    with path.open('w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_plots(output, conv, long_rows, short_demo, long_demo, slopes):
    colors = dict(zip(METHODS, ('#d97706', '#2563eb', '#0f766e')))
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    # One period is enough to see the trajectory error without hiding the reference.
    fig, ax = plt.subplots(figsize=(6.5, 6.1))
    for method in METHODS:
        t, r, ref, *_ = short_demo[method]
        ax.plot(r[:,0]/1000, r[:,1]/1000, label=method, lw=1.5, color=colors[method])
    ax.plot(ref[:,0]/1000, ref[:,1]/1000, '--', color='black', lw=1.4, label='Kepler reference')
    ax.add_patch(plt.Circle((0,0), R_EARTH/1000, alpha=.12, color='gray', label='Earth radius'))
    ax.plot(R0[0]/1000, R0[1]/1000, 'ko', ms=4, label='Initial position')
    ax.set(xlabel='x (km)', ylabel='y (km)', title='One orbital period: 60 steps')
    ax.set_aspect('equal'); ax.legend(fontsize=8, loc='upper left'); ax.grid(alpha=.2)
    fig.tight_layout(); fig.savefig(output/'orbitcomparison.png', dpi=200); plt.close(fig)
    # Root-mean-square trajectory error versus step size.
    fig, ax = plt.subplots(figsize=(7.3,4.5))
    for method in METHODS:
        rows = [r for r in conv if r['method']==method]
        h = [r['dt_s'] for r in rows]; err = [r['rms_position_error_m'] for r in rows]
        ax.loglog(h, err, 'o-', label=f'{method}, p = {slopes[method]:.2f}', color=colors[method])
    ax.set(xlabel='Timestep h (s)', ylabel='Time-weighted RMS position error (m)', title='Convergence over one orbital period')
    ax.grid(which='both', alpha=.2); ax.legend(); fig.tight_layout(); fig.savefig(output/'convergence.png', dpi=200); plt.close(fig)
    # Distinguish long-horizon energy, angular momentum and trajectory errors.
    fig, axs = plt.subplots(3, 1, figsize=(8,8.2), sharex=True)
    for method in METHODS:
        t, r, ref, enerr, herr, err = long_demo[method]
        for ax, values in zip(axs, (enerr, herr, err/1000)):
            ax.plot(t/3600, values, color=colors[method], lw=1.2, label=method)
    axs[0].set_ylabel('Energy error (%)'); axs[1].set_ylabel('Angular-momentum\nerror (%)'); axs[2].set_ylabel('Position error (km)')
    axs[2].set_xlabel('Elapsed time (h)'); axs[0].set_title('Seven-day integration: h = 10 s')
    handles, labels = axs[0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=9, loc='upper center', ncol=3, bbox_to_anchor=(.55,.995), frameon=False)
    axs[0].set_yscale('symlog', linthresh=1e-5)
    axs[1].set_yscale('symlog', linthresh=1e-10)
    axs[2].set_yscale('symlog', linthresh=1)
    from matplotlib.ticker import SymmetricalLogLocator
    axs[0].yaxis.set_major_locator(SymmetricalLogLocator(base=10, linthresh=1e-5))
    axs[1].yaxis.set_major_locator(SymmetricalLogLocator(base=10, linthresh=1e-10))
    for ax in axs[:2]:
        ax.yaxis.get_major_locator().set_params(numticks=8)
    for ax in axs: ax.grid(alpha=.2)
    fig.tight_layout(rect=[0,0,1,.955]); fig.savefig(output/'long_horizon.png',dpi=200); plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.3,4.5))
    for method in METHODS:
        rows = [r for r in long_rows if r['method']==method]
        ax.loglog([r['dt_s'] for r in rows], [r['max_abs_energy_error_pct'] for r in rows], 'o-',label=method,color=colors[method])
    ax.set(xlabel='Timestep h (s)',ylabel='Maximum absolute energy error (%)', title='Seven-day maximum energy error')
    ax.grid(which='both',alpha=.2); ax.legend(); fig.tight_layout(); fig.savefig(output/'timestepsensitivity.png',dpi=200); plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'results')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    a,e,_,T = orbital_elements()
    print(f'a = {a/1000:.3f} km, e = {e:.8f}, analytical period = {T:.6f} s', flush=True)
    conv, long_rows, slope_rows = [], [], []
    short_demo, long_demo, slopes = {}, {}, {}
    for method in METHODS:
        rows = []
        for n in (60,120,240,480,960,1920,3840):
            row, series = metrics(method,T/n,T)
            row['steps_per_period'] = n
            rows.append(row)
            if n == 60: short_demo[method] = series
        fine = rows[-4:]
        p = np.polyfit(np.log([r['dt_s'] for r in fine]), np.log([r['rms_position_error_m'] for r in fine]), 1)[0]
        slopes[method] = float(p)
        slope_rows.append(dict(method=method, fitted_order=p, theoretical_order=2 if method=='Velocity Verlet' else 1,
                               fit_steps_per_period='480,960,1920,3840'))
        conv.extend(rows)
        print(f'{method}: measured convergence order = {p:.4f}', flush=True)
    for method in METHODS:
        for dt in DT_VALUES:
            row, series = metrics(method,dt,SEVEN_DAYS)
            long_rows.append(row)
            if dt == 10: long_demo[method] = series
            print(f'{method}, h={dt:g}s: maximum energy error {row["max_abs_energy_error_pct"]:.7g}%, RMS position error {row["rms_position_error_m"]/1000:.3f} km', flush=True)
    save_csv(args.output/'convergence.csv', conv)
    save_csv(args.output/'results.csv', long_rows)
    save_csv(args.output/'convergence_orders.csv', slope_rows)
    save_plots(args.output, conv,long_rows,short_demo,long_demo,slopes)


if __name__ == '__main__':
    main()
