# Orbital Dynamics and Numerical Integration

I revisited my original orbital mechanics simulation after studying ordinary differential equations and numerical methods in Numerical Analysis and Scientific Computing at Florida Institute of Technology. The mathematical problem is to solve an initial-value problem; the physical problem is to predict the trajectory of a satellite in a gravitational field.

I compare explicit Euler, semi-implicit Euler and Velocity Verlet with the analytical Keplerian solution to examine both accuracy over a fixed interval and the long-term conservation of physical quantities.

![Comparison of the three numerical integrators and the reference orbit](results/orbitcomparison.png)

*Trajectories over one analytical orbital period using 60 integration steps. The explicit Euler trajectory does not complete one revolution by that time.*

## 1. Equations of motion

Consider a satellite of mass $m$ moving in two dimensions around Earth, of mass $M$. Its position, measured from Earth's center, is $\mathbf r=(x,y)$, and its velocity is $\mathbf v=d\mathbf r/dt$. Let $G$ be the gravitational constant and $r=\lVert\mathbf r\rVert$ the distance from Earth's center.

Newton's law of gravitation gives an attractive force directed toward Earth:

$$
\mathbf F=-\frac{GMm}{r^2}\frac{\mathbf r}{r}=-\frac{GMm}{r^3}\mathbf r.
$$

Newton's second law gives $\mathbf F=m\mathbf a$. Equating the two expressions and dividing by $m$ isolates acceleration. Defining the gravitational parameter $\mu=GM$,

$$
\frac{d^2\mathbf r}{dt^2}=-\frac{\mu}{r^3}\mathbf r.
$$

Numerical methods for first-order equations can be applied by introducing velocity as an independent component of the unknown state. The second-order equation becomes the coupled system

$$
\frac{d\mathbf r}{dt}=\mathbf v,\qquad
\frac{d\mathbf v}{dt}=-\frac{\mu}{r^3}\mathbf r.
$$

In Cartesian coordinates the state consists of four quantities: $x$, $y$, $v_x$ and $v_y$. The derivatives are

$$
\frac{d}{dt}\begin{bmatrix}x\\y\\v_x\\v_y\end{bmatrix}
=\begin{bmatrix}v_x\\v_y\\-\mu x/(x^2+y^2)^{3/2}\\-\mu y/(x^2+y^2)^{3/2}\end{bmatrix}.
$$

The code advances this system from the same starting conditions as my original project:

| Quantity | Value |
|---|---:|
| Initial position | (7000, 0) km |
| Initial velocity | (0, 7.500) km/s |
| Gravitational parameter, $\mu$ | $3.9857128\times10^{14}$ m³/s² |
| Semimajor axis | 6916.337 km |
| Eccentricity | 0.0120964 |
| Analytical orbital period | 5724.547 s (95.409 min) |

## 2. Numerical methods

Let $t_n$ denote the current time, $h$ the timestep, and $\mathbf r_n$, $\mathbf v_n$, $\mathbf a_n$ the current position, velocity and gravitational acceleration.

### Explicit Euler

The Taylor expansion of a differentiable function $y$ is

$$
y(t_n+h)=y(t_n)+h y'(t_n)+\frac{h^2}{2}y''(t_n)+\cdots.
$$

Discarding the terms of order $h^2$ and above gives the forward Euler approximation. Applying it to both first-order equations,

$$
\begin{aligned}
\mathbf r_{n+1}&=\mathbf r_n+h\mathbf v_n,\\
\mathbf v_{n+1}&=\mathbf v_n+h\mathbf a_n.
\end{aligned}
$$

Both updates use the old state, so the acceleration does not respond to the new position within the timestep. The local truncation error is $O(h^2)$, giving first-order global accuracy over a fixed time interval.

### Semi-implicit Euler

The velocity is first updated using the old acceleration, then the new velocity is used to update position:

$$
\begin{aligned}
\mathbf v_{n+1}&=\mathbf v_n+h\mathbf a_n,\\
\mathbf r_{n+1}&=\mathbf r_n+h\mathbf v_{n+1}.
\end{aligned}
$$

This method is still first-order accurate. However, for this separable Hamiltonian system its velocity and position updates are symplectic. They tend to preserve the geometry of orbital motion more effectively than forward Euler.

### Velocity Verlet

Keeping the second-order term of the position Taylor expansion gives

$$
\mathbf r_{n+1}=\mathbf r_n+h\mathbf v_n+\tfrac12h^2\mathbf a_n.
$$

The new acceleration is then computed from the new position. The velocity increment is the integral of acceleration over the timestep:

$$
\mathbf v_{n+1}-\mathbf v_n=\int_{t_n}^{t_n+h}\mathbf a(t)\,dt.
$$

Approximating this integral by the trapezoidal rule gives the velocity update:

$$
\mathbf v_{n+1}=\mathbf v_n+\frac{h}{2}(\mathbf a_n+\mathbf a_{n+1}).
$$

Velocity Verlet is a second-order, symplectic and time-reversible method for position-dependent forces with fixed timesteps. Its global error scales as $O(h^2)$ over a finite time interval.

## 3. Analytical reference: Kepler's equation

The original project used a fine-step Velocity Verlet trajectory as its reference. That trajectory still contains discretization error. Here I use Keplerian propagation instead.

The specific orbital energy $\varepsilon$ (energy per unit satellite mass) and signed specific angular momentum $\ell_z$ are

$$
\varepsilon=\frac12\lVert\mathbf v\rVert^2-\frac{\mu}{r},
\qquad
\ell_z=xv_y-yv_x.
$$

For a bound gravitational orbit, the semimajor axis $a$ and eccentricity $e$ follow from the initial energy and angular momentum:

$$
a=-\frac{\mu}{2\varepsilon},
\qquad
e=\sqrt{1+\frac{2\varepsilon\ell_z^2}{\mu^2}}.
$$

In the implementation, the eccentricity vector is used to obtain both the eccentricity and the direction of periapsis:

$$
\mathbf e=\frac{(\lVert\mathbf v\rVert^2-\mu/r)\mathbf r-(\mathbf r\cdot\mathbf v)\mathbf v}{\mu}.
$$

For an ellipse, let $b=a\sqrt{1-e^2}$ be its semiminor axis and $E$ the eccentric anomaly. In an orbital coordinate system with one axis directed toward periapsis and the origin at the gravitational focus, the position is

$$
X=a(\cos E-e),\qquad Y=b\sin E.
$$

Kepler's second law states that the line joining the satellite and Earth sweeps out equal areas in equal times. The swept area from periapsis is $ab(E-e\sin E)/2$. Dividing by the total area $\pi ab$ gives the fraction of an orbital period elapsed.

If $\mathcal M$ is the mean anomaly and $n=\sqrt{\mu/a^3}$ the mean orbital angular rate,

$$
\mathcal M(t)=\mathcal M_0+nt,\qquad
\mathcal M=E-e\sin E.
$$

The constant $\mathcal M_0$ is calculated from the initial position rather than assuming the orbit starts at periapsis. The period follows from $T=2\pi/n$:

$$
T=2\pi\sqrt{\frac{a^3}{\mu}}.
$$

The remaining numerical problem is scalar root-finding. To solve for eccentric anomaly at a given time, define $f(E)=E-e\sin E-\mathcal M$. Newton's method approximates the root via

$$
E_{k+1}=E_k-\frac{E_k-e\sin E_k-\mathcal M}{1-e\cos E_k}.
$$

The solver brackets the root to safeguard Newton's method. For $0\leq e<1$, the derivative $1-e\cos E$ is strictly positive, so the wrapped equation has a unique root. The reference is analytical in its orbital formulation, with only the scalar equation solved numerically to a small residual; it does not time-step the equations of motion.

## 4. Conservation and convergence

The force is central and conservative. The continuous specific energy and angular momentum therefore remain constant.

For energy, using $d\mathbf r/dt=\mathbf v$ and $d\mathbf v/dt=\mathbf a$ gives

$$
\frac{d\varepsilon}{dt}=\mathbf v\cdot\mathbf a+\frac{\mu}{r^3}\mathbf r\cdot\mathbf v=0.
$$

Angular momentum is conserved since the gravitational acceleration is parallel to the radial vector:

$$
\frac{d}{dt}(\mathbf r\times\mathbf v)=\mathbf v\times\mathbf v+\mathbf r\times\mathbf a=0.
$$

Semi-implicit Euler and Velocity Verlet preserve angular momentum for this central-force problem in exact arithmetic: a radial velocity kick changes no angular momentum, and a drift parallel to the updated velocity changes none either. Floating-point arithmetic introduces small deviations.

Forward Euler updates position using the old velocity and velocity using the old acceleration. Expanding the discrete cross product gives

$$
\boldsymbol\ell_{n+1}
=(\mathbf r_n+h\mathbf v_n)\times(\mathbf v_n+h\mathbf a_n)
=\boldsymbol\ell_n+h^2\mathbf v_n\times\mathbf a_n
=\left(1+\frac{h^2\mu}{r_n^3}\right)\boldsymbol\ell_n.
$$

This explains the systematic angular-momentum increase seen in forward Euler without requiring a purely empirical interpretation of the plot.

### Convergence experiment

I integrate each method for exactly one analytical period with 60, 120, 240, 480, 960, 1920 and 3840 steps. The position error at time $t$ is $d(t)=\lVert\mathbf r_{num}(t)-\mathbf r_{ref}(t)\rVert$. Rather than comparing only the final point, I measure the trajectory's time-weighted RMS error,

$$
D_{RMS}=\sqrt{\frac{1}{T}\int_0^T d(t)^2\,dt}.
$$

The time integral is evaluated by the trapezoidal rule. If $D_{RMS}\approx C h^p$, taking logarithms gives $\log D_{RMS}\approx \log C+p\log h$. Linear least squares on the four finest timesteps estimates the observed global order $p$.

![Convergence comparison showing first-order and second-order numerical behavior](results/convergence.png)

| Method | Expected order | Measured order |
|---|---:|---:|
| Explicit Euler | 1 | 0.9552 |
| Semi-implicit Euler | 1 | 0.9928 |
| Velocity Verlet | 2 | 2.0000 |

The first-order slopes approach one as the timestep decreases, and the second-order method closely follows the predicted quadratic convergence. A finite-range fit is not a proof of asymptotic order.

### Seven-day stability experiment

For the same initial conditions, all methods are integrated for 604,800 s using nominal timesteps of 1, 5, 10, 30, 60, 120 and 300 s. The final step is shortened if needed to reach the exact comparison time.

I record both the endpoint and maximum absolute relative errors in energy and angular momentum, RMS and maximum position errors, and the first completed revolution time. A first-return time is not treated as an invariant orbital period when the numerical trajectory changes.

![Energy, angular momentum and position errors over seven days, at a ten-second timestep](results/long_horizon.png)

| Method, h = 10 s | Maximum absolute energy error | Maximum absolute angular-momentum error | RMS position error |
|---|---:|---:|---:|
| Explicit Euler | 71.8896% | 88.3570% | 20,428 km |
| Semi-implicit Euler | 0.02032% | $7.70\times10^{-13}$% | 168.2 km |
| Velocity Verlet | 0.0001455% | $2.70\times10^{-12}$% | 103.7 km |

Angular-momentum errors for the two symplectic methods are near floating-point roundoff. A small energy or angular-momentum error does not guarantee an accurate position: phase errors can accumulate even when the approximate trajectory remains bounded.

![Maximum energy error across the seven-day timestep sweep](results/timestepsensitivity.png)

At the coarsest 300 s timestep, explicit Euler even produces a positive final specific energy, incorrectly suggesting an unbound orbit. Semi-implicit Euler enters the drawn Earth radius at a sampled point. These are numerical artifacts; the reference ellipse remains above Earth's surface. The study keeps those cases to expose the limits of the integrators rather than portray them as physical trajectories. The results do not imply that Velocity Verlet always gives the lowest endpoint or RMS-position error at every timestep.

## 5. Run the simulation

Tested with Python 3.12.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python orbit.py
python -m unittest discover -s tests -v
```

The code uses NumPy for numerical computation and Matplotlib for visualizations. Pass `--output path/to/results` to write the outputs into a different folder.

| Path | Purpose |
|---|---|
| `orbit.py` | Gravitational model, numerical integrators, Kepler reference and experiments |
| `results/convergence.csv` | One-period timestep refinement results |
| `results/convergence_orders.csv` | Fitted and theoretical orders |
| `results/results.csv` | Seven-day comparison, including invariant errors, first return, sampled altitude and runtime |
| `results/*.png` | Figures from the experiments |
| `tests/test_orbit.py` | Numerical validation of the formulas, benchmark and convergence |

## Scope and limitations

Earth is a fixed spherical point mass and the satellite is a test particle. No thrust, atmospheric drag, Earth oblateness or other gravitating bodies are modeled. No collision event is solved; the Earth-radius flag detects only sampled positions inside the reference radius. At very large timesteps, an apparent trajectory should not be interpreted as a feasible orbit.

The revised project was developed from the original repository with AI assistance. Its purpose is to connect numerical methods to the physics of orbital motion and to make the error analysis reproducible.

MIT License. See [LICENSE](LICENSE).
