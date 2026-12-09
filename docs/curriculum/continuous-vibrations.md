# Continuous-member vibrations — analytical reference

## Scope and governing equations

The one-dimensional wave equation covers small transverse vibration of a taut string, longitudinal vibration of a uniform elastic rod and torsional vibration of a uniform shaft. With constant properties, wave speed is respectively c=sqrt(T/mu), sqrt(E/rho) and sqrt(G/rho). Separation of variables gives sinusoidal/cosinusoidal modes; end constraints select the wavenumbers. For fixed-fixed ends, beta_n L=n*pi; fixed-free, beta_n L=(n-1/2)*pi; free-free rods/shafts add one zero-frequency rigid translation/rotation mode and have elastic roots n*pi. String supports fixed-fixed and fixed-free only (a taut string cannot be left tensioned with both ends unconstrained in this idealization).

Euler-Bernoulli bending is a different, fourth-order model:
rho*A*y_tt + E*I*y_xxxx = 0,
omega_n = lambda_n^2/L^2 * sqrt(E*I/(rho*A)).
Simply-supported roots lambda_n=n*pi. Cantilever roots start 1.875104, 4.694091, 7.854757. Fixed-fixed and free-free elastic roots start 4.730041, 7.853205, 10.995608. Free-free additionally has two zero-frequency rigid-body modes (translation and rotation). The browser/Python solvers tabulate the first eight elastic roots. Cantilever and fixed-fixed/free-free mode-shape constants are selected from the end conditions; mode shapes are normalized to unit maximum absolute sampled amplitude, so their sign and scale are arbitrary.

## Model assumptions and exclusions

Uniform prismatic geometry and material, constant coefficients, linear elasticity, small amplitude, no damping or forcing, no attached masses/disks, no elastic foundations, no axial-load stiffening, no gyroscopic effects. String is taut with constant tension. Shaft is a uniform circular Saint-Venant torsion member; J cancels only for constant J. Euler-Bernoulli beam neglects shear deformation and rotary inertia, so thick/deep beams or higher modes may require Timoshenko theory. Frequency output includes rad/s and Hz. Count means 1–8 elastic modes; free-free rigid modes are additional. Returned mode-shape samples are illustrative interpolation samples, not an FE mesh.

## Research reviewed

- IIT/IISc NPTEL, [Review on Linear Vibrating Systems, Lecture 2](https://archive.nptel.ac.in/content/storage2/courses/112103022/module1/lec2/10.html): wave-equation form for string, rod and shaft, Euler-Bernoulli beam equation and boundary-dependent beam frequency factors (table 1.2.1).
- A.F. Bower, Applied Mechanics of Solids, [Section 10.4: Solutions for Rods and Beams](https://solidmechanics.org/Text/Chapter10_4/Chapter10_4.php): separation solution, free/pinned/cantilever beam boundary conditions, determinant condition and mode superposition.
- MIT OpenCourseWare 2.003SC, [Beam natural frequencies, boundary conditions and dispersion](https://ocw.mit.edu/courses/2-003sc-engineering-dynamics-fall-2011/resources/the-vibration-of-beams-natural-frequencies-as-a-function-of-boundary-conditions-dispersion-in-wave-propagation/): course session covers wave propagation in strings, rods and beams and boundary-condition dependence.

## Verification

JavaScript and Python implementations share model schema and formula conventions. Regression cases check string/rod/shaft wave speeds, fixed-free half-wave roots, free-free rigid modes, simply-supported beam roots, cantilever and fixed-fixed roots, beam shape endpoints, and invalid inputs. Browser smoke opens the calculator and checks the cantilever first root. These are analytical regression checks, not a measured physical validation. Hosted CI status is recorded separately in release readiness.

## Hosted verification record

On candidate code commit `de2913fb0f6a31ccde087dac76ee0c24b5bafd84`, GitHub Actions pull-request run [48424485119](https://github.com/Rishraj21/Veritas/actions/runs/48424485119) completed successfully: standard Python 3.10–3.13, accelerated Python 3.10 and 3.13 (including NumPy/SciPy extras), Node browser regression suite, and Playwright Chromium UI smoke. The smoke checks the cantilever calculator's four-mode default, first dimensionless root and invalid-tension handling. An earlier smoke attempt failed because the test selected a home-link label that did not exist on the MDOF page; the selector was corrected to `Laboratory home` and the complete rerun passed. This verifies software regression behavior, not experimental accuracy.
