"""Local Cartesian diagnostics from supplied field derivatives, in SI."""
from math import fsum

from .kinematics import _vec, diagnostics, material_derivative
from ..math._validation import finite, positive


def continuity_residual(density, velocity, density_gradient, local_density_rate, velocity_gradient):
    """dρ/dt + u·grad ρ + ρ div u, in kg/(m³ s). J_ij=du_i/dx_j."""
    grad = _vec(velocity_gradient, 9)
    advected = material_derivative(velocity, density_gradient, local_density_rate)
    return finite(advected + positive(density, "density") * fsum(grad[::4]))


def incompressible_stress(pressure, viscosity, velocity_gradient):
    """Cauchy stress in Pa, tensile-positive, row-major, for a divergence-free field."""
    p, mu = finite(pressure), positive(viscosity, "viscosity")
    grad = _vec(velocity_gradient, 9)
    if abs(fsum(grad[::4])) > 1e-12 * max(map(abs, grad)):
        raise ValueError("Supplied gradient is inconsistent with incompressibility")
    return tuple(finite(mu * (grad[3*i+j] + grad[3*j+i]) - (p if i == j else 0))
                 for i in range(3) for j in range(3))


def momentum_residual(density, viscosity, velocity, velocity_gradient, local_acceleration,
                      pressure_gradient, velocity_laplacian, body_acceleration):
    """Incompressible constant-viscosity momentum residual (N/m³) at a point."""
    rho, mu = positive(density, "density"), positive(viscosity, "viscosity")
    diag = diagnostics(velocity, velocity_gradient, local_acceleration)
    grad_p, lap, body = (_vec(value, 3) for value in (pressure_gradient, velocity_laplacian, body_acceleration))
    return tuple(finite(rho * (a - b) + p - mu*l)
                 for a, b, p, l in zip(diag["acceleration"], body, grad_p, lap))


def unsteady_couette(initial_velocity, *, gap, wall_speed, kinematic_viscosity,
                     duration, cells=100, steps=100, method="crank_nicolson", store_every=None):
    """Unidirectional viscous diffusion between infinite plates with fixed speeds.

    The lower plate is at rest. Supply the initial interior velocity as u(y).
    The returned HeatResult holds physical positions, times, and velocity profiles.
    By default retain only the initial and final profiles.
    """
    from ..math import heat_1d
    return heat_1d(initial_velocity, length=gap, diffusivity=kinematic_viscosity, left=0,
                   right=wall_speed, duration=duration, cells=cells, steps=steps, method=method,
                   store_every=steps if store_every is None else store_every)
