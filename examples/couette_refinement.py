"""Compare transient Couette diffusion against an exact decaying Fourier mode."""
from math import exp, log2, pi, sin
from veritas.fluids.differential import unsteady_couette


def refinement(cells):
    gap, viscosity, speed, duration = 0.02, 1e-5, 0.4, 5.0
    def initial(y):
        return speed * (y/gap + sin(pi*y/gap))
    result = unsteady_couette(initial, gap=gap, wall_speed=speed,
                              kinematic_viscosity=viscosity, duration=duration,
                              cells=cells, steps=cells)
    decay = exp(-viscosity * duration * (pi/gap)**2)
    return max(abs(u - speed*(y/gap + decay*sin(pi*y/gap))) for y,u in zip(result.x,result.u[-1]))


if __name__ == "__main__":
    previous = None
    print("Cells     Max error (m/s)    Observed order")
    for size in (10, 20, 40, 80):
        error = refinement(size)
        order = "—" if previous is None else f"{log2(previous/error):.4f}"
        print(f"{size:5d}     {error:.6e}       {order}")
        previous = error
