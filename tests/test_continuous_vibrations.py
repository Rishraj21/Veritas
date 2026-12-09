import math
import pytest
from veritas.vibrations.continuous import continuous_modes


def near(a, b, tol=1e-9):
    assert abs(a-b) <= tol*(1+abs(b))


def test_string_rod_shaft_wave_equations():
    s = continuous_modes(dict(kind="string", length=1, tension=100, linear_density=1, count=3))
    near(s["wave_speed_m_per_s"], 10)
    near(s["modes"][0]["omega_rad_s"], 10*math.pi)
    sf = continuous_modes(dict(kind="string", length=2, tension=100, linear_density=1, boundary="fixed-free"))
    near(sf["modes"][0]["dimensionless_root"], math.pi/2)
    r = continuous_modes(dict(kind="rod", length=2, youngs_modulus=200e9, density=8000, boundary="fixed-free"))
    near(r["wave_speed_m_per_s"], 5000)
    near(r["modes"][0]["omega_rad_s"], 5000*math.pi/4)
    rf = continuous_modes(dict(kind="rod", length=2, youngs_modulus=200e9, density=8000, boundary="free-free", count=2))
    assert rf["modes"][0]["rigid_body"]
    near(rf["modes"][1]["omega_rad_s"], 5000*math.pi/2)
    sh = continuous_modes(dict(kind="shaft", length=1, shear_modulus=80e9, density=8000))
    near(sh["wave_speed_m_per_s"], math.sqrt(10e6))
    near(sh["modes"][0]["omega_rad_s"], math.pi*math.sqrt(10e6))


def test_beam_boundary_roots_and_shapes():
    base = dict(kind="beam", length=2, count=3, youngs_modulus=200e9, density=7800, area=.001, second_moment=1e-6)
    scale = math.sqrt(base["youngs_modulus"]*base["second_moment"]/(base["density"]*base["area"]))
    ss = continuous_modes(dict(base, boundary="simply-supported"))
    near(ss["modes"][0]["dimensionless_root"], math.pi)
    near(ss["modes"][0]["omega_rad_s"], math.pi**2*scale/4)
    near(ss["modes"][0]["shape_samples"][0]["amplitude"], 0)
    near(ss["modes"][0]["shape_samples"][-1]["amplitude"], 0)
    cant = continuous_modes(dict(base, boundary="cantilever"))
    near(cant["modes"][0]["dimensionless_root"], 1.875104068711961)
    near(cant["modes"][0]["shape_samples"][0]["amplitude"], 0)
    fixed = continuous_modes(dict(base, boundary="fixed-fixed"))
    near(fixed["modes"][0]["dimensionless_root"], 4.730040744862704)
    near(fixed["modes"][0]["shape_samples"][-1]["amplitude"], 0)
    free = continuous_modes(dict(base, boundary="free-free"))
    assert [m["family"] for m in free["modes"][:2]] == ["rigid-body", "rigid-body"]
    near(free["modes"][2]["dimensionless_root"], 4.730040744862704)


def test_invalid_inputs():
    with pytest.raises(ValueError):
        continuous_modes(dict(kind="string", length=1, tension=0, linear_density=1))
    with pytest.raises(ValueError):
        continuous_modes(dict(kind="rod", length=1, youngs_modulus=1, density=-1))
    with pytest.raises(ValueError):
        continuous_modes(dict(kind="beam", length=1, youngs_modulus=1, density=1, area=1, second_moment=1, boundary="fixed-free"))
    with pytest.raises(ValueError):
        continuous_modes(dict(kind="shaft", length=1, shear_modulus=1, density=1, count=9))
