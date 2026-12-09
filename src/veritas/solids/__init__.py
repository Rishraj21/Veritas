"""Linear-elastic mechanics of materials. SI inputs, rotations in radians."""
from math import cos, hypot, pi, sin, sqrt

from ..math._validation import finite, positive
from ..mechanics import pin_roller


def plane_stress(sigma_x, sigma_y, tau_xy, angle=0):
    """Tensile-positive stress, positive angle rotates the coordinate axes counterclockwise."""
    sx,sy,t = (finite(value) for value in (sigma_x,sigma_y,tau_xy))
    theta = finite(angle)
    mean, half_difference = sx/2+sy/2, sx/2-sy/2
    radius = hypot(half_difference,t)
    c,s = cos(2*theta),sin(2*theta)
    rotated = half_difference*c + t*s
    return {"sigma_x_rotated":finite(mean+rotated), "sigma_y_rotated":finite(mean-rotated),
            "tau_rotated":finite(-half_difference*s+t*c), "principal_max_in_plane":finite(mean+radius),
            "principal_min_in_plane":finite(mean-radius), "max_in_plane_shear":finite(radius),
            "von_mises":finite(hypot(mean,sqrt(3)*half_difference,sqrt(3)*t))}


def euler_buckling(youngs_modulus, second_moment, length, effective_length_factor):
    """Critical load magnitude for an ideal slender, initially straight, elastic column."""
    ei = positive(youngs_modulus,"Young's modulus") * positive(second_moment,"second moment")
    effective = positive(length,"length") * positive(effective_length_factor,"effective length factor")
    return finite((pi/effective)**2 * ei)


def bending_stress(moment, distance, second_moment):
    """Normal stress −M y/I for positive sagging moment and y measured upward from neutral axis."""
    return finite(-finite(moment)*finite(distance)/positive(second_moment,"second moment"))


def simply_supported_beam(length, youngs_modulus, second_moment, point_loads, uniform_loads, stations):
    """Prismatic Euler–Bernoulli beam. Downward applied loads positive; deflection upward positive.

    Point loads (position m, force N). Uniform segments (start m, end m, intensity N/m).
    Shear is the right-hand value, including the right support at x=L. Moment is sagging-positive.
    """
    length = positive(length,"span")
    rigidity = positive(youngs_modulus,"Young's modulus") * positive(second_moment,"second moment")
    positive(rigidity,"flexural rigidity")
    def location(x):
        x=finite(x,"station")
        if not 0 <= x <= length:
            raise ValueError("Station or load outside the beam")
        return x

    points=[(location(x),finite(p,"point load")) for x,p in point_loads]
    segments=[(location(a),location(b),finite(w,"intensity")) for a,b,w in uniform_loads]
    if any(b<=a for a,b,w in segments):
        raise ValueError("Uniform-load end must follow its start")
    nodes=[location(x) for x in stations]
    forces=[(x,0,0,-p) for x,p in points]
    forces.extend((a+(b-a)/2,0,0,-w*(b-a)) for a,b,w in segments)
    supports=pin_roller(forces,(0,0),(length,0))
    left, right = supports["pin_force"][1],supports["roller_force"][1]

    # Integrate the singularity functions up to fourth power. At x=L, y must vanish.
    def values(x):
        shear, moment, angle_ei, displacement_ei = left,left*x,left*x*x/2,left*x**3/6
        for a,p in points:
            if x >= a:
                d=x-a
                shear-=p
                moment-=p*d
                angle_ei-=p*d*d/2
                displacement_ei-=p*d**3/6
        for a,b,w in segments:
            # Split the completed part from its moment arm to avoid subtracting two large powers.
            loaded=max(0,min(x,b)-a)
            beyond=max(0,x-b)
            force=w*loaded
            shear-=force
            moment-=force*(beyond+loaded/2)
            angle_ei-=force*(beyond*beyond/2+beyond*loaded/2+loaded**2/6)
            displacement_ei-=force*(beyond**3/6+beyond*beyond*loaded/4+beyond*loaded**2/6+loaded**3/24)
        return shear,moment,angle_ei,displacement_ei

    constant=-values(length)[3]/length
    output=[]
    for x in nodes:
        v,m,angle,deflection=values(x)
        output.append({"x":x,"shear":finite(v+right if x==length else v),"moment":finite(m),
                       "slope":finite((angle+constant)/rigidity),
                       "deflection":finite((deflection+constant*x)/rigidity)})
    return {"left_reaction":left,"right_reaction":right,"stations":output}
