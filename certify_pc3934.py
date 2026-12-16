"""Exact algebra followed by a finite Jacobi–Ritz and radial stress test."""

from fractions import Fraction as Rat
from functools import lru_cache

import numpy as np
import sympy as sy
from scipy.special import eval_jacobi, roots_jacobi
from scipy.linalg import eigh


def check(label, condition):
    if not condition:
        raise ArithmeticError(label)
    print('PASS:', label)


def bridges():
    coord, alpha, spin, azimuth, nu = sy.symbols('x alpha s m nu')
    xi = 1+alpha
    polar = 1+alpha*coord**2
    weight = (1-coord**2)*polar
    phase = xi*(nu*(1-coord**2)-azimuth)
    wave = -phase-spin*weight.diff(coord)/2
    curvature = 2*alpha*(1+2*spin**2)*coord**2
    physical = wave**2/weight+4*spin*xi*nu*coord+curvature
    hiz = (phase+spin*weight.diff(coord)/2)**2/weight-2*spin*phase.diff(coord)+curvature
    mixed = xi**2*azimuth*nu/polar
    printed = 2*alpha*coord**2*(1+2*spin**2+mixed)
    printed += (xi*azimuth+spin*coord*(xi-2*alpha*(1-coord**2)))**2/weight
    printed += (-xi**3*nu**2*coord**2+2*nu*spin*coord*xi**2)/polar
    converted = printed-2*xi**2*azimuth*nu+xi**2*nu**2
    single = (wave+xi*nu*(1-coord**2))**2/weight+curvature-mixed
    single += (xi**2*nu**2*(1-coord**2)+2*nu*spin*coord*xi**2)/polar
    check('angular conventions and single-cross-term comparison', all(
        sy.cancel(value-physical) == 0 for value in (hiz, converted, single-mixed)))
    size = sy.Symbol('size')
    check('angular square and large-index remainder', all(sy.expand(value) == 0 for value in (
        wave.diff(coord)-2*xi*nu*coord-spin*(1-alpha+6*alpha*coord**2),
        (size-2*coord)**2-(size**2-4)*(1-coord**2)-(size*coord-2)**2)))

    radius, width, eig, mass, axis_sq, quad, const = sy.symbols('r W K M a2 t u')
    delta = axis_sq+(1-alpha)*radius**2-2*mass*radius-radius**4/width
    phase = quad*radius**2+const
    slope = delta.diff(radius)
    raw = (phase**2-sy.I*spin*phase*slope)/delta+2*sy.I*spin*phase.diff(radius)
    raw += -2*(1+spin)*(1+2*spin)*radius**2/width+spin*(1-alpha)-eig
    logder = -spin*slope/(2*delta)
    transformed = raw+delta*(logder.diff(radius)+logder**2)+(1+spin)*slope*logder
    target = (phase-sy.I*spin*slope/2)**2/delta+2*sy.I*spin*phase.diff(radius)
    target -= 2*(1+2*spin**2)*radius**2/width+eig
    normal = (target-slope.diff(radius)/2)/delta+slope**2/(4*delta**2)
    scaled, imag = width*delta, -sy.I*width*phase
    bracket = (scaled.diff(radius)**2/4-(imag-spin*scaled.diff(radius)/2)**2)/scaled**2
    bracket += (-2*spin*imag.diff(radius)-2*(1+2*spin**2)*radius**2-width*eig-scaled.diff(radius, 2)/2)/scaled
    check('physical radial gauge and normal coefficient', all(sy.cancel(value) == 0 for value in (
        2*delta*logder+spin*slope, transformed-target, normal-bracket)))
    inner, outer = sy.symbols('p c')
    total = inner+1+outer
    coord = (1+total)*(radius-inner)/((1-inner)*(radius+total))
    jac = coord.diff(radius)
    root_form = (radius+total)*(radius-inner)*(radius-1)*(outer-radius)
    geometric = total**2-inner-inner*outer-outer
    check('quartic roots and Mobius normal gauge', sy.expand(root_form+radius**4
          -geometric*radius**2+(total*(inner+inner*outer+outer)-inner*outer)*radius-inner*outer*total) == 0
          and sy.cancel((radius+total)*jac.diff(radius)+2*jac) == 0)


def heun():
    coord, end, spin, event, cosmo, inner, shift = sy.symbols('z Z s A B C H')
    left = coord - 1
    right = end - coord
    weight = left*right
    first = spin-event-inner
    second = -spin-event-inner
    third = inner-event
    fourth = inner+event+2*cosmo
    free = sy.S.Half + (event+inner)**2*end - (event**2+inner*event+event*cosmo-inner*cosmo) + shift
    normal = free + coord*left*((third+fourth)**2-1)/(4*right) + third*fourth*(coord-sy.S.Half)
    normal -= first*second*(coord/2-end)/coord - right*((first+second)**2-1)/(4*coord*left)
    phase = (event+inner)*right + (cosmo+inner)*left
    reduced = normal/coord + 1 + weight.diff(coord)**2/(4*weight) - phase**2/weight
    target = sy.Rational(1, 4)-4*event*cosmo + (shift+spin**2/2+(end+1)/4)/coord - (spin**2-sy.Rational(1, 4))*end/coord**2
    check('permuted (3.11) normal form', sy.cancel(reduced-target) == 0)
    flipped = -(event+inner)*right + (cosmo+inner)*left
    fourth_residue = -event-cosmo-inner
    check('opposite horizon gauges', sy.cancel((phase**2-flipped**2)/weight
          - 4*event*cosmo + 4*inner*fourth_residue) == 0)
    pivot = sy.Symbol('b')
    offset = coord-pivot
    kinetic = 2*weight-offset*weight.diff(coord)
    check('kinetic identities', all(sy.expand(expr) == 0 for expr in (
        kinetic-(end-1)*offset-2*right*(pivot-1),
        kinetic+(end-1)*offset-2*left*(end-pivot),
        kinetic-weight-offset**2-(pivot-1)*(end-pivot))))


def starobinsky():
    radius, axis, quad, mass, curvature, freq, const, eig = sy.symbols('r h d M L t u K')
    delta = axis+quad*radius**2-2*mass*radius-curvature*radius**4
    for spin in (1, 2):
        size = 2*spin
        field = sy.Function('Y')(radius)

        def gauged(value, index):
            return (delta*value.diff(radius, 2)
                    + ((1-index)*delta.diff(radius)+2*(freq*radius**2+const))*value.diff(radius)
                    + ((1-2*index)*2*freq*radius-index*quad
                       - 2*curvature*(1-index)*(1-2*index)*radius**2-eig)*value)

        check(f'spin {spin} intertwining', sy.expand(gauged(field, spin).diff(radius, size)
              - gauged(field.diff(radius, size), -spin)) == 0)
        columns = []
        for power in range(size):
            basis = radius**power
            result = gauged(basis, spin)
            poly = sy.Poly(result, radius)
            if poly.degree() >= size:
                raise ArithmeticError('polynomial invariance')
            columns.append([poly.nth(row) for row in range(size)])
        det = sy.Matrix(columns).det().expand()
        expected = (eig+quad)**2+4*freq*const if spin == 1 else det.subs(mass, 0)-144*mass**2*freq**2
        check(f'spin {spin} polynomial obstruction', sy.expand(det-expected) == 0)


def current():
    coord, pivot, slope = sy.symbols('z b gamma', real=True)
    weight, factor, potential = [sy.Function(name)(coord) for name in ('P', 'f', 'V')]
    offset = coord-pivot
    phase = slope*offset
    field, dual = [sy.Function(name)(coord) for name in ('U', 'Ubar')]
    first, second = field.diff(coord), dual.diff(coord)
    mixed = (first*dual+second*field)/2
    flux = -weight*factor*(offset*first*second+mixed)
    flux += (factor*potential-sy.Rational(1, 6))*offset*field*dual
    kinetic = factor*(2*weight-offset*weight.diff(coord))+weight*offset*factor.diff(coord)
    bulk = kinetic*first*second+(weight*factor.diff(coord)+offset/3)*mixed
    bulk += (sy.Rational(1, 6)-offset*(factor*potential).diff(coord))*field*dual
    substitutions = {}
    for value, sign in ((field, 1), (dual, -1)):
        derivative = value.diff(coord)
        substitutions[value.diff(coord, 2)] = (potential*value-weight.diff(coord)*derivative
            - sign*sy.I*(2*phase*derivative+slope*value))/weight
    check('current divergence for either phase',
          sy.expand(flux.diff(coord).subs(substitutions)+bulk) == 0)
    cross = weight*factor.diff(coord)+offset/3
    cost = sy.Symbol('cost')
    check('bulk square completion', sy.expand(cost*(first+cross*field/(2*cost))
          *(second+cross*dual/(2*cost))-cross**2*field*dual/(4*cost)
          -cost*first*second-cross*mixed) == 0)
    base, linear, inverse = sy.symbols('V0 linear inverse')
    radial = base+linear/coord-inverse/coord**2
    check('potential derivative signs', sy.cancel((coord*radial).diff(coord)-base-inverse/coord**2) == 0
          and sy.cancel(-coord**5*(radial/coord**2).diff(coord)
                        -2*base*coord**2-3*linear*coord+4*inverse) == 0)
    left = max(Rat(1, 16), Rat(1, 9))/(4*Rat(7, 8))
    right = max(Rat(1, 16), 1/(36*Rat(4, 9)))/Rat(3, 4)
    check('strict square completions and endpoint sign',
          max(left, right) <= Rat(1, 12) < Rat(1, 6) < Rat(4, 9)*(Rat(1, 4)+Rat(5, 6)))


def geometry():
    inner, outer = sy.symbols('p c')
    total = inner+1+outer
    den = (outer+total)*(1-inner)
    numerator = (1+total)*(outer-inner)
    shift = 2*((inner+outer)**2+(1+outer)**2)-outer+total*inner
    remainder = 4*(1+inner)**2+(2*outer**2+2*outer*inner+2*outer+inner**2+1)/4
    check('accessory coefficient', sy.expand(shift+2*den+(numerator+den)/4
          -15*numerator/4-remainder) == 0)
    xi, speed = Rat(207, 200), Rat(23, 200)
    small = 2*(2-xi)-20*xi*speed
    large = 9*(1-speed)**2-4-24*xi*speed
    check('angular bounds for all m', min(small, large) >= -Rat(1, 2)
          and 3*(1-speed) > 2 and 6*(1-speed)**2 > 8*xi*speed)
    inner, outer = Rat(1, 5), Rat(6, 5)
    total = inner+1+outer
    base = inner**2+1+outer**2+inner+inner*outer+outer
    low, high = Rat(135, 1000), Rat(136, 1000)
    check('metric root bracket', low*(base+low) < inner*outer*total < high*(base+high))
    numerator = (1+total)*(outer-inner)
    den = (outer+total)*(1-inner)
    remainder = 4*(1+inner)**2+(2*outer**2+2*outer*inner+2*outer+inner**2+1)/4
    mass_max = (total*(inner+inner*outer+outer)-inner*outer)/(2*(base+low))
    check('strict interior example with a/M > 0.84',
          numerator/den == Rat(85, 72) < Rat(3, 2) and 1+high/(base+low) < xi
          and 0 < 2*high/(base+2*low-(inner+outer)**2) < speed
          and remainder-(base+high)/2 > 5*numerator/4 and low > (Rat(84, 100)*mass_max)**2)


def accessory():
    step, slope0, bend0, residue, speed, spin, regular = sy.symbols('step slope bend eta speed s regular')
    scaled = slope0+bend0*step/2
    derivative = slope0+bend0*step
    phase0 = slope0*residue+speed*step
    local = (derivative**2/4-(phase0-spin*derivative/2)**2)/scaled**2
    local += step*(regular-bend0/2)/scaled
    leading = sy.Rational(1, 4)-(residue-spin/2)**2
    simple0 = (-2*(residue-spin/2)*(speed-residue*bend0/2-spin*bend0/4)
               -bend0/4+regular)/slope0
    check('normal Laurent coefficients at a simple root',
          sy.cancel(local.subs(step, 0)-leading) == 0
          and sy.cancel(local.diff(step).subs(step, 0)-simple0) == 0)
    inner, outer, spin, quad, const, eig = sy.symbols('p c s t u K')
    radius = sy.Symbol('r')
    total = inner + 1 + outer
    den = (outer + total)*(1-inner)
    end = (1+total)*(outer-inner)/den
    delta = (radius+total)*(radius-inner)*(radius-1)*(outer-radius)
    phase = quad*radius**2 + const
    event_res, cos_res, inner_res = [(phase/delta.diff(radius)).subs(radius, root)
                                     for root in (1, outer, inner)]
    slope = delta.diff(radius).subs(radius, inner)
    bend = delta.diff(radius, 2).subs(radius, inner)
    jac = (1+total)/((1-inner)*(inner+total))
    double = sy.Rational(1, 4)-(inner_res-spin/2)**2
    simple = (-2*(inner_res-spin/2)*(2*quad*inner-inner_res*bend/2-spin*bend/4)
              -bend/4-4*spin*quad*inner-2*(1+2*spin**2)*inner**2-eig)/slope
    direct = end*(simple+2*double/(inner+total))/jac-(end+1)*double
    first, second = spin-event_res-inner_res, inner_res-event_res
    third, fourth = -spin-event_res-inner_res, inner_res+event_res+2*cos_res
    shift = (eig+((inner+outer)**2+(1+outer)**2)*spin**2/2-outer+total*inner)/den
    free = (sy.S.Half+(event_res+inner_res)**2*end-event_res**2-inner_res*event_res
            -event_res*cos_res+inner_res*cos_res+shift)
    heun = (free-third*fourth/2-first*second/2
            +(1-end)*((first+second)**2-1)/4)
    residual = direct-heun
    for sample in [(0,0,0,0), (1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1),
                   (1,1,0,0), (1,0,1,0), (0,1,1,0)]:
        if sy.factor(residual.subs(dict(zip((spin, quad, const, eig), sample)))) != 0:
            raise ArithmeticError('Heun accessory mismatch')
    print('PASS: physical radial accessory (symbolic horizons)')


@lru_cache(None)
def basis_data(order, north, south):
    nodes, weights = roots_jacobi(4*order, max(0, north-1), max(0, south-1))
    weights *= (1-nodes)**min(north, 1)*(1+nodes)**min(south, 1)
    basis = np.array([eval_jacobi(degree, north, south, nodes) for degree in range(order)])
    deriv = np.array([np.zeros_like(nodes) if degree == 0 else
                      (degree+north+south+1)/2*eval_jacobi(degree-1, north+1, south+1, nodes)
                      for degree in range(order)])
    deriv += basis*(south/(2*(1+nodes))-north/(2*(1-nodes)))
    return nodes, weights, basis, deriv


def angular(order, spin, azimuth, nu, alpha, comparison=False):
    xi = 1+alpha
    nodes, weights, basis, deriv = basis_data(order, abs(azimuth+spin), abs(azimuth-spin))
    delta = (1-nodes**2)*(1+alpha*nodes**2)
    phase = xi*(nu*(1-nodes**2)-azimuth)
    potential = ((phase-spin*nodes*(1-alpha+2*alpha*nodes**2))**2/delta
                 +4*spin*xi*nu*nodes+2*(2*spin**2+1)*alpha*nodes**2)
    if comparison:
        potential += xi**2*azimuth*nu/(1+alpha*nodes**2)
    matrix = (deriv*(delta*weights)) @ deriv.T + (basis*(weights*potential)) @ basis.T
    return eigh(matrix, (basis*weights) @ basis.T, eigvals_only=True, subset_by_index=[0, 0])[0]


def numerical():
    inner, outer, total = 0.2, 1.2, 2.4
    axis_sq = (np.sqrt(4.12**2+4*inner*outer*total)-4.12)/2
    width, axis = 4.12+axis_sq, np.sqrt(axis_sq)
    mass, alpha = 3.696/(2*width), axis_sq/width
    xi, den, end = 1+alpha, 2.88, 85/72
    lower, upper = [2*axis/(width+axis_sq-gap**2) for gap in (1.2, 1.4)]
    quartic = np.poly1d([-1/width, 0, 1-alpha, -2*mass, axis_sq])
    print(f'a/M={axis/mass:.12f}, ratio interval=({lower:.12f}, {upper:.12f})')
    grid = np.linspace(1, end, 2001)
    weight = (grid-1)*(end-grid)
    minima = np.full(4, np.inf)
    minimum, error = np.inf, 0
    for azimuth in range(-5, 6):
        values = []
        for spin in (-2, 2):
            for ratio in np.linspace(lower, upper, 17):
                omega = azimuth*ratio
                nu = axis*omega
                eig = angular(24, spin, azimuth, nu, alpha)
                error = max(error, abs(eig-angular(16, spin, azimuth, nu, alpha)))
                values.append((eig, angular(24, spin, azimuth, nu, alpha, True)))
                if not azimuth or not lower < ratio < upper:
                    continue
                event_res, cos_res, inner_res, neg_res = [
                    -xi*((root**2+axis_sq)*omega-axis*azimuth)/quartic.deriv()(root)
                    for root in (1, outer, inner, -total)]
                pivot = 1+(end-1)*(event_res+inner_res)/(event_res+cos_res+2*inner_res)
                if not 1 < pivot < end:
                    raise ArithmeticError('pivot outside interval')
                offset = grid-pivot
                base = .25+4*inner_res*neg_res
                inverse = 15*end/4
                linear = inverse+(width*eig+7.46)/den
                potential = base+linear/grid-inverse/grid**2
                deriv = -linear/grid**2+2*inverse/grid**3
                factor = np.where(offset < 0, grid, (pivot/grid)**2)
                slope = np.where(offset < 0, 1, -2*factor/grid)
                kinetic = factor*(2*weight-offset*(end+1-2*grid))+weight*slope*offset
                schur = 1/6-offset*(slope*potential+factor*deriv)-(weight*slope+offset/3)**2/(4*kinetic)
                minima = np.minimum(minima, [potential.min(), kinetic.min(), schur.min(),
                                             (factor*potential)[[0, -1]].min()-1/6])
        physical, comparison = np.min(values, axis=0)
        minimum = min(minimum, physical)
        print(f'm={azimuth:2d}  min K={physical:.8f}  min comparison={comparison:.8f}')
    print('min V, kinetic, Schur, endpoint:', ' '.join(f'{value:.9f}' for value in minima))
    check('sampled minima and Ritz order agreement', minimum >= .9085 and error < 1e-9
          and np.all(minima >= [5.7493, .001809, .16327, 4.04]))


if __name__ == '__main__':
    print('EXACT: symbolic identities and rational inequalities')
    bridges()
    accessory()
    heun()
    starobinsky()
    current()
    geometry()
    print('NUMERICAL: finite samples only, not certified spectral bounds')
    numerical()
