#!/usr/bin/env python3
"""Small exact checks for main.tex. No PDE, compactness, or priority checks."""
from fractions import Fraction as Q
from itertools import product, combinations, permutations


def check(value, name):
    if not value:
        raise AssertionError(name)


def bubble():
    # Radii are squared. With mass divided by pi, the density in s=|x|^2
    # is 8*a/(a+s)^2, where a is lambda^2. Test its integral and Liouville.
    for p, q in product(range(1, 17), repeat=2):
        a = Q(p, q)
        for s in (Q(0), a/2, a, 3*a, Q(7, 11)):
            density = 8*a/(a+s)**2
            derivative = 8/(a+s) - 8*s/(a+s)**2
            check(derivative == density, "radial distribution derivative")
            check(-4*(-2/(a+s)+2*s/(a+s)**2) == density, "Liouville equation")
            check(8*s/(a+s) + 8*a/(a+s) == 8, "mass and tail")
    check(8*Q(1, 2) > 8*Q(1, 4), "selection disk margin")


def energy():
    # Algebra in a scalar spectral component of (5) and (7).
    for f, c, k in product(range(-4, 5), range(-3, 4), range(1, 7)):
        a = Q(k, 3)  # eigenvalue of -Delta
        g = f-a*c
        check((f*f-g*g)/(2*a) == f*c-a*c*c/2, "field square completion")
        check(f*f-g*g == 2*f*a*c-(a*c)**2, "scale derivative")
    m = 8
    check(2*m == Q(m*m, 4), "one core cancellation")
    check(Q((2*m)**2, 4)-4*m == 32, "two core scale coefficient")
    check(Q((2*m)**2, 4)-2*(3*m) == 2*m, "escaped mass Fisher allowance")
    check(Q(3*m, 2) == 12, "selection threshold")


def matching():
    # Rows and columns index point sets at two times.
    good = 0
    for e in product((0, 1), repeat=4):
        a, b, c, d = e
        if all((a+b, c+d, a+c, b+d)):
            check((a and d) or (b and c), "two-point matching")
            good += 1
    check(good == 7, "number of bipartite graphs")
    # A 3-by-3 graph with no isolated vertices can fail Hall's condition.
    # This only tests a proposed extension of the graph inference.
    rows = ((1, 0, 0), (1, 0, 0), (0, 1, 1))
    check(all(map(any, rows)) and all(map(any, zip(*rows))), "nonisolation")
    check(sum(any(col) for col in zip(*rows[:2])) == 1, "Hall witness")


def scales():
    # Sum_i,j 2^(-|i-j|) = 3N-4+2^(2-N) for N >= 1.
    for n in list(range(1, 41)) + [64, 128, 257, 1024]:
        pairs = n + 2*sum(Q(n-k, 2**k) for k in range(1, n))
        check(pairs == 3*n-4+Q(4, 2**n), "dyadic cross terms")
        check(pairs/(n*n) <= Q(3, n), "averaged spatial Laplacian bound")
    for n in range(1, 50):
        # All columns of the scale-selection matrix have l1 norm <= 3.
        def weight(j):
            return sum(Q(1, 2**abs(k-j)) for k in range(n, 2*n+1))
        check(max(weight(j) for j in range(3*n+1)) <= 3, "scale selection")


def deficit():
    # Check the exact double/triple geometric distinction in sections 4,12.
    for k in range(2, 46):
        r = Q(1, 2**k)
        check(Q(4, 1)/r + Q(4, 1)/(2*r) == Q(6, 1)/r, "outer force")
        check(Q(4, 1)/r + Q(4, 1)/(-r) == 0, "middle cancellation")
        for K in (1, 2, 7, 16):
            missing = 1-(K*r)**2/((K*r)**2+r**12)
            check(missing == r**10/(K*K+r**10), "middle tail")


def moving_test():
    # Radial formula in 2D with pole drift -alpha*x/|x|^2.
    p = 4
    alpha = 8
    check(p*(p-alpha) == -16, "quartic coefficient")
    # Bounds for the implicit radial coordinate. Error budget 1/100 per
    # dimensionless derivative in (29) and for the vector in (28).
    eps = Q(1, 100)
    grad_hi = 1/(1-eps)
    grad_lo = 1/(1+eps)
    lap_hi = (2+2*eps*grad_hi+(eps**2-1+eps)*grad_lo**2)/(1-eps)
    # |Z-X|<=eps*rho, so e dot (y-X)/|y-X| >= (1-eps)/(1+eps).
    drift_hi = (-alpha*(1-eps)/(1+eps)+eps)*grad_lo/(1+eps)
    coeff_hi = 4*(eps*grad_hi + lap_hi + drift_hi)+12*grad_hi**2
    check(coeff_hi < -12, "implicit coordinate drift margin")
    for k in range(513):
        z = Q(k, 512)  # rho^2/R^2
        check(-12+2*z < 0, "inward test with shrinking support")
    for L in (2, 4, 16, 64, 256, 1024):
        for b2 in (Q(1, 3), Q(9, 7), Q(1, 2**200)):
            # Exact integral bounds split at h = L b(s)^2.
            split = L*b2
            near = split*b2/(L**2*b2/4)**2
            far = b2/split
            check(near == Q(16, L**3), "near endpoint integration")
            check(far == Q(1, L), "far endpoint integration")
            check(near+far <= Q(5, L), "end-time average")


def bump():
    # For psi=exp(-1/d), d=1-|x|^2, complete the square in the drift.
    # After absorbing B*|grad| by half the leading positive term and
    # B^2/2, the residual times d^4 is 2-10*d+4*d^2.
    for j in range(1, 1025):
        d = Q(j, 1024)
        check(2*(1-d)-8*(1-d)*d-4*d*d == 2-10*d+4*d*d, "bump expansion")
        check(2-10*d+4*d*d >= -12*8**4*d**4, "bump lower bound sample")


def negative_power():
    # Expand the A,B terms of (31) before imposing the cancellation.
    for n, d, j in product(range(1, 9), range(1, 9), range(1, 5)):
        tau = Q(n, d)
        k = Q(j, 5)/tau
        a = tau*(1+k)/(1+tau)
        check(1+k-a-a/tau == 0, "mixed coefficient")
        check(a/tau-k == (1-tau*k)/(1+tau) > 0, "signal square")
        for x, y in ((1, 0), (0, 1), (1, 1), (-3, 8)):
            raw = k*(-(k+1)*x-a*y)*(x-y)+a/tau*(-k*x-a*y)*y
            check(raw == -k*(k+1)*x*x-a*(a/tau-k)*y*y < 0,
                  "negative-power square completion")


def signal_criterion():
    # Formula (36) in one spatial spectral component, with q(t)=t^2.
    for k, tau, n in product(range(1, 6), (Q(1, 3), Q(3), Q(8, 11)), range(2, 23)):
        s, t = Q(1, n+1), Q(2, n)
        c = lambda x: 1 + x**3/3
        u = lambda x: tau*x*x+k*c(x)
        check(u(t)-u(s) == tau*(t*t-s*s)+k*(t**3-s**3)/3,
              "integrated signal identity")


def triple_selector():
    # Squared cutoffs, using a piecewise-linear transition to sample support
    # logic and symmetry only, not the analytic derivative estimates.
    def sq(a):
        return sum(x*x for x in a)

    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def cut(x, lower, upper):
        return min(1, max(0, (upper-x)/(upper-lower)))

    def selector(points, inspect=False):
        g = [sum(t)/3 for t in zip(*points)]
        out = g[:]
        active = 0
        for k in range(3):
            z, a, b = points[k], points[(k+1) % 3], points[(k+2) % 3]
            p = tuple((x+y)/2 for x, y in zip(a, b))
            edge, f, h = sq(sub(a, b)), sq(sub(a, z)), sq(sub(b, z))
            u = cut(edge/f, Q(1, 100), Q(1, 25))*cut(edge/h, Q(1, 100), Q(1, 25))
            v = cut(sq(sub(z, p))/edge, Q(1, 100), Q(1, 25))
            active += (u > 0) + (v > 0)
            if inspect:
                force = tuple(x/f+y/h for x, y in zip(sub(a, z), sub(b, z)))
                check(sq(force)*f*h == 4*sq(sub(z, p)), "exact force identity")
                check(sq(force) or v == 1, "zero force site omitted")
            for j in range(2):
                out[j] += (u+v)*(p[j]-g[j])
        check(active <= 1, "selector regions")
        return out

    cloud = [(Q(x), Q(y)) for x, y in ((0, 0), (1, 0), (-1, 0), (2, 1),
                                         (8, 0), (20, 0), (9, 1), (-12, 3))]
    for points in combinations(cloud, 3):
        base = selector(points, True)
        for order in permutations(points):
            check(base == selector(order), "permutation symmetry")
        shifted = [(3*x-2, 3*y+7) for x, y in points]
        check(selector(shifted) == [3*base[0]-2, 3*base[1]+7], "similarity")
    check(selector(tuple(cloud[:3])) == [0, 0], "middle omitted")
    check(selector((cloud[0], cloud[1], cloud[5])) == [Q(1, 2), 0], "remote omitted")


def exterior_clock():
    # (42) with ell=sqrt(h), h=c*w^4/S^2. Check the annulus test cost,
    # the factor from commuting the heat multiplier and near-max subdivision.
    for i, s, q in product(range(1, 10), (1, 5, 13), (2, 8, 16)):
        w = Q(1, 2**i)
        ell = w*w/(q*s)
        A = w/ell
        check(s*ell/w**2 == Q(1, q), "annulus cutoff cost")
        check(1/(A*A*ell) <= 1, "squared commutator factor")
        mass = 5
        length_bound = (4*mass*w*w/s)**2
        check(length_bound/ell**2 == (4*mass*q)**2, "subdivision count")


def fixed_cubic():
    # Section 16. Flatten at l before taking the endpoint radius to zero.
    for k in range(1, 257):
        for ratio in (Q(0), Q(1, 2), Q(1)):
            coeff = 3*(3-4*k+Q(1, 10)) + Q(3, 2)*ratio**2
            check(coeff <= -Q(6, 5), "fixed-center cubic sign")
    for n in range(1, 20):
        e = Q(1, 2**n)
        check(e**5/e**3 == e**2 and e/e**3 > 1, "order of inner limits")


def scale_margins():
    # Infinite-moment model. These finite sums do not test the Gaussian PDE.
    for n in range(2, 60):
        a = [Q(1, 2**j) for j in range(1, n+1)]
        check(sum(a) == 1-Q(1, 2**n), "finite total mass")
        check(sum(x*4**j for j, x in enumerate(a, 1)) == 2**(n+1)-2,
              "unbounded coordinate cost")
    # With mass measured in units m, the radial coefficient is four times mass.
    for k, n in product((2, 3, 4, 17, 128), range(1, 16)):
        excess = Q(1, 2**n)
        possible = k+excess/2
        check(possible < k+excess and 4*possible-4*k > excess,
              "fixed excess is no arbitrarily accurate field estimate")
        tol = Q(1, 2**n)
        delta = tol/16
        check(4*(k+2*delta)-4*k < tol, "tolerance precedes excess")
    check(2+2*Q(3, 4) > 3, "escaping pair budget")


def exceptional_set():
    # Finite 5-cover models for the two projected lengths in (35).
    # Test actual disjoint subsets of disks, not a continuum covering lemma.
    for N in (1, 4, 17, 128):
        disks = [(Q(j, 7), Q((j*j) % 17, 19), Q(1+(j % 5), 20))
                 for j in range(45)]
        atoms = [(x, y, (N+1)*r) for x, y, r in disks]
        total = sum(a[2] for a in atoms)

        def dsq(a, b):
            return (a[0]-b[0])**2+(a[1]-b[1])**2

        selected = []
        for d in sorted(disks, key=lambda t: -t[2]):
            if all(dsq(s, d) >= (s[2]+d[2])**2 for s in selected):
                selected.append(d)
        mass_used = Q(0)
        for d in selected:
            local = sum(a[2] for a in atoms if dsq(a, d) < d[2]**2)
            check(local > N*d[2], "high linear density model")
            mass_used += local
        check(mass_used <= total, "disjoint mass budget")
        for d in disks:
            check(any(dsq(s, d) <= (5*s[2]-d[2])**2 and 5*s[2]>=d[2]
                      for s in selected), "enlargement covers")
        check(10*sum(d[2] for d in selected) < 10*total/N, "projected length")

    for t, b2, shift in product((Q(0), Q(11)), (Q(5, 9), Q(1, 2**400)),
                                 (Q(0), Q(1, 2), Q(1, 2**100))):
        check((t+b2*shift)-b2*(1+shift) == t-b2, "same predecessor time")


def local_clock():
    for a, delta, w, S in product((Q(1, 5), Q(1, 2**34)), (Q(1, 4), Q(1)),
                                   (Q(1), Q(1, 23), Q(1, 2**100)), (1, 19, 10**9)):
        b = a*w/100
        check((2-w+w/4)*delta+2*b <= (2-w+w/2)*delta,
              "collar fits inside wider gradient neighborhood")
        root_h = a*w*w/(10000*S)
        check(S*root_h/(w*b) == Q(1, 100), "weighted exit cost")
        check(2*b<a and root_h<=b/100, "radius margins")


def branch_counts():
    # Ordered compositions of each k through 16. Independent large-k bounds.
    def compositions(k):
        if k == 0:
            yield ()
        for first in range(1, k+1):
            for rest in compositions(k-first):
                yield (first,)+rest

    counts = {}
    for k in range(1, 17):
        p = Q(2*k-1, 2)
        n = 0
        for parts in compositions(k):
            if max(parts) > p:
                check(parts == (k,), "only unsplit root can exceed cap")
                continue
            check(len(parts) >= 2, "branching")
            check(sum(parts)-min(parts)<p, "enclosing disk misses no site")
            check(all(j < k for j in parts), "strict arity descent")
            n += 1
        check(n == 2**(k-1)-1, "all ordered nonsingleton compositions")
        counts[k] = n
    check(counts[3]==3 and counts[4]==7, "triples and two simultaneous pairs")
    for k in list(range(2, 350))+[10**4, 10**30]:
        p = k-Q(1, 2)
        check(2*p>=k+1 and 2*k>k+1 and p+k>k+1, "disjoint disk margins")
        check(k-1 < p < k-Q(1, 4) < k, "short-time integer window")
        check(4*(4-4*k)<=-16, "quartic for every sampled k")
        for excess in (Q(1, 3), 1-Q(1, 10**12)):
            alpha = k+excess
            check(2*p>alpha and alpha-k<1, "strict fractional remainder")
            check(p+k+excess/2 > alpha, "excess disk meets distinguished disk")


def enclosing_center():
    grid = [(Q(i, 3), Q(j, 4)) for i, j in product(range(-2, 3), repeat=2)]
    def d2(a, b):
        return sum((x-y)**2 for x, y in zip(a, b))
    for a, b in combinations(grid, 2):
        mid = tuple((x+y)/2 for x, y in zip(a, b))
        for z in grid[::3]:
            sq = (d2(a, z)+d2(b, z))/2-d2(a, b)/4
            check(sq == d2(mid,z), "midpoint identity")
            if max(d2(a,z),d2(b,z))<=1:
                check(sq<1, "strict enclosing improvement")


def height_gap():
    # A unit disk with a centered profile, height cap A in r units.
    for j in range(1, 301):
        ratio = Q(j, 47)
        A = 8/ratio**2
        fraction = 1/(1+ratio**2)
        check(fraction == A/(8+A) < 1, "bounded height excludes one quantum")
        p = Q(j, j+1)
        L = j+1
        check(Q(L*L, 1+L*L)>p, "every smaller threshold fails on a bubble")
    for k, L in product((3, 4, 12, 100), (1, 4, 16, 1024)):
        check(Q(k*L**2, 1+L**2)<k, "finite disk can miss exact total")
        check(Q(1, 2*L**2)>0, "fixed-width time window survives change of units")
    # Auxiliary growth and cutoff exponents for moving copies of a profile.
    for R in (2, 8, 128, 2**60):
        check(Q(R**3, R) == R**2, "annular dilation growth")
        check(Q((R+R*R)**2, R**6) <= Q(4, R**2), "translation cutoff decay")


def heat_square():
    # The two normalizations in A.4, in units of pi, and the layer tent.
    for n in range(1, 45):
        rings = [Q(((j+1)**2+3)%13, 31*n) for j in range(n)]
        tent = [min(j, n-j) for j in range(n+1)]
        values = [Q(-1, 7)]
        for q in rings:
            values.append(values[-1]+q)
        lhs = sum(tent[j]*rings[j] for j in range(n))
        rhs = sum((tent[j-1]-tent[j])*values[j] for j in range(1,n+1))
        check(lhs==rhs and lhs<=sum(map(abs,values)), "discrete tent bound")
    for g, v, q in product(range(-2,3), repeat=3):
        # q stands for the field component.
        grad = g
        if v<=0:
            continue
        left = Q(grad*grad, v)
        expanded = Q((grad-v*q)**2,v)+2*grad*q-v*q*q
        check(left == expanded, "flux-square expansion before integration by parts")


def logarithmic_cost():
    # Formula (48) in units of m. The liminf and signal cancellation
    # require the argument in the text, not the polynomial identity.
    for mcount in range(1, 1025):
        v = 8*mcount  # in units of pi
        coeff = (Q(v*v, 4)-2*v)/8
        check(coeff == 2*mcount*(mcount-1), "one-site cost")
        check((coeff == 0) == (mcount == 1), "zero iff simple")
    for sites in product(range(1, 6), repeat=4):
        baseline = sum(2*n*(n-1) for n in sites)
        total = sum(sites)
        interactions = sum(a*b for a,b in combinations(sites, 2))
        check(2*total*(total-1)-baseline == 4*interactions, "merged cost")
    # In one scalar heat mode represent e^(-r^2 l/2) by a rational z.
    for z, H in product((Q(1, 2), Q(3, 4), Q(17, 19)), (1, 2, 9, 36)):
        forced = sum(z**(2*h+3)-z**(2*h+1) for h in range(H))
        check(z+forced == z**(2*H+1), "smoothed density cancels young history")
    # Additional check of the pair representation for a discrete kernel.
    sites = ((-1,Q(1, 5)), (1,Q(3)), (3,Q(7, 4)))
    G = {-2:Q(1), -1:Q(-3), 0:Q(1), 1:Q(1)}
    def conv(x):
        return sum(m*G.get(x-y,0) for y,m in sites)
    def corr(d):
        return sum(g*G.get(x+d,0) for x,g in G.items())
    lhs = sum(conv(x)**2 for x in range(-9,10))
    rhs = sum(a*b*corr(x-y) for (x,a),(y,b) in product(sites, repeat=2))
    check(lhs == rhs, "ordered pair representation of the squared norm")


def forward_radius():
    # The comparison constant in (44) need not be uniform in H.
    for H in (2, 7, 33, 100):
        for lower in (Q(1, 2), Q(1, 3*H**2), Q(1, 2**(H+10))):
            L = H/lower
            for b2 in (Q(3, 17), Q(1, 2**200), Q(12)):
                split = H*b2
                near = split*b2/(L**2*lower**2*b2)**2
                far = b2/split
                check(near == H/(L*lower)**4, "forward comparison cost")
                check(near+far <= Q(2, H), "separate H and L")
    # Infimum of squared radii plus time distance on finite grids.
    for n in (5, 13, 27):
        times = [Q(i*i, n*n) for i in range(n)]
        b2 = [Q(1+(i*7) % 8, n*n) for i in range(n)]
        g = [min(b+abs(t-u) for b, u in zip(b2, times)) for t in times]
        check(all(b/8 <= h <= b for b, h in zip(b2, g)), "radius envelope")
        for i, j in combinations(range(n), 2):
            check(abs(g[i]-g[j]) <= abs(times[i]-times[j]), "Lipschitz infimum")


def annulus_bound():
    # Shrink the disk at larger height until it qualifies at smaller height.
    for A in (Q(1, 10**6), Q(4), Q(10**8)):
        for ratio in (Q(1, 100), Q(2, 3), Q(999, 1000)):
            B = A*ratio
            cost = A*(1-ratio)
            change = 8*A/(8+A)-8*B/(8+B)  # disk mass in units of pi
            check(0 < change <= cost == A-B, "height Lipschitz bound")
    # The centered profile test alone does not cover centers outside the disk.
    for a, b in product((Q(1, 1000), Q(1, 7), Q(1), Q(23), Q(10**5)),
                        (Q(0), Q(1, 53), Q(1), Q(99))):
        # a = squared width, b = squared distance of center to the disk.
        w = a+b
        mass = (b+1)/(w+1)-b/w
        check(mass == a/(w*(w+1)), "annular mass in quanta")
        for multiple in (1, 3, 10**6):
            A = multiple*8*a/w**2
            bound = min(1, A*w/8)/(1+w)
            check(mass <= bound <= A/(8+A), "height envelope")
            check((mass == A/(8+A)) == (b == 0 and multiple == 1),
                  "centered saturation in annulus comparison")


def layer_counts():
    # Finite mass accounting at a pure split or a diffuse slice.
    for k in range(2, 70):
        p = k-Q(1, 2)
        check([j for j in range(k+2) if p <= j < k+1] == [k],
              "visible integer window")
        if k >= 3:
            for simple_atoms in range(k):
                diffuse = k-simple_atoms
                check(diffuse >= 1 and 1+simple_atoms <= k, "mixed slice count")
                check(diffuse+simple_atoms == k, "mixed slice budget")
        for a in range(1, k):
            check(max(a, k-a) < k and a+(k-a) == k, "pure descent")


def main():
    tests = (bubble, energy, matching, scales, deficit, moving_test, bump,
             negative_power, signal_criterion, triple_selector, exterior_clock,
             fixed_cubic, scale_margins, exceptional_set, local_clock, branch_counts,
             enclosing_center, height_gap, heat_square, logarithmic_cost,
             forward_radius, annulus_bound, layer_counts)
    for test in tests:
        test()
        print("PASS", test.__name__)
    print(f"All {len(tests)} finite arithmetic groups passed. Analytic PDE claims are outside these checks.")


if __name__ == "__main__":
    main()
