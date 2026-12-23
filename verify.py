"""Reproduce the two spherical mode families. Python 3, standard library only."""
import math

PI = math.pi
PRESSURE = 0.060  # nm
GRADIENT = 0.030  # nm
ENERGY = 2.0  # hbar omega_0 in eV
STEPS = 40000
errors = {}


def check(label, actual, expected, scale=None):
    if scale is None:
        scale = abs(expected)
    err = abs(actual - expected) / scale
    if not err < 1e-8:
        raise ArithmeticError((label, actual, expected, err))
    errors[label] = max(errors.get(label, 0), err)


def coefficients(a, lam, eta, q):
    length = math.sqrt(lam**2 + 2 * eta**2 * q)
    F = a**3 * q**2 + 3 * (
        a**2 * q * length + a * length**2 + eta**2 * length
    )
    dF = 2 * a**3 * q + 3 * (
        a**2 * (length + q * eta**2 / length)
        + 2 * a * eta**2 + eta**4 / length
    )
    return F, dF


def homogeneous_root(a, lam, eta):
    def residual(q):
        return 2 * coefficients(a, lam, eta, q)[0] / a**3 + q**2 - 1
    lo, hi = 0.0, 1.0
    if residual(lo) >= 0:
        return None
    for _ in range(60):
        q = (lo + hi) / 2
        if residual(q) < 0:
            lo = q
        else:
            hi = q
    check("homogeneous root", residual(q), 0.0, 1.0)
    return q


def verify_mode(a, lam, eta, q):
    # q = 1 denotes the engineered profile. The homogeneous root has 0 < q < 1.
    engineered = q == 1
    sigma = 1 - q**2
    F, dF = coefficients(a, lam, eta, q)
    B = F / q**2
    volume = 4 * PI * (F + sigma * dF / (2 * q))
    alpha = (math.sqrt(lam**2 + 2 * q * eta**2)
             + math.sqrt(lam**2 - 2 * q * eta**2)) / (2 * q)
    delta = eta**2 / (alpha * q)
    C = 3 * (a + alpha) * (a + delta) / (alpha - delta)

    def basis(r, length):
        # Radial factor in H, its derivative and its remaining dipole moment.
        if length == 0:
            return 0.0, 0.0, 0.0
        e = math.exp(-(r-a) / length) / (a + length)
        H = e * (r + length) / r**2
        dH = -e / (r * length) - 2 * H / r
        tail = e * length * (r**2 + 3*r*length + 3*length**2)
        return H, dH, tail

    def radial(r):
        A, Ap, At = basis(r, alpha)
        D, Dp, Dt = basis(r, delta)
        R = B / r**2 - C * (alpha**2 * A - delta**2 * D)
        Rp = -2 * B / r**3 - C * (alpha**2 * Ap - delta**2 * Dp)
        S, Sp = C * (A - D), C * (Ap - Dp)
        f = 1.5 - C * (At - Dt) / (2 * B)
        return R, Rp, S, Sp, f

    R, Rp, S, _, f = radial(a)
    check("potential continuity", R, a)
    check("field continuity", Rp, 1.0)
    if eta > 0:
        check("zero charge trace", S, 0.0, 1 / a)
    if engineered:
        check("wall profile", f, 0.0, 1.0)
    else:
        check("zero normal current", sigma * Rp - 2 * F / a**3, 0.0, 1.0)

    # Integrate the actual fields and charge. Only the harmonic dipole tail
    # remains appreciable beyond 48 slow screening lengths.
    end = a + 48 * alpha
    step = (end - a) / STEPS
    sums = [0.0] * 4
    for i in range(STEPS + 1):
        r = a + i * step
        R, Rp, S, Sp, f = radial(r)
        potential = (r**2 * Rp**2 + 2 * R**2 + lam**2 * r**2 * S**2
                     + eta**4 * (r**2 * Sp**2 + 2 * S**2))
        if engineered:
            if f < -1e-12 or f > 1.5 + 1e-12:
                raise ArithmeticError(("profile", r, f))
            kinetic = 6 * B**2 * f / r**4
        else:
            h, hp = sigma * R + F / r**2, sigma * Rp - 2 * F / r**3
            kinetic = (r**2 * hp**2 + 2 * h**2) / sigma
        w = 1 if i in (0, STEPS) else 2 if i % 2 == 0 else 4
        for k, term in enumerate((S, r**3 * S, potential, kinetic)):
            sums[k] += w * term
    source, moment, k_integral, m_integral = [x * step / 3 for x in sums]
    tail = 2 * B**2 / end**3
    k_integral += a**3 + tail
    m_integral += (1.5 if engineered else 1 / sigma) * tail
    check("central slope from charge", source / 3, 1.0)
    check("dipole from charge", moment / 3, B)
    check("potential energy", 4 * PI * k_integral / 3, volume)
    check("kinetic energy", 4 * PI * m_integral / 3, volume)
    return volume


def main():
    lam, eta = PRESSURE, GRADIENT
    print("All lengths in nm, volumes in nm^3 and energies in eV")
    print(f"lambda = {lam}, eta = {eta}, hbar omega_0 = {ENERGY}")
    print(f"Engineered hbar Omega(infinity) = {ENERGY * math.sqrt(1.5):.8f}")
    print(f"Gradient floor = {12 * PI * eta**2 * math.sqrt(lam**2 + 2*eta**2):.10f}")
    print("a      V4         V_local    V_pressure V_star     "
          "q          hbarOmega  V_hom      I_hom/I_star")
    count = 0
    for a in (0.15, 0.20, 0.25, 0.30, 0.40):
        local = 4 * PI * a**3
        pressure = verify_mode(a, lam, 0.0, 1.0)
        star = verify_mode(a, lam, eta, 1.0)
        count += 2
        row = f"{a:.2f}   {local/3:.8f} {local:.8f} {pressure:.8f} {star:.8f}"
        q = homogeneous_root(a, lam, eta)
        if q is None:
            print(row, "no sub-bulk root")
        else:
            hom = verify_mode(a, lam, eta, q)
            count += 1
            if hom < star:
                raise ArithmeticError("lower bound")
            print(row, f"{q:.8f} {ENERGY/math.sqrt(1-q*q):.8f} "
                  f"{hom:.8f} {(star/hom)**2:.8f}")
    print(f"Passed checks for {count} modes, {STEPS} Simpson panels per mode")
    print("Maximum errors (relative for nonzero targets, scaled for zeros)")
    for label, err in sorted(errors.items()):
        print(f"{label:28} {err:.3e}")


if __name__ == "__main__":
    main()
