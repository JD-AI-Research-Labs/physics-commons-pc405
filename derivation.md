# A screened dipole bound and its realization by a normal mode

## 1. Energy and scope

Take the emitter at the origin with transition dipole along $z$. The open ball of radius $a>0$ is vacuum. Work in a lossless quasistatic model with no background polarization. For real mode amplitudes write $p=P/\epsilon_0$, $s=\rho/\epsilon_0=-\nabla\cdot p$, $-\Delta\phi=s$ and $E=-\nabla\phi$. The Coulomb solution decays at infinity. Use two quadratic forms

$$
K(s)=\int_{\mathbb R^3} \left(|\nabla\phi|^2+\lambda^2 s^2+
\eta^4 |\nabla s|^2\right)d^3x,\qquad
M(p)=\int_{\rm metal} \frac{|p|^2}{\Omega(x)^2}\,d^3x .
$$

The energy at time $t$ is $\epsilon_0[K(s(t))+M(\dot p(t))]/2$. The pressure length $\lambda>0$ and gradient length $\eta\ge0$ are fixed. The local plasma frequency $\Omega>0$ in the metal can vary independently of the two stiffness coefficients. In uniform bulk the longitudinal dispersion is $\omega^2=\Omega^2(1+\lambda^2 k^2+\eta^4 k^4)$. This constitutive law is a model assumption. In particular it need not hold up to arbitrarily large wave number in a real metal.

Extend $p,s$ by zero in vacuum. Require finite forms, no surface delta charge, and, for $\eta>0$, a square integrable weak gradient of the extended charge. This imposes zero charge trace at a hard wall in the gradient model. The pressure-only case allows a jump in $s$. All volume integrals without a specified domain run over space. The static inequalities hold first on smooth test charges compactly supported outside the ball and then in their energy closure. The displayed exponentially localized charges belong to it by cutting off at infinity and smoothing at the wall. A normal mode satisfies

$$
K(s,t)=\omega_0^2 M(p,v),\qquad t=-\nabla\cdot v
$$

for every admissible test polarization $v$, where the two-argument notation means the bilinear form. We use square integrable polarizations with zero normal flux at the metal boundary and the above charge and mass requirements. The examples below use the entire exterior as metal.

Put $J(s)=\partial_z\phi(0)=-E_z(0)$. For a bright mode with peak amplitude $p$, its full energy at maximum displacement is $U=\epsilon_0 K(s)/2$. The projected volume is

$$
V=\frac{2U}{\epsilon_0 |E_z(0)|^2}=\frac{K(s)}{|J(s)|^2}.
$$

Indeed the coordinate multiplying $p$ has mass $\epsilon_0 M(p)$ and spring constant $\epsilon_0 K(s)$. Quantizing this oscillator gives $|\langle 0|E_z(0)|1\rangle|^2=\hbar\omega_0/(2\epsilon_0 V)$. The kinetic and potential energy maxima occur a quarter period apart. Adding both maxima would double count.

## 2. Sharp static inequality

Define the lengths and dipole coefficient

$$
L=\sqrt{\lambda^2+2\eta^2},\qquad
B=a^3+3L(a^2+aL+\eta^2).
$$

For every admissible charge the following identity holds with a single reference charge $s_*$,

$$
K(s)=4\pi B\,J(s)^2+K\big(s-J(s)s_*\big).
$$

Thus every mode in this class has $V\ge V_*=4\pi B$, for any metal geometry outside the vacuum ball. Further restrictions on the allowed charges can only increase the infimum.

To prove it set $\alpha+\delta=L$, $\alpha\delta=\eta^2$, so $\alpha^2+\delta^2=\lambda^2$. Initially take $\lambda^2>2\eta^2>0$ and $\alpha>\delta$. In spherical coordinates about the emitter, put

$$
D=\frac{\cos\theta}{r^2},\quad
g_b(r)=\frac{b+r}{b+a}e^{-(r-a)/b},\quad
H_b=g_b D,\quad
C=\frac{3(a+\alpha)(a+\delta)}{\alpha-\delta}.
$$

Take $\phi_*=z$ and $s_*=0$ inside. Outside use

$$
\phi_*=BD-C(\alpha^2 H_\alpha-\delta^2 H_\delta),\qquad
s_*=C(H_\alpha-H_\delta).
$$

Direct differentiation gives $\Delta H_b=H_b/b^2$. The coefficient multiplying $D$ in $\phi_*$ equals $a^3$ at $r=a$ and has derivative $3a^2$ there, using $g_b'(a)=-a/[b(a+b)]$. Hence the potential and its first derivatives match without a surface charge, $J(s_*)=1$, and $s_*(a)=0$. In the exterior the two screened terms cancel from the variational derivative,

$$
h_*=\phi_*+\lambda^2 s_*-\eta^4\Delta s_*=BD .
$$

Coulomb reciprocity, integration by parts and the derivative of the Coulomb kernel give

$$
K(s_*,s)=\int_{r>a}h_*s\,d^3x
=B\int_{r>a}D s\,d^3x=4\pi B J(s).
$$

There is no gradient boundary term because the test charge has zero trace. Taking $s=s_*$ and expanding the square proves the identity.

When $\eta=0$ set $\alpha=\lambda$, $\delta=0$, omit $H_\delta$ everywhere and drop the gradient term. The wall jump in $s_*$ is allowed. At equal nonzero roots the differences divided by $\alpha-\delta$ are derivatives with respect to the screening length. For $\lambda^2<2\eta^2$ the lengths are complex conjugates with positive real parts, the displayed fields are real and decay exponentially, and the same algebra proves the inequality. The resonant construction in Section 3 uses real distinct lengths or the pressure-only case.

### Consequences

* With pressure alone $V_*=4\pi[a^3+3\lambda a(a+\lambda)]$ tends to zero linearly as $a\downarrow0$. At fixed $a$, sending $\lambda$ to zero in this formula gives the local reference $4\pi a^3$. Its electrostatic field energy is obtained by matching $z$ inside to $a^3D$ outside with a surface charge.
* A positive gradient stiffness gives $V\ge12\pi\eta^2\sqrt{\lambda^2+2\eta^2}$ uniformly in $a$. The effect depends on the assumed short wavelength energy and on the wall condition.
* For any family of modes orthonormal in $K$ within one system, Bessel's inequality applied to $s_*$ gives $\sum_j 1/V_j\le1/V_*$. Distinct positive eigenfrequencies imply this orthogonality after normalization by symmetry of both forms. Degenerate modes can be orthonormalized. This bound needs no completeness assumption and concerns discrete modes.

## 3. Exact saturation at a specified frequency

A charge minimizing static energy need not oscillate as a single mode. We construct an oscillator strength for which it does. Write $s_*=S(r)\cos\theta$. Suppose $\lambda^2>2\eta^2$, allowing $\eta=0$. Then $S>0$ outside the ball. For positive screening length $b$,

$$
\partial_b\log g_b=(r-a)\left(\frac1{b^2}-\frac1{(b+r)(b+a)}\right)>0
$$

for $r>a$. The pressure-only formula gives positivity directly. The far dipole of $\phi_*$ implies $\int_a^\infty t^3S(t)\,dt=3B$ by the Coulomb multipole expansion. For any prescribed $\omega_0>0$ choose the following fixed material profile and trial polarization outside the ball,

$$
f(r)=\frac1{2B}\int_a^r t^3 S(t)\,dt,\qquad
\Omega(r)^2=\omega_0^2 f(r),\qquad
p_*=f(r)\nabla h_*.
$$

Here $f(a)=0$ and $f(\infty)=3/2$. Set $p_*=0$ inside. The normal polarization at the wall vanishes and $M(p_*)$ is finite, since its integrand is $f|\nabla h_*|^2/\omega_0^2$. Using $\Delta D=0$ in the exterior gives

$$
-\nabla\cdot p_*=-f'(r)\,\partial_r h_*
=2B f'(r)D/r=s_* .
$$

For every test polarization,

$$
K(s_*,t)=\int_{r>a}h_*t\,d^3x
=\int_{r>a}\nabla h_*\cdot v\,d^3x=\omega_0^2M(p_*,v).
$$

This proves the eigenmode claim. More explicitly, driving the weak equation $(K-\zeta^2 M)$ with the functional $J(t)$ gives the polarization $p_*/[4\pi B(1-\zeta^2/\omega_0^2)]$ for $\operatorname{Im}\zeta>0$. Substitution proves the formula. Uniqueness follows by testing the homogeneous equation against the complex conjugate of its solution, since the ratio of the two nonnegative forms cannot equal $\zeta^2$. The central response has a pole at the chosen frequency. No assumption of radiative access or a finite radiative quality factor is made.

This establishes sharpness over a broad continuum class with engineered radial oscillator strength. The profile goes to zero at the wall and the exterior extends to infinity. In particular the pressure-only sequence at fixed frequency changes the profile as $a$ decreases. A fixed metal with a specified equilibrium density and surface response has fewer degrees of freedom.

## 4. A homogeneous cavity for comparison

Keep the same ball, pressure and gradient coefficients, but now take constant $\Omega$ outside. Seek a sub-bulk dipole mode with $\sigma=\omega_0^2/\Omega^2=1-q^2$, $0<q<1$. Minimize the auxiliary form $K_q$ obtained by multiplying only the Coulomb term of $K$ by $q^2$, at $J=1$. Section 2 applies with $\lambda$ replaced by $\lambda/q$ and $\eta$ by $\eta/\sqrt q$, and an overall factor $q^2$. Denote the resulting fields by $\phi_q,s_q$ and write

$$
\begin{aligned}
l_q&=\sqrt{\lambda^2+2q\eta^2},\\
K_q(s_q)&=4\pi F(q),\\
F(q)&=a^3q^2+3\big[a^2q l_q+a l_q^2+\eta^2 l_q\big].
\end{aligned}
$$

The far coefficient of $\phi_q$ is $F(q)/q^2$. The derivative of the **original** form in the exterior is $h_q=\sigma\phi_q+F(q)D$. Thus $p_q=\nabla h_q/\sigma$ yields $-\nabla\cdot p_q=s_q$ there. Its normal component at the wall vanishes precisely when

$$
1-q^2=2 F(q)/a^3 .
$$

With this condition, integration by parts proves the eigenmode equation as in Section 3. Conversely for a bright dipolar mode the eigenmode equation forces $h_q-\sigma\phi_q$ to be harmonic in the exterior. The decaying dipole is proportional to $D$, which by the same reciprocity argument fixes the unit-slope charge to the unique $K_q$ minimizer. Thus the wall equation is necessary for this branch. Its left side decreases and its right side strictly increases. There is exactly one root in $(0,1)$ if

$$
6\left(\frac{\lambda^2}{a^2}+\frac{\lambda\eta^2}{a^3}\right)<1,
$$

and none otherwise. This statement concerns the sub-bulk bright dipole only.

Differentiating $K_q(s_q)$ along the unit-slope minimizers gives $4\pi F'(q)=2q\int|\nabla\phi_q|^2\,d^3x$. The term containing $d s_q/dq$ vanishes by stationarity at fixed $J$. Restoring the physical Coulomb coefficient gives

$$
V_{\rm hom}=4\pi \left[F(q)+(1-q^2)\frac{F'(q)}{2q}\right].
$$

For a fixed target $\omega_0$ this construction chooses $\Omega=\omega_0/\sqrt{1-q^2}$ separately for each radius. The frequency would change with radius at fixed $\Omega$. As the existence threshold is approached with $q\downarrow0$, $F'(0)>0$ for the parameters here and the normalized volume diverges. A smaller homogeneous cavity can therefore have a weaker field per excitation.

## 5. Same normalization for a Raman comparison

Consider a dilute uniform set of passive probes filling the ball. Take a single polarized field profile at both pump and Stokes frequencies, with the same spatial normalization and no background field, tensor mixing or back action. Divide out spectral, molecular, occupation and collection factors. Define the peak-normalized fourth-power localization proxy and the corresponding overlap per normalized excitation by

$$
V_4=\int_{r<a}\left|\frac{E_z(x)}{E_z(0)}\right|^4 d^3x,\qquad
I=\int_{r<a}\frac{|E_z(x)|^4}{K(s)^2}d^3x=\frac{V_4}{V^2}.
$$

These expressions compare the same local field component in both calculations. A common quantum prefactor $(\hbar\omega_0/2\epsilon_0)^2$ converts the second expression to the integrated fourth power of the one-quantum matrix element at the reference frequency. Both solutions have uniform field in the cavity and $V_4=4\pi a^3/3$. Nevertheless $I_{\rm hom}/I_*=(V_*/V_{\rm hom})^2$ can approach zero at the homogeneous threshold. For a known nonzero $a$, localization alone leaves even the normalized field of these ideal spherical examples undetermined. Actual Raman data require a molecular sampling model and the driven optical response at both frequencies.
