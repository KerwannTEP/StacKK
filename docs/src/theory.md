# Theory and conventions

This page gathers the definitions needed to interpret the results. See
[Tep, Pichon & Petersen (2025)](https://doi.org/10.3847/1538-4357/add5e5) for their derivation.

## Coordinates and potential

The spheroidal coordinates ``(u, v, \phi)`` are related to the cylindrical ones by

```math
R = \Delta \sinh u \sin v , \qquad z = \Delta \cosh u \cos v , \qquad \Delta^2 = a^2 - c^2 ,
```

with ``u \geq 0`` and ``0 \leq v \leq \pi``. The equatorial plane is ``v = \pi/2``. The Stäckel
potential is

```math
\psi = \frac{U(u) - V(v)}{\sinh^2 u + \sin^2 v} , \qquad
U(u) = \cosh^2(u) \, G(\lambda) , \qquad V(v) = \cos^2(v) \, G(\nu) .
```

## Orbits

An orbit has three integrals of motion, ``E``, ``L_z`` and ``I_3``, with

```math
\begin{aligned}
p_u^2 &= 2 \Delta^2 \left[ E \sinh^2 u - I_3 - U(u) \right] - \frac{L_z^2}{\sinh^2 u} , \\
p_v^2 &= 2 \Delta^2 \left[ E \sin^2 v + I_3 + V(v) \right] - \frac{L_z^2}{\sin^2 v} .
\end{aligned}
```

Its actions are

```math
J_u = \frac{1}{\pi} \int_{u_0}^{u_1} p_u \, \mathrm{d} u , \qquad
J_v = \frac{1}{\pi} \int_{v_0}^{v_1} p_v \, \mathrm{d} v , \qquad J_\phi = L_z ,
```

and its frequencies are ``\mathbf{\Omega} = \partial E / \partial \mathbf{J}``.

## Response matrix

The potential basis elements are

```math
\psi^{(p)} = \frac{\sqrt{4 \pi G}}{\Delta} \, F_{lmn}(\cosh u) \, Y_{lm}(v, \phi) , \qquad p = (l, n) .
```

With ``\psi^{(p)}_{\mathbf{k}}(\mathbf{J})`` their Fourier transforms in angle, which are real, the
response matrix of the azimuthal number ``m`` is

```math
M_{pq}(\omega) = (2 \pi)^3 \sum_{k_1, k_2} \int \mathrm{d} \mathbf{J} \,
\frac{\mathbf{k} \cdot \partial F_\mathrm{tot} / \partial \mathbf{J}}{\omega - \mathbf{k} \cdot \mathbf{\Omega}}
\, \psi^{(p)}_{\mathbf{k}} \, \psi^{(q)}_{\mathbf{k}} , \qquad \mathbf{k} = (k_1, k_2, m) .
```

Perturbations vary as ``\mathrm{e}^{\mathrm{i} (m \phi - \omega t)}``: ``\mathrm{Im}(\omega) > 0``
corresponds to a growing perturbation. The system has a mode of frequency ``\omega`` if

```math
\det \left[ \mathbf{I} - \mathbf{M}(\omega) \right] = 0 .
```

By symmetry with respect to the equatorial plane, only the resonances with ``l + m + k_2`` even
contribute, and elements with ``l`` of different parities are not coupled.

## Rotation

Rotation is introduced by reversing the direction of a fraction of the orbits,

```math
F_\mathrm{tot} = F(E, L_z) \left[ 1 + \alpha \, \mathrm{sign}(L_z) \right] .
```

The density, and hence the potential, do not depend on ``\alpha``. Since the derivative of
``\mathrm{sign}(L_z)`` is ``2 \delta_\mathrm{D}(L_z)``, the matrix is the sum
``\mathbf{M} = \mathbf{A} + \alpha (\mathbf{B} + \mathbf{C})``, where

- ``\mathbf{A}`` is the matrix of the non-rotating system;
- ``\mathbf{B}`` has the same integrand, multiplied by ``\mathrm{sign}(L_z)``;
- ``\mathbf{C}`` is an integral over ``(J_u, J_v)`` at ``L_z = 0``, with
  ``\mathbf{k} \cdot \partial F / \partial \mathbf{J}`` replaced by ``2 m F``. These orbits
  cross the axis, either between the foci or beyond them. Each family is sampled by its turning points, of which
  ``E`` and ``I_3`` are explicit functions.

The orbits of opposite ``L_z`` are mirror images: only one orbit of each pair is computed. The derivatives of ``F`` are
evaluated for both signs of ``L_z``. If ``F`` is even in ``L_z``, as rotation requires, ``\mathbf{A}`` is an even function
of ``\omega``, and ``\mathbf{B}`` and ``\mathbf{C}`` are odd.

## Numerical method

- **Action space** is sampled by default with a Gauss-Legendre rule in ``t``, with
  ``J_u, J_v \propto t^2 / (1 - t)`` and ``|L_z| \propto t / (1 - t)``. A midpoint rule, uniform in the
  arctangents of the actions, is also available.
- **The integrals of motion** of each node are found with Newton's method.
- **Fourier transforms** are split into products of integrals over ``u`` and ``v``. These are computed
  with a fourth-order Runge-Kutta scheme, jointly with the angles.
