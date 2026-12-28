# The senescence-time operator of Olayé's telomere shortening model is not injective, even for uniform shortening

Cyrus White (whiteshade15). This note was prepared with the help of an AI system (Claude).

## Limits of this note

- Novelty is assumed, not established: the search covered arXiv and OpenAlex only. The published version of the source paper (ESAIM: M2AN, 2026) and the author's 2025 thesis were not read.
- The proofs were written with the help of an AI system (Claude) and checked by separate programs and a separate AI reviewer. No specialist has reviewed them. Nothing is formalised in a proof assistant.
- The uniform case relies on a computer-assisted lemma (interval arithmetic).
- The counterexamples are not uniform in the large-N scaling (H1) of the paper and do not contradict its approximation theorems (see "Scope").

## Setting

Reference: J. Olayé, arXiv:2501.11998v3, system (2.1), Remark 2.2 and Section 6, where invertibility of the operator Ψ∂ is listed as an open question.

Let b̃ > 0, let g̃ be a probability density supported in [0, δ̃] with distribution function G̃, and (T u)(x) = ∫_0^δ̃ u(x + v) g̃(v) dv for x ≥ 0. The model is

    ∂_t n(t, x) = b̃ (T n(t, ·))(x) − b̃ n(t, x),   n(0, ·) = f,
    Ψ∂(f)(t) = b̃ ∫_0^δ̃ n(t, y) (1 − G̃(y)) dy.

F is the set of probability densities on [0, ∞). Write ĝ(s) = ∫ e^{−sv} g̃(v) dv and e_s(x) = e^{−sx}.

## Proposition

Suppose ĝ(s1) = ĝ(s2) =: λ for two distinct points with Re s1 ≥ Re s2 = a > 0. Let ψ = Re(s1 e_{s1} − s2 e_{s2}) or the imaginary part, whichever is not identically zero, η = a/(2(|s1| + |s2|)), f2(x) = a e^{−ax}, f1 = f2 + η ψ. Then f1 ≠ f2 are probability densities and Ψ∂(f1) = Ψ∂(f2). In particular Ψ∂ is not injective on F.

Special case: if ĝ(s) is real for some s = a + ib with a > 0, b ≠ 0, take s1 = s, s2 = s̄; then ψ is a multiple of φ(x) = Im(s e^{−sx}) = e^{−ax}(b cos bx − a sin bx).

Proof. T is bounded on complex L¹(R+) and T e_s = ĝ(s) e_s for Re s > 0. So Ψc = s1 e_{s1} − s2 e_{s2} satisfies T Ψc = λ Ψc, and n(t, ·) = e^{b̃t(λ−1)} Ψc is the solution with initial datum Ψc (the linear problem has a unique solution in L¹; see Proposition A.1 of the paper). By Fubini, ∫_0^δ̃ e^{−sy}(1 − G̃(y)) dy = (1 − ĝ(s))/s, so the flux of Ψc is b̃ e^{b̃t(λ−1)} [(1 − λ) − (1 − λ)] = 0 for all t. The kernel g̃ and the weight 1 − G̃ are real, so the real and imaginary parts of Ψc are real initial data with zero flux for all t. By linearity Ψ∂(f1) = Ψ∂(f2). Finally |ψ| ≤ (|s1| + |s2|) e^{−ax}, so f1 ≥ f2/2 > 0; ∫_0^∞ Ψc = 1 − 1 = 0, so ∫ f1 = 1; and Ψc ≠ 0 since s1 ≠ s2. ∎

Probabilistic version. Let K be the number of divisions before senescence and S_k the sum of k independent shortenings. If the initial length has density f with tail F̄, then P(K > k) = E[F̄(S_k)]. The tail of Ψc is e_{s1} − e_{s2} and E[e^{−s S_k}] = ĝ(s)^k, so P_{f1}(K > k) − P_{f2}(K > k) = η Re(λ^k − λ^k) = 0 for all k. Divisions occur at constant rate b̃, so the senescence time has the same law under f1 and f2.

Consequence: injectivity of ĝ on the open half-plane Re s > 0 is necessary for injectivity of Ψ∂.

## Example 1: triangular shortening law (no computer needed)

g̃(v) = v on [0, 1], 2 − v on [1, 2]. Then ĝ = u² with u(s) = (1 − e^{−s})/s. It has mass near 0 and ĝ ≠ 0 on Re s > 0. For a = 1/10,

    Re u(a + ib) = [a(1 − e^{−a} cos b) + b e^{−a} sin b]/(a² + b²);

the numerator is positive at b = π and negative at b = 3π/2, so it vanishes for some b in (π, 3π/2). There u(s) is purely imaginary and non-zero, so ĝ(s) = u(s)² is real and negative. The special case applies. Numerically b ≈ 3.2072113031 and ĝ(s) ≈ −0.3520239897.

## Example 2: uniform shortening law on [0, 1]

Here ĝ = u. The special case does not apply: Im u(a + ib) < 0 for all a, b > 0, because the numerator of Im u is e^{−a}(a sin b + b cos b) − b < b(e^{−a}(1 + a) − 1) < 0. But u is not injective.

**Lemma (computer-assisted).** Let s2 = 0.05 + 9.4i and s0 = 1.34156029 + 4.74908315i. There is exactly one s1 with |s1 − s0| < 10^{−3} and u(s1) = u(s2).

Proof. Let F(s) = u(s) − u(s2). Interval arithmetic gives |F(s0)| ≤ ε = 2.3 × 10^{−10} and |u'(s0)| ≥ m = 0.09. Since u(s) = ∫_0^1 e^{−sv} dv, |u''(s)| ≤ 1/3 for Re s ≥ 0. On the circle |s − s0| = r = 10^{−3}, |F(s) − u'(s0)(s − s0)| ≤ r²/6 + ε < m r ≤ |u'(s0)(s − s0)|. Rouché's theorem gives exactly one zero of F in the disc. ∎

Numerically s1 ≈ 1.3415602918 + 4.7490831484i and the common value is ≈ 0.0036110085 − 0.2075273284i. The Proposition applies with a = 0.05 and ψ = Re(s1 e_{s1} − s2 e_{s2}), which is not identically zero because e^{ax} ψ(x) + Re(s2 e^{−9.4ix}) → 0 while the second term does not tend to 0.

So for uniform shortening on [0, 1], the case used in the numerical experiments of the paper, two different initial densities give exactly the same senescence-time distribution.

## Scope

- Under the scaling (H1) of the paper, g̃(x) = N g(Nx), one has ĝ̃(s) = ĝ(s/N): the counterexamples persist for every N with s replaced by Ns. The perturbation then oscillates at a frequency of order N, so the constants in (H2) grow with N. The counterexamples are therefore not uniform as N → ∞ and do not contradict the approximation and estimation theorems of the paper.
- For fixed N the densities f1, f2 are smooth, exponentially decaying, with f2/2 ≤ f1 ≤ 3f2/2, so they satisfy (H2)–(H4).
- Not settled: a sufficient condition for injectivity; injectivity on smaller classes of initial densities.

## Checks

`python3 verify.py` (triangular law) and `python3 verify_uniforme.py` (uniform law; interval-arithmetic certificate of the Lemma) use mpmath and numpy; each also simulates system (2.1) by finite differences and compares the fluxes of f1 and f2 with a control perturbation. The directory `review/` contains independent programs of a separate reviewer: the Lemma recertified in exact rational arithmetic and in interval arithmetic, a different discretisation (difference between f1 and f2 of 5 × 10^{−11} against 7 × 10^{−5} for a control, uniform law), and Monte Carlo simulations of the jump process (10^9 paths per law).
