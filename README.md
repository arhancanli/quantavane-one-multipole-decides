# When does one multipole decide the stability of a black hole?

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A disturbance of a static black hole splits into multipoles l = 2, 3, 4, …. The hole is unstable if one of them grows. There are infinitely many, and in practice one computes l = 2, a few more, and the limit of large l. When is this enough?

The paper treats static black holes with a round horizon in Lovelock gravity, the theories of gravity with field equations of second order, in D ≥ 5 dimensions. T(r) is the function in the master equations of Takahashi and Soda ([1008.1385](https://arxiv.org/abs/1008.1385), [1008.1618](https://arxiv.org/abs/1008.1618)).

## Results
**Without charge (Theorem 1).** Take a hole between an event horizon and a cosmological horizon, without ghosts (T′ > 0). Let N_l be the number of growing scalar modes with multipole l.
- If 1/T is a convex function of r, then N₂ ≥ N₃ ≥ N₄ ≥ …. The growing multipoles are 2, 3, …, L, or none.
- If 1/T is not convex, then N_l → ∞ for l → ∞.

So the count is ordered exactly when 1/T is convex. This means that the squared speed c_S of scalar-type gravitons is not negative. The reason is a static equation in which l(l+D−3) multiplies c_S and nothing else. In Gauss–Bonnet gravity the condition holds for every such hole in D ≥ 6, and in D = 5 there is a closed form for it.

**With charge the statement is false (Theorems 7 and 8).** Units: horizon radius 1. W is the polynomial of the theory, Q_e the extremal charge.

| | D | W(ψ) | charge | no growth, scalar type | growth |
|---|---|---|---|---|---|
| A | 7 | ψ − ψ²/20 + 2 | 0.96 Q_e² ≤ Q² ≤ Q_e² | l = 2 | l = 9 |
| B | 7 | ψ − ψ²/50 + 15/2 | extremal and close to it | l = 2, 3, 4, 5 | l = 6 to 871 |
| C | 10 | ψ + ψ²/5 − 2ψ³/27 | extremal and close to it | l = 2 | l = 3, 4 |
| D | 10 | ψ − ψ²/100 + 1/20 | extremal and close to it | l = 2 | l = 3, 4 |
| E | 5 | ψ − ψ²/50 + 5 | extremal and close to it | l = 2, 3 | l = 4 to 29 |

In all of them T and 1/T are convex, all squared speeds are positive outside the horizon and there are no ghosts. A, B, D, E are Gauss–Bonnet gravity with a negative coupling and a negative cosmological constant; C is asymptotically flat, with a negative cubic coupling; its curvature is singular inside the horizon, near r = 0.89. For large holes the lowest multipole that violates the near-horizon bound is as large as we like (Proposition 12). For a small positive cosmological constant example C persists (Corollary 9).

## What is not shown
- Statements about single modes of the linearised equations. No decay rates, no growth rates, nothing non-linear.
- The master equations are cited (Takahashi and Soda; Takahashi for charged holes, [1209.2867](https://arxiv.org/abs/1209.2867)). The charged part rests on a sufficient criterion from the preprint [quantavane-lovelock-de-sitter-stability](https://github.com/arhancanli/quantavane-lovelock-de-sitter-stability), Theorem 11, which is not peer reviewed.
- There is no exact criterion for charged holes here, only examples. No example is known to us with non-negative couplings and a non-negative cosmological constant.
- In D = 5 (example E) “no growth” refers to one boundary condition at infinity (the Friedrichs extension).
- Rotating holes; the order of growth rates.

## Earlier work
- Takahashi and Soda: the master equations and the instability at large l. Kodama and Ishibashi: the master equations in Einstein gravity. Dotti and Gleiser: the instability of small Gauss–Bonnet holes. Reall, Tanahashi and Way: the effective speeds.
- Cuyubamba, Konoplya and Zhidenko ([1604.03604](https://arxiv.org/abs/1604.03604)): the instability at l = 2 that large l does not show.
- U. Can Çelik ([2611.35122](https://arxiv.org/abs/2611.35122)): a static equation in Lovelock gravity in which the multipole number stands only in front of the same function; used there for tidal Love numbers.
- Cai, Li and Sun ([2109.06425](https://arxiv.org/abs/2109.06425)): charged holes in D = 5 where higher multipoles violate the near-horizon bound more easily than l = 2; there 1/T is not convex.
- Nakamura, Ooguri and Park ([0911.0679](https://arxiv.org/abs/0911.0679)) and later papers: flat charged horizons that are unstable only in a band of momenta, with a Chern–Simons term.
- That l = 2 and large l decide for neutral holes was proved in the preprint named above.

The search for earlier work was limited; Section 5.2 of the paper says what was looked at. We make no claim of priority.

## Programs
Theorem 1 is proved on paper. The charged examples use a computer.

| program | what it does |
|---|---|
| `certify.py` | absence of growth and convexity, examples A to E; interval arithmetic (mpmath), exact rational input |
| `certify_arb.py` | the same, and the growth of l = 9 in example A, with Arb balls and other formulas |
| `growth.py` | growth: near-horizon determinants in exact fractions, and the trial function for example A with interval arithmetic |
| `identities.py` | the identities of the paper with exact fractions at random values |
| `counts.py` | Table 1, floating point, an illustration |
| `certificates.json` | the examples, the polynomials and the trial function |

The two interval programs share the polynomials, the trial function, the criterion and the formula for the energy. With the argument `control` the first three programs are given a false statement, which they have to reject. All runs together take about five minutes.

    cd programs
    pip install sympy==1.14.0
    ./run_and_check.sh python3 identities.py
    pip install -r requirements.txt
    ./run_and_check.sh python3 certify.py
    ./run_and_check.sh python3 certify.py control
    ./run_and_check.sh python3 growth.py
    ./run_and_check.sh python3 growth.py control
    ./run_and_check.sh python3 certify_arb.py
    ./run_and_check.sh python3 certify_arb.py control
    ./run_and_check.sh python3 counts.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
