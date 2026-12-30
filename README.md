# Extensions across the inner horizon of nearly extremal Reissner–Nordström–de Sitter black holes without symmetry assumptions

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Credit.** A theorem of this kind, and the whole plan of the proof, are due to **Ian D'Ambrosio**, *Strong cosmic censorship fails for smooth Einstein–Maxwell data with a positive cosmological constant* ([Zenodo record 25663791](https://doi.org/10.5281/zenodo.25663791), 26 December 2026). That preprint treats black holes whose three horizons nearly coincide, so ΛM² is close to 2/9, and gives extensions of every finite class C^k. Its plan is: raise the decay rate outside the black hole by finitely many changes of gauge; start in the interior from the infinite past of a strip around the inner horizon; change the constraint equations on one side of the boundary; glue. We follow this plan. What we add makes it work for every fixed ΛM² between 0 and 2/9. We have read the parts of that preprint that we use and write out the proofs we need; we do not claim to have checked its whole text.

## The question
The Einstein equations determine the future of initial data up to the edge of the maximal globally hyperbolic development. Inside a charged black hole this edge contains an inner horizon. Strong cosmic censorship says that for generic data the solution cannot be continued beyond it. In the formulation of Demetrios Christodoulou a continuation counts if the metric is continuous and the Christoffel symbols are locally square integrable.

## The result
The equations are the Einstein–Maxwell equations with a cosmological constant Λ > 0. M is the mass and Q the charge of a black hole, Q_ext the largest charge.

**Theorem 1.** Let 0 < ΛM² < 2/9. There is a number Q₁ < Q_ext such that for every charge with Q₁ < |Q| < Q_ext the following holds. There is a nonempty set of smooth initial data on S¹ × S², open in the H²¹ topology, that contains data of the black hole (M, Q) and also data without any Killing field. For all data in this set the maximal globally hyperbolic development is a proper part of a larger spacetime. There the metric is continuously differentiable with Hölder continuous first derivatives, and the equations hold almost everywhere, hence in the weak sense. The extension crosses a piece of the inner horizon near timelike infinity. If ΛM² > (17√5 − 31)/36 = 0.1948…, Q₁ can be chosen such that the metric is C².

No symmetry is assumed. So for smooth data near these black holes Christodoulou's formulation of strong cosmic censorship does not hold.

**Theorem 3, the interior.** This is the part we add. If the solution approaches a charged black hole faster than exp(−2κ₋u) on a surface inside the event horizon, where κ₋ is the surface gravity of the inner horizon, then it extends across a piece of the inner horizon as described. The factor 2 is what the decay outside provides for every ΛM². The proof uses a gauge condition with a damping term, energy estimates with exact growth rates in a thin strip, interpolation, and a treatment of the boundary and of the constraint equations for metrics that are only C¹.

## What the proof rests on
- **Peter Hintz** ([1612.04489](https://arxiv.org/abs/1612.04489)): nonlinear stability of the exterior of slowly rotating Kerr–Newman–de Sitter black holes.
- **Peter Hintz** and **András Vasy** ([1606.04014](https://arxiv.org/abs/1606.04014), [1404.1348](https://arxiv.org/abs/1404.1348)) and **Semyon Dyatlov** ([1403.6401](https://arxiv.org/abs/1403.6401)): strips with finitely many resonances.
- **Hideo Kodama** and **Akihiro Ishibashi** ([hep-th/0308128](https://arxiv.org/abs/hep-th/0308128)): the master equations.
- **Our own preprint** [quantavane-near-extremal-gravitational-modes](https://github.com/arhancanli/quantavane-near-extremal-gravitational-modes), version 1.0, **which has not been peer reviewed**: near the extremal charge every mode decays faster than exp(−2κ₋t). The numbers behind this are due to **Óscar Dias**, **Harvey Reall** and **Jorge Santos** ([1808.02895](https://arxiv.org/abs/1808.02895)).
- Standard facts, listed in the paper: local existence, the maximal development, Cauchy surfaces, the linearised constraint equations.
- The operators for the constraint equations are those of **Yuchen Mao** and **Zhongkai Tao** ([2210.09437](https://arxiv.org/abs/2210.09437)), and of Mao, **Sung-Jin Oh** and Tao ([2308.13031](https://arxiv.org/abs/2308.13031), Lemma 2.5).

## What is not shown
- How close to the extremal charge one has to be. There is no explicit black hole. A numerical table in the paper shows that for small ΛM² the charge has to be very close to the extremal one.
- Nothing along the whole inner horizon; the extensions are made in small regions around points near timelike infinity.
- Whether the extension is unique or not.
- C² metrics for ΛM² below 0.1948.
- Nothing for rough data, for Λ = 0, or for the vacuum equations. For Λ = 0 waves decay more slowly and the opposite behaviour is expected.
- The equations are classical. With quantum fields the inner horizon becomes singular in the cases studied by Stefan Hollands, Robert Wald and Jochen Zahn ([1912.06047](https://arxiv.org/abs/1912.06047)) and in [this preprint](https://github.com/arhancanli/quantavane-inner-horizon-classical-quantum); the reaction on the geometry is not computed there. Nothing is said about black holes in nature.

## Our related preprints
- [quantavane-near-extremal-gravitational-modes](https://github.com/arhancanli/quantavane-near-extremal-gravitational-modes): the linearised equations. Used here, see above.
- [quantavane-inner-horizon-weak-extensions](https://github.com/arhancanli/quantavane-inner-horizon-weak-extensions): the nonlinear equations with a scalar field in spherical symmetry, where the extensions have only square integrable Christoffel symbols.
- [quantavane-near-extremal-censorship](https://github.com/arhancanli/quantavane-near-extremal-censorship): modes of scalar waves. Not used here.
- [quantavane-inner-horizon-classical-quantum](https://github.com/arhancanli/quantavane-inner-horizon-classical-quantum): a classical and a quantum test field on a fixed black hole.

## Programs
The proofs are by hand. Three short programs in `programs/` (Python 3.9 or newer) check details; the estimates are not checked by a program.
- `gauge_weights.py` (sympy, exact, under a minute): the table of the damped gauge condition, computed from the full Ricci tensor for two black holes with three horizons.
- `constraints.py` (sympy, exact, a few seconds): the operators for the constraint equations, the perturbation without symmetry, and the number 0.1948.
- `modes.py` (numpy and scipy, floating point, a few seconds): the slowest axial modes. An illustration that the proof does not use.

Each program contains controls, wrong input that it has to reject, and ends with an error if a check does not pass.

    cd programs
    python3 -m pip install sympy numpy scipy
    ./run_and_check.sh python3 gauge_weights.py
    ./run_and_check.sh python3 constraints.py
    ./run_and_check.sh python3 modes.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. The search for earlier work was limited, and we make no claim of priority. AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
