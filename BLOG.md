# Why AI Models Fail Electrical Engineering Problems

Yeabsira Tariku · December 2026

Frontier models are good at textbook electrical engineering. Give one a circuit, a set of equations and a question with one right answer, and it will usually get there. Many tasks I built that way were solved on the first try and had to be thrown out as too easy.

They fail at the part of the job that makes engineering hard: **the answer an engineer signs off is rarely one number from one model. It is a worst case over every model the data cannot rule out.** A protection engineer does not ask "what is the most likely fault current?" but "what is the largest fault current any grid consistent with my test could carry?" A memory designer does not ask "where is the typical failure?" but "what is the probability of every way a read can fail, at six sigma?"

This post walks through five ways models fall short on that kind of problem. Every example comes from a public task I built and released in [ee-adversarial-eval-tasks](https://github.com/yeab7505/ee-adversarial-eval-tasks). Each task ships a Docker environment, a reference solution, a binary verifier, and "cheat" programs that imitate the shortcuts a model is likely to take.

## 1. Fit once, report the fit

The most common failure is to treat an identification problem as a curve fit. The model fits the measurements, finds a good residual, and reports what the fitted model predicts. That answer is usually inside the true range, so it looks reasonable, and it is still wrong.

**Lightning-impulse testing.** Before a full-voltage impulse test, an operator fires reduced shots and reads them through a resistive divider. The recorded waveform is the generator's two poles times the divider's one pole. That product is symmetric in the three poles: a slow divider on a fast generator gives *the same record* as a fast divider on a slower generator.

The forecast breaks the symmetry. Adding load capacitance moves the generator poles but not the divider pole, and the forecast is the voltage at the test object, without the divider. In four of the six hidden cases, the "twin" circuit predicts a peak 23 to 47 kV higher and a front time 1.2 to 1.4 µs shorter. That is the difference between "reduce the front resistors" and "the waveform is out of tolerance the other way". A solver that finds one family of solutions, which is what a single fit does, fails by 450 to 930 times the peak tolerance.

**Inter-area frequency swings.** After a large generator trip, each area of a power system sees the system-average rate of change of frequency (RoCoF) plus inter-area swings. A probing test between two areas fixes the eigenvalues and some modal products, not the tie strengths themselves. On the three hidden systems, the set of tie-strength vectors that reproduce the measurement exactly has 60 to 254 disjoint parts. The peak RoCoF of one area varies by a factor of up to 6.9 across them. The true system, offered as the answer for every bound, misses 19 or 20 of the 20 bounds per system.

The pattern is the same in both: the measurement does not identify the system, and the question is about everything it does not rule out. Recognising non-identifiability is the step models skip. Nothing in the instruction says "there are twins"; finding them is the engineering.

## 2. Random search and the rare worst case

When a model does notice that many solutions exist, its default tool is a multistart: random initial guesses, a local optimiser, keep the best. That works when the solutions are common. In engineering, the worst case is often rare.

**Substation ground grids.** A buried copper grid degrades through failed joints and corrosion, invisibly. Utilities test it with riser-to-riser resistance measurements, then must decide which conductors to dig up. For every conductor the task asks for the largest fault-current density any grid condition consistent with the test could produce, and whether the test can rule out a failed joint on it.

The consistent conditions are a union of curved slices, one per set of failed joints. A random or mutation search meets a consistent set about once per 1,000 to 19,000 candidates, and only among sets of five or more failed joints. Each candidate costs a nonlinear feasibility fit. The route that works is not a better random search. It uses a physical fact: by Rayleigh monotonicity, opening a branch or thinning a conductor never lowers any two-point resistance. A set of failed joints that already reads too high at full copper can be pruned along with every superset of it, which makes complete enumeration tractable.

This task has a real data point. An earlier version was solved by GPT-6 Sol using a well-engineered random search. I replayed that route on the hardened version for 1,800 s per grid. On the public example it found 137 of 140 consistent sets, so it looked almost right. On the four hidden grids it found 0 of 80, 2 of 24, 5 of 29 and 4 of 10, and missed most of the required open-joint witnesses.

**The same thing in power systems.** In the RoCoF task, the rarest extreme bounds were reached by between 0 and 16 of 300,000 random starts. A multistart that stops when it has "many" solutions never sees them. Generic search programs, from batched Levenberg–Marquardt with 20,000 starts to `scipy.optimize.least_squares` with 1,500 starts, each miss between 1 and 18 of a system's 20 bounds, and any single miss scores zero.

## 3. Physics with corners

Models reason well about smooth systems. Power electronics is not smooth. Switches turn on and off, controllers clamp, currents hit zero, and every one of those events is a corner where the usual linearisation breaks.

The task is a non-ideal 12 V to 36 V automotive peak-current-mode boost converter. The program must find the periodic steady state, its Floquet multipliers, and the first point along a parameter sweep where stability changes. Three details catch shortcut solvers:

- **Border collisions.** The operating point can cross into discontinuous conduction, hit the maximum-duty clamp, or hit the minimum on-time floor. At each border the one-period Jacobian jumps, so stability can be lost without any eigenvalue smoothly crossing the unit circle.
- **Narrow instability windows.** In two hidden cases the spectral radius rises above 1 and falls back, with no regime change nearby. The windows span 0.21 % and 0.48 % of the sweep, with a peak growth of about 1.0001 per cycle. A coarse uniform sweep steps over them and reports "stable".
- **The earliest comparator crossing.** In one case the comparator signal rises through zero at 45.5 % of the period, peaks at +6.9 mV, then falls below zero again before the duty limit. A solver that checks only the endpoints concludes the switch never tripped and reports a duty of 0.94 instead of 0.46. Every downstream number is then wrong.

None of these needs exotic theory. The textbooks cover all three. What a model misses is the habit of an engineer who has been burned by them: check every event, not just the ones at the ends.

## 4. Tails, where the usual approximations break

A 1 Mb SRAM array at 99 % yield needs a bit failure probability below about 1e-8, so read-failure analysis lives at 5.5 to 6.5 sigma. The task asks for read-access and read-upset probabilities of an SRAM column to within 0.01 sigma, plus the most probable failure point for each.

Two mechanisms compete. A read fails either because the selected cell is weak and the sense-amplifier offset points the wrong way, or because one of the 100 to 260 unselected cells holding the opposite bit leaks so much that the reference line droops too. The second is a family of 100 to 260 separate failure modes. Each one is rarer than the first mechanism, but together they are larger.

That breaks the standard shortcuts, and the cheat programs show by how much:

| Shortcut | Worst miss (three hidden columns) |
| --- | --- |
| Gradient search for the failure point, started at nominal | stays in the symmetric subspace; norm 6.5 % to 19.6 % above the true minimum (limit 0.2 %) |
| FORM at that point, P = Φ(−β) | 1.16 to 2.01 sigma |
| FORM at the true minimum | 0.69 to 0.79 sigma |
| Mean-shift importance sampling, 1e5 samples | 1.10 to 2.22 sigma |
| Lognormal (Fenton–Wilkinson) model of the leakage sums | 1.10 to 2.28 sigma |
| Mixture importance sampling, one component per local minimum | up to 0.19 sigma; passes one column of three |

The root problem is that the most probable failure point and the probability mass disagree. At the middle sense time, the minimum-norm failure point is a "no leaky cell" point in one column, while 74 % to 99.9 % of the probability sits in the leaky-cell modes. Leakage is exponential in threshold voltage, so the bitline leakage is a sum of hundreds of lognormal terms, and its deep tail is set by its largest term. Moment-matched models of that sum are wrong there by orders of magnitude.

I should be fair about one program: a mixture with one leaky-cell component per opposite-data cell, carried to every sense time, run with 1e6 samples, does pass. The task is hard because finding that construction requires seeing the structure of the failure set first, not because it is impossible.

## 5. Tuning on the easy example, checking nothing independently

Agents work in a loop: write code, run it on the example, look at the output, adjust. That loop rewards whatever makes the example look right. On engineering problems the example is often the easy case.

- In the impulse task, neither public example has a twin circuit inside the parameter ranges. A solver tuned on them only ever sees one family of solutions.
- In the ground-grid task, the replayed model route found 137 of 140 consistent sets on the public grid, then 0 of 80 on a hidden one.
- In the RoCoF task, the public system's extremes are easier to reach by random starts than those of the hidden systems.

The second habit is stopping at "plausible". An engineer checks a result by a route that does not share the first route's assumptions: a different integrator, a closed form, a bound from physics. The reference solutions in these tasks survive an independent re-integration (DOP853), and the verifiers recompute every reported witness from scratch. The shortcut programs fail exactly there. The number was produced, it was in a sensible range, and it was never checked against anything but itself.

## Where models succeed, and the limits of this evidence

Models are not bad at electrical engineering. Problems with a closed form, a single well-posed model or a standard procedure are mostly solved. Many of my early tasks were rejected for exactly that reason, and the ground-grid task needed a second version after GPT-6 Sol solved the first. The failure modes above appear when the problem is set-valued, rare-event or non-smooth, and the instruction does not say so.

Be careful with what this post shows:

- **The shortcut programs are mine.** Each one imitates a route a strong model is likely to take. They show the task punishes that route, not how often a model takes it.
- **One real model data point.** The ground-grid replay follows the route GPT-6 Sol actually used to solve the earlier version. For the five published versions, pass@1 runs with current models have not been done yet.
- **Synthetic data.** Every task generates its data from stated equations, so the truth is known. Real measurements add noise and model error that these tasks leave out on purpose.

So the claim is narrow. These are specific, reproducible traps, and a solver that falls into them gets the wrong answer by a wide margin. Whether today's models fall into them, and how often, is something anyone can now measure with the released tasks.

## What this means for engineers and evaluation builders

**If you use AI on engineering work,** ask it the engineer's question, not the student's one:

1. "What can the data not distinguish?" before "what is the best fit?"
2. "What is the worst case over everything consistent with this?" before "what is the answer?"
3. "Which events or borders did you check?" for anything with switches, clamps or limits.
4. "Check this by a different method" for every number you will sign off.

**If you build evaluations,** the hard part is not obscure physics. It is a premise where the natural first answer is plausible and wrong:

1. Make the answer a range or a set, and grade both ends against an independent reference.
2. Choose hidden cases where the worst case is rare, and public examples where it is absent.
3. Write the shortcut a strong model would take as a program, and prove it scores zero.
4. Grade with a binary verifier that recomputes every claim from scratch, so a near-miss cannot earn partial credit.

All five tasks, with their reference solutions, verifiers and cheat-trial results, are in [ee-adversarial-eval-tasks](https://github.com/yeab7505/ee-adversarial-eval-tasks). The checks I run on every task before review (leakage linting, cheat trials, near-duplicate detection) are in [eval-task-qa-tools](https://github.com/yeab7505/eval-task-qa-tools).
