# Semicircular systems with prescribed quantum symmetries

Computational checks for paper 088. The computations for Sections 6
and 10 establish finite parts of the arguments. The other scripts provide
examples and independent checks of the proofs.

## Running the checks

Use Python 3.10 or later with NumPy. From the extracted anc directory run

    python3 run.py

This runs the Python checks in the order used in results.txt. To include
the degree-18 return-word computation, use a C++17 compiler and run

    python3 run.py --full

The full run uses a temporary executable and takes a few minutes on a
typical laptop. The C++ computation can also be run separately.

    c++ -std=c++17 -O3 returns.cpp -o returns
    ./returns 18

Omitting 18 gives a quick check through degree 16. The full reference
output for this program is in returns.txt. No network connection or
external data is required after installation.

## What the computations show

- Section 2. volume.py checks the volume tensors, their contractions,
  cyclic invariants in small dimensions and the fourth-dimensional example.
- Section 3. encode.py checks the word argument for cyclic encoding on the
  binary alphabet through r = 5, including the two boundary degrees for
  r = 4, 5.
- Sections 4-6. growth.py compares fixed-space dimensions with target
  dimensions and checks the pairing formula and the finite star.
- Section 6. eliminate.py constructs the relations up to degree 28. It
  checks every word and its radius. For five vectors it verifies the
  projected linear relation before applying the quartic identity, which
  is checked separately in the free algebra.
- Section 6. ranks.py computes rational ranks by integer column operations
  for the small examples. returns.cpp proves independence at (N,k) =
  (4,10) and (5,18) by erasing symmetry orbits. A fixed sequence of trials
  proposes two-letter supports. Each successful test enumerates every
  compatible return by noncrossing pairings and checks that no other
  surviving word contributes. Failure to find a test would stop the run.
  The empty final list proves independence, also in lower even degrees by
  appending pairs. The first dependent degree for N = 5 remains between
  20 and 28.
- Sections 7-8. trees.py compares the three frame bounds using integer
  recurrences. category.py checks the membership rule against bounded
  partition generation. The generation cutoff at ten positions can
  omit partitions of length ten. single.py and short_checks.py check
  the cappings and the small-dimensional cases.
- Section 9. thresholds.py checks the two-letter trace identities over
  the integers by taking one letter diagonal. It independently verifies
  two full-rank minors modulo 1009 in size 3. The lower bounds in the
  manuscript also have proofs using polynomial identities.
- Section 10. folds.py checks all required sets of marked positions for
  m through 12, up to rotation. Cases settled by averaging are skipped.
  At m = 11 the indicated marks obstruct this construction. They do
  not decide the optimal translated size.

The elimination, orbit, fold and polynomial certificates use exact
arithmetic. The supplementary dense tensor and spectral examples include
floating-point checks. The code incorporates computations supplied by
Claude for the earlier draft.
