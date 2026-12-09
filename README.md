# Exact Covering Systems — Code Instructions

## Running the programs

All six scripts use only the Python standard library. Python 3.10 or later is recommended. No additional packages are required.

In Spyder, open the desired `.py` file, press **F5** (Run file), and enter the requested values in the console. Alternatively, open a terminal in the folder containing the script and run `python "filename.py"`. Keep the quotation marks around filenames containing spaces or brackets.

## 1. Moduli_Multisets

The three scripts below find distinct realizable multisets of moduli of exactly length `L = lcm(n_1, ..., n_k)`. They do not enumerate all ECSs with a given multiset.

### [Original] All_Realizable_Multisets_of_Exactly_Length_L.py

```sh
python "[Original] All_Realizable_Multisets_of_Exactly_Length_L.py"
```

- Enter a positive integer `L` at the prompt `Input the ECS length L:`.
- The program constructs candidate multisets using divisibility, density, LCM, pairwise GCD and the Chen–Porubský condition.
- It searches for one witness ECS per candidate using fixed-order backtracking, fixing the smallest modulus at residue zero.
- It prints each realizable multiset, a witness in the notation `a(n)`, and the final number of realizable candidates out of all candidates.

For a small example, enter `6`. Larger lengths may require considerable time.

### [Optimized] All_Realizable_Multisets_of_Exactly_Length_L.py

```sh
python "[Optimized] All_Realizable_Multisets_of_Exactly_Length_L.py"
```

- Enter a positive integer `L`.
- The candidate conditions and output format are the same as in the original version.
- The search represents congruence classes by bitmasks and uses the minimum remaining values (MRV) rule: choose the uncovered integer with the fewest available congruence classes.
- The program prints one witness per realizable candidate and the final realizability count.

Try `6` or `24`. Witness residues may differ from the original version, even though the realizable multisets should agree.

### [Optimized+Processors+NECS] All_Realizable_Multisets_of_Exactly_Length_L.py

```sh
python "[Optimized+Processors+NECS] All_Realizable_Multisets_of_Exactly_Length_L.py"
```

- Enter a positive integer `L`.
- The program first constructs distinct moduli multisets realizable by natural exact covering systems (NECSs).
- If `L` has at most two distinct prime divisors, the program stops after the NECS stage. It prints the realizable multisets and their count, but does not compute the total number of candidates or print individual NECS residue witnesses.
- Otherwise, it constructs candidate multisets and searches only those not already realized by a NECS, using additional pruning, caching and multiprocessing.
- It prints the additional realizable multisets with witnesses, the overall counts, and a timing summary. Parallel results may appear in different orders between runs. A multiset realized by a NECS may also admit a non-natural ECS; the program does not test this.

Try `6` to see the NECS-only stage or `30` to see both stages. If multiprocessing causes problems in Spyder, run the script directly from a terminal. Function timings accumulated across workers are not the same as total elapsed runtime.

## 2. Irreducible_ECS

### rpq family construction.py

```sh
python "rpq family construction.py"
```

- Enter the three distinct primes `r`, `p`, and `q`, in that order, one per prompt. The script does not validate primality or distinctness; use inputs satisfying the hypotheses of the construction.
- The program constructs the family member `C_{r,p,q}` and prints a list of pairs `[a, n]`, representing the class `a(n)`.
- For example, enter `2`, `3`, `5` on separate lines.

The file also contains a coverage verifier and a zero-sum checker. Their calls in `main()` are commented out in the supplied version, so the default run constructs the system without automatically verifying it.

### check zero sums ECS.py

```sh
python "check zero sums ECS.py"
```

- Enter the ECS length `m` (the LCM of its moduli).
- Enter the number `n` of singleton classes (classes of modulus `m` in the interval from `0` to `m-1`).
- Enter their residues one at a time.
- The program forms a primitive `m`-th root of unity, examines every nonempty subset of the entered residues, prints its sum, and reports sums whose absolute value is less than `1e-9`.

Example input (one value per line):

```text
30
6
5
6
12
18
24
25
```

The calculation uses floating-point complex arithmetic, not exact algebraic arithmetic. The output is numerical evidence, not a proof of vanishing or irreducibility. The program examines and stores `2^n - 1` subsets, so large inputs can be expensive in time and memory.

## 3. Additional_Investigations

### number of different types of p-ary trees of height m.py

```sh
python "number of different types of p-ary trees of height m.py"
```

- Enter a prime number `p`. The program asks again if the number is not prime.
- Enter a positive integer `m` for the height.
- The program evaluates the recurrence in `Par_p_Of_m(p, m-1)` and prints the resulting count.

For example, enter `2` and then `5`; the program returns `4`.
