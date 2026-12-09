"""
ECS multiset search.

This program does two things:

1. It constructs candidate multisets of moduli for an ECS of length L,
   using necessary conditions on the moduli.

2. For each candidate multiset, it tries to construct ONE exact covering
   system by the simple fixed-order backtracking algorithm:

       - sort the moduli,
       - fix the smallest modulus as 0(n_1),
       - go through the remaining moduli from smallest to largest,
       - try possible residues for the current modulus,
       - reject a residue if its congruence class overlaps something
         already chosen,
       - backtrack when no residue works.

The program stops after finding one witness for a multiset. It does NOT
find all ECS having that multiset of moduli.

Here "length" means L = lcm(n_1, ..., n_k). Makes more sense with the project's PDF file.

Since every congruence class in the system is L-periodic or has a period that divides L, it is enough to
work on the finite interval {0, 1, ..., L-1}. 
"""

from math import gcd


# ============================================================
# Basic number-theory functions
# ============================================================

def divisors(L):
    """Return all positive divisors of L in increasing order."""
    small = []
    large = []

    d = 1
    while d * d <= L:
        if L % d == 0:
            small.append(d)
            if d * d != L:
                large.append(L // d)
        d += 1

    return small + large[::-1]


def lcm(a, b):
    """Return lcm(a,b)."""
    return a * b // gcd(a, b)


def lcm_list(values):
    """Return the lcm of a nonempty list."""
    result = values[0]
    for x in values[1:]:
        result = lcm(result, x)
    return result


def pairwise_gcd_ok(moduli):
    """
    Necessary condition for an ECS:
    no two distinct congruence classes may have coprime moduli.

    Thus gcd(n_i,n_j) > 1 for every pair i != j.
    """
    for i in range(len(moduli)):
        for j in range(i + 1, len(moduli)):
            if gcd(moduli[i], moduli[j]) == 1:
                return False
    return True


def distinct_prime_factors(n):
    """Return the distinct prime divisors of n in increasing order."""
    factors = []
    remaining = n

    p = 2
    while p * p <= remaining:
        if remaining % p == 0:
            factors.append(p)
            while remaining % p == 0:
                remaining //= p

        if p == 2:
            p = 3
        else:
            p += 2

    if remaining > 1:
        factors.append(remaining)

    return factors


# ============================================================
# Chen-Porubsky condition for the largest modulus multiplicity
# ============================================================

def is_valid_max_modulus_count(count, primes):
    """
    Suppose M is the largest modulus in an ECS and its distinct prime
    divisors are p_1,...,p_r.

    Chen-Porubsky implies that the number of times M occur in the ECS must be

    t_1 p_1 + ... + t_r p_r, where t_i >= 0 and not all t_i are zero.

    This function checks whether 'count' belongs to that 'linear combination'.
    """
    if not primes:
        # Only relevant for the trivial L = 1 case.
        return True

    if count < primes[0]:
        return False

    reachable = [False] * (count + 1)
    reachable[0] = True

    for x in range(1, count + 1):
        for p in primes:
            if p <= x and reachable[x - p]:
                reachable[x] = True
                break

    return reachable[count]


# ============================================================
# Construction of candidate moduli multisets
# ============================================================

def candidate_multisets_dfs(L, D, results, start_index, current, density_sum):
    """Recursive search used by candidate_moduli_multisets."""

    # We have reached the density condition exactly.
    if density_sum == L:
        if not current:
            return

        if lcm_list(current) != L:
            return

        if not pairwise_gcd_ok(current):
            return

        max_modulus = current[-1]
        primes = distinct_prime_factors(max_modulus)
        multiplicity = current.count(max_modulus)

        if not is_valid_max_modulus_count(multiplicity, primes):
            return

        results.append(tuple(current))
        return

    if density_sum > L:
        return

    # Build the multiset in nondecreasing order.
    for i in range(start_index, len(D)):
        n = D[i]
        contribution = L // n
        new_sum = density_sum + contribution

        if new_sum > L:
            continue

        current.append(n)
        candidate_multisets_dfs(L, D, results, i, current, new_sum)
        current.pop()


def candidate_moduli_multisets(L):
    """
    Construct candidate multisets of moduli for an ECS of length L.

    The multiset is stored as a nondecreasing tuple

        (n_1, ..., n_k).

    We use the following necessary conditions:

      1. Every n_i divides L.

      2. Density condition:
             sum_i 1/n_i = 1.
         Since n_i | L, this is equivalent to
             sum_i L/n_i = L.

      3. lcm(n_1,...,n_k) = L.

      4. gcd(n_i,n_j) > 1 for every pair i != j.

      5. Chen-Porubsky condition on the multiplicity of the
         largest modulus.

    Passing these filters does NOT prove realizability.
    The residue backtracking search below decides that.
    """
    D = divisors(L)
    results = []

    candidate_multisets_dfs(L, D, results, 0, [], 0)

    return results


# ============================================================
# ECS realization algorithm to all candidates
# ============================================================

def can_place(L, covered, a, n):
    """
    Return True iff the whole congruence class a(n), restricted
    to {0,...,L-1}, is still uncovered.
    """
    for x in range(a, L, n):
        if covered[x]:
            return False
    return True


def place(L, covered, a, n):
    """Mark the class a(n) as covered modulo L."""
    for x in range(a, L, n):
        covered[x] = True


def remove(L, covered, a, n):
    """Undo a previously placed class during backtracking."""
    for x in range(a, L, n):
        covered[x] = False


def ecs_backtrack(L, moduli, covered, assignment, i):
    """
    Assign residues to moduli[i], moduli[i+1], ...
    in fixed sorted order.
    """

    # All moduli have been assigned.
    if i == len(moduli):
        return all(covered)

    n = moduli[i]

    # Different uncovered x may produce the same residue x mod n.
    # We only need to test each congruence class once.
    tried_residues = set()

    # Scan the period from left to right.
    for x in range(L):
        if covered[x]:
            continue

        a = x % n

        if a in tried_residues:
            continue

        tried_residues.add(a)

        # Reject immediately if this class overlaps a chosen class.
        if not can_place(L, covered, a, n):
            continue

        # Choose a(n).
        place(L, covered, a, n)
        assignment[i] = (a, n)

        # Continue with the next modulus.
        if ecs_backtrack(L, moduli, covered, assignment, i + 1):
            return True

        # This choice eventually failed. Undo it.
        remove(L, covered, a, n)
        assignment[i] = None

    # No possible residue works for this modulus.
    return False


def find_one_ecs_simple(L, moduli):
    """
    Try to find ONE ECS with exactly the given multiset of moduli.

    This follows the simple algorithm described in the project:

      0. Sort the moduli.

      1. Fix the smallest modulus n_1 at residue 0.
         This loses no realizable multiset, because an ECS can always
         be translated so that a chosen congruence a(n_1) becomes
         0(n_1).

      2. Move through the remaining moduli in increasing order.

      3. For the current modulus n, scan the still-uncovered integers
         in {0,...,L-1}. Each such integer x suggests the congruence

             x (mod n),

         equivalently a = x mod n.

         If that entire congruence class is currently uncovered,
         place it and continue to the next modulus.

      4. If no residue works for the current modulus, backtrack to
         the previous modulus and try its next possible residue.

      5. Return the first full ECS found. If the entire search tree is
         exhausted, return None.

    """
    moduli = tuple(sorted(moduli))

    if not moduli:
        return None

    if any(L % n != 0 for n in moduli):
        return None

    # covered[x] tells us whether x in {0,...,L-1} is already covered.
    covered = [False] * L

    # assignment[i] = (a_i, n_i)
    assignment = [None] * len(moduli)

    # --------------------------------------------------------
    # Symmetry breaking:
    # fix the smallest modulus as 0(n_1).
    # --------------------------------------------------------

    first_modulus = moduli[0]
    place(L, covered, 0, first_modulus)
    assignment[0] = (0, first_modulus)

    if ecs_backtrack(L, moduli, covered, assignment, 1):
        # At this point there are no None entries.
        return [x for x in assignment if x is not None]

    return None


# ============================================================
# Verification
# ============================================================

def verify_ecs(L, ecs):
    """
    Verify that every residue 0,...,L-1 is covered exactly once.
    """
    coverage = [0] * L

    for a, n in ecs:
        for x in range(a, L, n):
            coverage[x] += 1

    return all(c == 1 for c in coverage)


# ============================================================
# Pretty printing for the ECSs
# ============================================================

def format_ecs(ecs):
    """Write [(0,2),(1,6),...] as {0(2), 1(6), ...}."""
    return "{" + ", ".join(f"{a}({n})" for a, n in ecs) + "}"


# ============================================================
# Main program
# ============================================================

def main():
    raw = input("Input the ECS length L: ")

    try:
        L = int(raw)
    except ValueError:
        print(f"'{raw}' is not an integer.")
        return

    if L <= 0:
        print("L must be a positive integer.")
        return

    print(f"\nConstructing candidate moduli multisets for L = {L} ...")
    candidates = candidate_moduli_multisets(L)

    print(
        f"Candidate multisets after the necessary-conditions filters: "
        f"{len(candidates)}\n"
    )

    realizable = 0

    for moduli in candidates:
        witness = find_one_ecs_simple(L, moduli)

        if witness is None:
            continue

        assert verify_ecs(L, witness), (
            f"Internal error: invalid witness for {moduli}: {witness}"
        )

        realizable += 1
        print(
            f"{realizable}. moduli = {moduli}\n"
            f"   witness = {format_ecs(witness)}\n"
        )

    print(f"{realizable} / {len(candidates)} candidate multisets are realizable for a length of {L}.")
main()
