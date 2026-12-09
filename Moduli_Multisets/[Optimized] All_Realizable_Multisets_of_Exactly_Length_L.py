"""
ECS multiset search (optimized version).

This program does two things:

1. It constructs candidate multisets of moduli for an ECS of length L,
   using necessary conditions on the moduli.

2. For each candidate multiset, it tries to construct ONE exact covering
   system by an optimized backtracking algorithm:

       - represent congruence classes by bitmasks,
       - find the uncovered integer with the fewest possible classes,
       - try each of those classes using the remaining moduli,
       - backtrack when no class works.

The program stops after finding one witness for a multiset. It does NOT
find all ECS having that multiset of moduli.

Here "length" means L = lcm(n_1, ..., n_k). As in the simple version,
it is enough to work on the finite interval {0, 1, ..., L-1}.
"""

from math import gcd
from collections import Counter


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

def _build_progression_masks(L, moduli):
    """
    Store each congruence class a(n) as an integer bitmask.

    Bit x is 1 iff x belongs to a(n) in {0,...,L-1}.
    The masks are constructed once before the backtracking search.
    """
    progression_mask = {}
    for n in set(moduli):
        for a in range(n):
            mask = 0
            for x in range(a, L, n):
                mask |= 1 << x
            progression_mask[(n, a)] = mask
    return progression_mask


def ecs_backtrack(L, full_mask, progression_mask, covered_mask, remaining, assignment):
    """
    Assign residues to the remaining moduli.

    Instead of choosing the next modulus in sorted order, choose the
    uncovered integer with the fewest possible congruence classes.
    This is the minimum remaining values (MRV) rule.
    """
    # All moduli have been assigned.
    if not remaining:
        return covered_mask == full_mask

    best_x = None
    best_candidates = None

    # Find the uncovered integer with the fewest possible classes.
    for x in range(L):
        if (covered_mask >> x) & 1:
            continue

        candidates = []
        for n in remaining:
            a = x % n
            mask = progression_mask[(n, a)]

            # Reject immediately if this class overlaps a chosen class.
            if not (mask & covered_mask):
                candidates.append(n)

        if best_candidates is None or len(candidates) < len(best_candidates):
            best_x, best_candidates = x, candidates
            if not candidates:
                break

    # An uncovered integer cannot be covered by any remaining class.
    if not best_candidates:
        return False

    for n in best_candidates:
        a = best_x % n
        mask = progression_mask[(n, a)]

        # Choose a(n) and use one occurrence of n.
        remaining[n] -= 1
        if remaining[n] == 0:
            del remaining[n]
        assignment.setdefault(n, []).append(a)

        # Continue with the updated coverage.
        if ecs_backtrack(L, full_mask, progression_mask,
                         covered_mask | mask, remaining, assignment):
            return True

        # This choice eventually failed. Undo it.
        assignment[n].pop()
        remaining[n] = remaining.get(n, 0) + 1

    return False


def find_one_ecs_for_moduli(L, moduli):
    """
    Try to find ONE ECS with exactly the given multiset of moduli.

    This is the optimized version of find_one_ecs_simple:

      1. Construct a bitmask for each possible congruence class.

      2. Store the multiplicity of each remaining modulus.

      3. Scan the uncovered integers in {0,...,L-1}. For each x and
         remaining modulus n, the only class that can cover x is

             a(n), where a = x mod n.

         A bitwise AND checks whether this class overlaps a chosen class.

      4. Choose the integer with the fewest possible classes and try
         each of them. Backtrack if a choice fails.

      5. Return the first full ECS found, or None if no ECS exists.

    Unlike the simple version, this search starts with no fixed class.
    The moduli are chosen during the search rather than in fixed order.
    """
    full_mask = (1 << L) - 1
    progression_mask = _build_progression_masks(L, moduli)
    remaining_counts = Counter(moduli)
    assignment = {}

    if ecs_backtrack(L, full_mask, progression_mask, 0,
                     remaining_counts, assignment):
        result = []
        for n, a_list in assignment.items():
            for a in a_list:
                result.append((a, n))
        return result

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
        witness = find_one_ecs_for_moduli(L, moduli)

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
if __name__ == "__main__":
    main()
