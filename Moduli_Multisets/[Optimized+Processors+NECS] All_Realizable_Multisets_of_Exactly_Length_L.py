"""
ECS multiset search (optimized version).

This program extends the fixed-order backtracking algorithm in
All_Realizable_Multisets_of_Exactly_Length_L.py.

1. Construct all distinct moduli multisets of length L realizable by a NECS.
2. If L has at least three distinct prime divisors, construct candidate
   multisets using the same necessary conditions as in the simple program.
3. For candidates not already realized by a NECS, try to construct ONE ECS
   using an optimized backtracking algorithm.

Here length means L = lcm(n_1, ..., n_k). We work on {0, ..., L-1}.
The program counts multisets, not individual ECSs. A multiset realized by
an NECS may also admit a non-natural ECS; this program does not test that.

If L has at most two distinct prime divisors, every ECS of length L is
natural (by the prime-refinement theorem of Schnabel, applied repeatedly).
Thus the NECS construction alone suffices in this case.

The optimized search uses bitmasks, cached failed states, and chooses an
uncovered integer with the fewest available congruence classes first.
Independent searches can run in parallel.
"""

from functools import lru_cache, wraps
from heapq import merge
from itertools import combinations_with_replacement
from collections import Counter, defaultdict
from math import gcd
import multiprocessing as mp
import os
from time import perf_counter


# Use the native population count when available (Python 3.10+).
if hasattr(int, "bit_count"):
    _bit_count = int.bit_count
else:
    def _bit_count(value):
        return bin(value).count("1")


# ============================================================
# Timing and multiprocessing helpers
# ============================================================

LOCAL_FUNCTION_TIMES = defaultdict(float)
FUNCTION_TIMES = LOCAL_FUNCTION_TIMES
FUNCTION_TIMES_LOCK = None
PROGRESSION_MASK_CACHE = {}


def init_timing_backend(shared_times=None, shared_lock=None):
    """Route timing updates either to a local dict or a shared proxy."""
    global FUNCTION_TIMES, FUNCTION_TIMES_LOCK
    if shared_times is None:
        FUNCTION_TIMES = LOCAL_FUNCTION_TIMES
        FUNCTION_TIMES_LOCK = None
    else:
        FUNCTION_TIMES = shared_times
        FUNCTION_TIMES_LOCK = shared_lock


def add_function_time(name, elapsed):
    """Accumulate elapsed time in the active timing backend."""
    if FUNCTION_TIMES_LOCK is None:
        FUNCTION_TIMES[name] += elapsed
        return

    with FUNCTION_TIMES_LOCK:
        FUNCTION_TIMES[name] = FUNCTION_TIMES.get(name, 0.0) + elapsed


def timed(func):
    """Accumulate wall-clock time spent inside the wrapped function."""
    @wraps(func)
    def wrapper(*args, **kwargs):
        start = perf_counter()
        try:
            return func(*args, **kwargs)
        finally:
            add_function_time(func.__qualname__, perf_counter() - start)

    return wrapper


def print_timing_summary(total_runtime):
    """Print the currently accumulated timing totals."""
    print("\n--- timing summary ---")
    print(f"total runtime: {total_runtime:.6f} s")
    for name, spent in sorted(FUNCTION_TIMES.items(), key=lambda item: item[1], reverse=True):
        if name == "main":
            continue
        print(f"{name}: {spent:.6f} s")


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


def lcm_list(lst):
    """LCM of a list of positive integers."""
    result = 1
    for x in lst:
        result = lcm(result, x)
    return result


@lru_cache(maxsize=None)
def distinct_prime_factors(n):
    """Sorted list of distinct prime factors of n. Assumes n >= 1."""
    factors = []
    remaining = n
    d = 2
    while d * d <= remaining:
        if remaining % d == 0:
            factors.append(d)
            while remaining % d == 0:
                remaining //= d
        d += 1 if d == 2 else 2
    if remaining > 1:
        factors.append(remaining)
    return tuple(factors)


# ============================================================
# Construction of NECS moduli multisets
# ============================================================

def _scale_merge_sorted_subtuples(subtuples, factor):
    """Merge sorted ratio tuples after scaling by a positive factor."""
    scaled_iters = ([x * factor for x in sub] for sub in subtuples)
    return tuple(merge(*scaled_iters))


def _necs_moduli_multisets_sequential(L, forced_first_split=None):
    """Sequential NECS solver; optionally force the first split factor at the root."""
    all_div = divisors(L)
    divisors_of = {
        d: tuple(x for x in all_div if d % x == 0)
        for d in all_div
    }

    @lru_cache(maxsize=None)
    def lcm_count_profiles(target_lcm, parts):
        """Count-vectors over divisors(target_lcm) of length parts with exact LCM target_lcm."""
        divs = divisors_of[target_lcm]
        profiles = []

        def rec(i, remaining, current_lcm, counts):
            if i == len(divs):
                if remaining == 0 and current_lcm == target_lcm:
                    profiles.append(tuple(counts))
                return

            d_i = divs[i]
            for c in range(remaining + 1):
                next_lcm = current_lcm if c == 0 else lcm(current_lcm, d_i)
                if target_lcm % next_lcm != 0:
                    continue
                counts.append(c)
                rec(i + 1, remaining - c, next_lcm, counts)
                counts.pop()

        rec(0, parts, 1, [])
        return tuple(profiles)

    @lru_cache(maxsize=None)
    def expansions_target(d, target):
        if target > d or d % target != 0:
            return frozenset()

        results = set()

        if target == 1:
            results.add((1,))

        for r in divisors_of[d]:
            if r < 2 or target % r != 0:
                continue
            if d == L and target == L and forced_first_split is not None and r != forced_first_split:
                continue

            child_d = d // r
            needed_child_lcm = target // r
            child_targets = divisors_of[needed_child_lcm]

            @lru_cache(maxsize=None)
            def expansion_list(d0, t0):
                return tuple(sorted(expansions_target(d0, t0)))

            for profile in lcm_count_profiles(needed_child_lcm, r):
                groups = []
                possible = True
                for t_i, count_i in zip(child_targets, profile):
                    if count_i == 0:
                        continue
                    opts = expansion_list(child_d, t_i)
                    if not opts:
                        possible = False
                        break
                    groups.append((opts, count_i))

                if not possible:
                    continue

                def emit(group_idx, chosen_subtuples):
                    if group_idx == len(groups):
                        results.add(_scale_merge_sorted_subtuples(chosen_subtuples, r))
                        return

                    opts, count_i = groups[group_idx]
                    for combo in combinations_with_replacement(opts, count_i):
                        emit(group_idx + 1, chosen_subtuples + combo)

                emit(0, ())

        return frozenset(results)

    return set(expansions_target(L, L))


def _necs_branch_worker(task):
    """Worker for one top-level NECS split branch."""
    L, r = task
    return _necs_moduli_multisets_sequential(L, forced_first_split=r)

@timed
def necs_moduli_multisets(L):
    """
    Return the set of distinct moduli multisets (as sorted tuples)
    realizable by SOME NECS with LCM exactly L.

    This version enforces the required subtree LCM during recursion:
    expansions_target(d, target) returns only ratio-multisets reachable
    from cofactor d whose LCM is exactly target. At a split factor r,
    children live at d // r and the parent LCM condition becomes:

      lcm(child_lcm_1, ..., child_lcm_r) == target // r

    with each child ratio scaled by r.

    For large L this prunes many branches that cannot contribute to
    final LCM = L, significantly reducing work versus generating all
    outcomes and filtering at the end.
    """
    root_splits = [r for r in divisors(L) if r >= 2 and L % r == 0]

    # For tiny instances or no real branching, avoid multiprocessing overhead.
    if L < 90 or len(root_splits) < 2:
        return _necs_moduli_multisets_sequential(L)

    worker_cap = os.cpu_count() or 1
    worker_count = min(len(root_splits), worker_cap)
    if worker_count <= 1:
        return _necs_moduli_multisets_sequential(L)

    ctx = mp.get_context("spawn")
    merged_results = set()
    with ctx.Pool(processes=worker_count) as pool:
        for branch_results in pool.imap_unordered(
            _necs_branch_worker,
            ((L, r) for r in root_splits),
            chunksize=1,
        ):
            merged_results.update(branch_results)

    return merged_results


# ============================================================
# Chen-Porubsky condition for the largest modulus multiplicity
# ============================================================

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

@timed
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

    Unlike the simple version, we check compatibility while building
    the multiset and cache whether a partial multiset can be completed.
    """
    D = divisors(L)
    k = len(D)
    results = []
    weights = [L // n for n in D]

    suffix_lcm = [1] * (k + 1)
    for i in range(k - 1, -1, -1):
        suffix_lcm[i] = lcm(suffix_lcm[i + 1], D[i])

    m_primes = distinct_prime_factors(L)
    prime_index = {p: i for i, p in enumerate(m_primes)}

    divisor_prime_masks = []
    for n in D:
        mask = 0
        for p in distinct_prime_factors(n):
            mask |= 1 << prime_index[p]
        divisor_prime_masks.append(mask)

    unique_masks = sorted(set(divisor_prime_masks))
    mask_to_type = {mask: i for i, mask in enumerate(unique_masks)}
    divisor_mask_types = [mask_to_type[mask] for mask in divisor_prime_masks]
    type_count = len(unique_masks)

    compat_bits = [0] * type_count
    for i, mask_i in enumerate(unique_masks):
        bits = 0
        for j, mask_j in enumerate(unique_masks):
            if mask_i & mask_j:
                bits |= 1 << j
        compat_bits[i] = bits

    @lru_cache(maxsize=None)
    def can_complete(start, total, current_lcm, max_idx, max_count, present_type_bits):
        if total == L:
            if current_lcm != L or max_idx == -1:
                return False
            return is_valid_max_modulus_count(max_count, distinct_prime_factors(D[max_idx]))

        if total > L:
            return False

        if lcm(current_lcm, suffix_lcm[start]) != L:
            return False

        for i in range(start, k):
            new_total = total + weights[i]
            if new_total > L:
                continue

            new_type = divisor_mask_types[i]
            if present_type_bits and (present_type_bits & ~compat_bits[new_type]):
                continue

            new_lcm = lcm(current_lcm, D[i])
            if i == max_idx:
                next_max_idx = max_idx
                next_max_count = max_count + 1
            else:
                next_max_idx = i
                next_max_count = 1

            if can_complete(
                i,
                new_total,
                new_lcm,
                next_max_idx,
                next_max_count,
                present_type_bits | (1 << new_type),
            ):
                return True

        return False

    def candidate_multisets_dfs(start, mods, total, current_lcm, max_idx, max_count, present_type_bits):
        if total == L:
            if current_lcm == L and max_idx != -1:
                if is_valid_max_modulus_count(max_count, distinct_prime_factors(D[max_idx])):
                    results.append(tuple(mods))
            return

        for i in range(start, k):
            new_total = total + weights[i]
            if new_total > L:
                continue

            new_type = divisor_mask_types[i]
            if present_type_bits and (present_type_bits & ~compat_bits[new_type]):
                continue

            new_lcm = lcm(current_lcm, D[i])
            if i == max_idx:
                next_max_idx = max_idx
                next_max_count = max_count + 1
            else:
                next_max_idx = i
                next_max_count = 1

            next_present_bits = present_type_bits | (1 << new_type)
            if not can_complete(i, new_total, new_lcm, next_max_idx, next_max_count, next_present_bits):
                continue

            mods.append(D[i])
            candidate_multisets_dfs(i, mods, new_total, new_lcm, next_max_idx, next_max_count, next_present_bits)
            mods.pop()

    candidate_multisets_dfs(0, [], 0, 1, -1, 0, 0)
    return results


# ============================================================
# ECS realization algorithm to remaining candidates
# ============================================================

def _build_progression_masks(L, moduli):
    """Precompute, per (modulus, residue), a bitmask of covered positions in [0, L)."""
    progression_mask = {}
    for n in set(moduli):
        for a in range(n):
            mask = 0
            x = a
            while x < L:
                mask |= (1 << x)
                x += n
            progression_mask[(n, a)] = mask
    return progression_mask


def _build_all_progression_masks(L):
    """Precompute masks for all divisors of L and all residues."""
    progression_masks = {}
    for n in divisors(L):
        residues = []
        for a in range(n):
            mask = 0
            x = a
            while x < L:
                mask |= (1 << x)
                x += n
            residues.append(mask)
        progression_masks[n] = tuple(residues)
    return progression_masks


def _get_all_progression_masks(L):
    """Get per-L precomputed progression masks, cached per process."""
    masks = PROGRESSION_MASK_CACHE.get(L)
    if masks is None:
        masks = _build_all_progression_masks(L)
        PROGRESSION_MASK_CACHE[L] = masks
    return masks


@timed
def find_one_ecs_for_moduli(L, moduli):
    """
    Try to find ONE ECS with exactly the given multiset of moduli.

    Instead of assigning residues in fixed modulus order, we:

      1. Store each congruence class as a bitmask on {0,...,L-1}.
      2. Choose an uncovered integer with the fewest available classes
         (stopping early if only one is available).
      3. Try those classes, preferring larger coverage first.
      4. Backtrack if a choice fails, remembering failed states by
         their covered integers and remaining modulus multiplicities.
      5. Return the first full ECS found, or None if no assignment works.

    Unlike the simple algorithm, no smallest modulus is fixed in advance.
    """
    full_mask = (1 << L) - 1
    all_progression_masks = _get_all_progression_masks(L)
    remaining_counts = Counter(moduli)

    unique_moduli = sorted(remaining_counts)
    modulus_to_idx = {n: i for i, n in enumerate(unique_moduli)}
    initial_counts = tuple(remaining_counts[n] for n in unique_moduli)
    masks_by_modulus = {n: all_progression_masks[n] for n in unique_moduli}

    options_by_x = []
    for x in range(L):
        opts = []
        for idx, n in enumerate(unique_moduli):
            a = x % n
            opts.append((idx, a, masks_by_modulus[n][a]))
        options_by_x.append(tuple(opts))

    chosen = [[] for _ in unique_moduli]
    dead_states = set()

    def ecs_backtrack(covered_mask, counts):
        if covered_mask == full_mask:
            return all(c == 0 for c in counts)

        state = (covered_mask, counts)
        if state in dead_states:
            return False

        uncovered = full_mask ^ covered_mask
        best_x = None
        best_candidates = None

        while uncovered:
            lsb = uncovered & -uncovered
            x = lsb.bit_length() - 1
            uncovered ^= lsb

            candidates = []
            for idx, a, mask in options_by_x[x]:
                if counts[idx] == 0:
                    continue
                if not (mask & covered_mask):
                    candidates.append((idx, a, mask))

            if not candidates:
                dead_states.add(state)
                return False

            if best_candidates is None or len(candidates) < len(best_candidates):
                best_x = x
                best_candidates = candidates
                if len(best_candidates) == 1:
                    break

        assert best_x is not None and best_candidates is not None

        # Prefer candidates that cover more currently-uncovered positions.
        uncovered_now = full_mask ^ covered_mask
        best_candidates.sort(key=lambda t: _bit_count(t[2] & uncovered_now), reverse=True)

        for idx, a, mask in best_candidates:
            next_counts_list = list(counts)
            next_counts_list[idx] -= 1
            next_counts = tuple(next_counts_list)

            chosen[idx].append(a)
            if ecs_backtrack(covered_mask | mask, next_counts):
                return True
            chosen[idx].pop()

        dead_states.add(state)
        return False

    if ecs_backtrack(0, initial_counts):
        result = []
        for n in unique_moduli:
            idx = modulus_to_idx[n]
            for a in chosen[idx]:
                result.append((a, n))
        return result
    return None


def _init_worker(shared_times, shared_lock):
    """Attach worker processes to the shared timing backend."""
    init_timing_backend(shared_times, shared_lock)


def _check_candidate(task):
    """Worker entry point for checking one candidate multiset."""
    L, mods = task
    witness = find_one_ecs_for_moduli(L, mods)
    if witness is not None:
        assert verify_ecs(L, witness), f"bad witness for moduli={mods}: {witness}"
    return mods, witness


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
    total_start = perf_counter()
    ctx = mp.get_context("spawn")
    manager = ctx.Manager()
    shared_times = manager.dict()
    shared_lock = manager.Lock()
    init_timing_backend(shared_times, shared_lock)
    try:
        raw = input("Input the ECS length L: ")
        try:
            L = int(raw)
        except ValueError:
            print(f"'{raw}' is not an integer.")
            return
        if L <= 0:
            print("L must be a positive integer.")
            return

        primes = list(distinct_prime_factors(L))

        print("\n--- NECS ---")
        necs = necs_moduli_multisets(L)
        for i, mods in enumerate(sorted(necs, key=lambda t: (len(t), t)), start=1):
            print(f"NECS {i}. moduli = {mods}")
        print(f"\n{len(necs)} distinct NECS moduli multisets found.")

        if len(primes) <= 2:
            print(
                f"\nm has {len(primes)} distinct prime factor(s) ({primes}) - "
                "every ECS of this length is natural, so no further search is needed."
            )
            print(f"\nTotal: {len(necs)} NECS multisets, 0 additional realizable multisets, {len(necs)} overall.")
            return

        print(
            f"\n--- brute-force ECS search (L has {len(primes)} distinct "
            f"prime factors: {primes}; this may be slow) ---"
        )
        candidates = candidate_moduli_multisets(L)
        non_necs_candidates = [mods for mods in candidates if mods not in necs]
        print(f"{len(candidates)} candidate multisets to check "
              f"({len(necs)} already known via NECS and will be skipped).\n")

        extra_ecs = []
        worker_count = min(len(non_necs_candidates), os.cpu_count() or 1)
        processing_processes = 1 if worker_count <= 1 else worker_count
        print(f"Using {processing_processes} processing process(es) for candidate checks.")

        if worker_count <= 1:
            results_iter = map(_check_candidate, ((L, mods) for mods in non_necs_candidates))
            checked = 0
            for mods, witness in results_iter:
                checked += 1
                if witness:
                    extra_ecs.append((mods, witness))
                    print(f"Additional ECS {len(extra_ecs)}. moduli = {mods}\n   witness = {format_ecs(witness)}\n")
                if checked % 2000 == 0:
                    print(f"    ...{checked} non-NECS candidates checked so far")
        else:
            with ctx.Pool(
                processes=worker_count,
                initializer=_init_worker,
                initargs=(shared_times, shared_lock),
            ) as pool:
                checked = 0
                for mods, witness in pool.imap_unordered(
                    _check_candidate,
                    ((L, mods) for mods in non_necs_candidates),
                    chunksize=16,
                ):
                    checked += 1
                    if witness:
                        extra_ecs.append((mods, witness))
                        print(f"Additional ECS {len(extra_ecs)}. moduli = {mods}\n   witness = {format_ecs(witness)}\n")
                    if checked % 2000 == 0:
                        print(f"    ...{checked} non-NECS candidates checked so far")

        total = len(necs) + len(extra_ecs)
        print(f"\n{total} / {len(candidates)} candidate multisets are realizable for a length of {L}.")
        print(f"{len(candidates)} candidates, {len(necs)} NECS multisets, {len(extra_ecs)} additional realizable multisets, {total} overall.")
    finally:
        total_runtime = perf_counter() - total_start
        print_timing_summary(total_runtime)
        manager.shutdown()
        init_timing_backend()


if __name__ == "__main__":
    mp.freeze_support()
    main()
