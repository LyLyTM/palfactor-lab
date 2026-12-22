"""Palindromic length of prefixes vs factors: exact small-scale simulation.

Reconstruction (from the abstract only) of the setting of
"A Sharp Bound on the Palindromic Length of Factors and Binary Extremal
Words" (arXiv:2612.34732).  For a word w:

- PL(u)  = palindromic length of u: the least number of palindromes whose
  concatenation is u (PL of the empty word is 0).
- P(w)   = max PL over all nonempty prefixes of w.
- S(w)   = max PL over all nonempty suffixes of w (= P of the reversal).
- F(w)   = max PL over all nonempty factors (substrings) of w.

The paper proves F(w) <= 2*P(w) - 1 whenever P(w) is finite, improving
Saarela's F(w) <= 2*P(w), and constructs binary words with P = n,
F = 2n - 1 for every n >= 1 (period six suffices for n >= 5).

Everything here is exact integer combinatorics, standard library only:

- PL of a single word by Manacher radii + DP over palindromic suffixes,
  cross-checked against a naive O(n^3) oracle.
- PL table for *all* binary strings up to a length bound, built by
  increasing length from palindromic-prefix splits (bitmask + reverse
  table), which makes a full census of binary words up to length 20
  feasible by walking the binary trie and maintaining P and F
  incrementally (new factors after appending a letter are exactly the
  suffixes of the new word).
- The same census over a ternary alphabet (base-3 encoding).
- Simulated annealing / hill climbing search for extremal words with
  F = 2P - 1 at larger P, and scans of periodic words (all periods
  up to 8) measuring how P and F grow along prefixes.
"""

from collections import Counter
import random


# ----------------------------------------------------------------------
# Palindromic length of one word
# ----------------------------------------------------------------------

def manacher_radii(s):
    """Return (d1, d2): d1[i] = number of odd palindromes centred at i
    (max radius count), d2[i] = number of even palindromes centred
    between i-1 and i.  Standard linear algorithm."""
    n = len(s)
    d1 = [0] * n
    lo, hi = 0, -1
    for i in range(n):
        k = 1 if i > hi else min(d1[lo + hi - i], hi - i + 1)
        while i - k >= 0 and i + k < n and s[i - k] == s[i + k]:
            k += 1
        d1[i] = k
        if i + k - 1 > hi:
            lo, hi = i - k + 1, i + k - 1
    d2 = [0] * n
    lo, hi = 0, -1
    for i in range(n):
        k = 0 if i > hi else min(d2[lo + hi - i + 1], hi - i + 1)
        while i - k - 1 >= 0 and i + k < n and s[i - k - 1] == s[i + k]:
            k += 1
        d2[i] = k
        if i + k - 1 > hi:
            lo, hi = i - k, i + k - 1
    return d1, d2


def palindromic_substrings(s):
    """All (i, j) with s[i:j] a nonempty palindrome, via Manacher."""
    d1, d2 = manacher_radii(s)
    out = []
    for i, r in enumerate(d1):
        for k in range(1, r + 1):
            out.append((i - k + 1, i + k))
    for i, r in enumerate(d2):
        for k in range(1, r + 1):
            out.append((i - k, i + k))
    return out


def is_palindrome(s):
    return s == s[::-1]


def pl_word(s):
    """Palindromic length of s: DP over palindromic suffixes.

    dp[k] = PL(s[:k]); dp[k] = 1 + min dp[m] over m < k with s[m:k]
    palindrome.  Palindromic suffixes are read off Manacher radii.
    """
    n = len(s)
    if n == 0:
        return 0
    d1, d2 = manacher_radii(s)
    # suffix_start[k] = list of m such that s[m:k] is a palindrome
    suffix_start = [[] for _ in range(n + 1)]
    for i, r in enumerate(d1):
        for k in range(1, r + 1):
            suffix_start[i + k].append(i - k + 1)
    for i, r in enumerate(d2):
        for k in range(1, r + 1):
            suffix_start[i + k].append(i - k)
    dp = [0] * (n + 1)
    for k in range(1, n + 1):
        dp[k] = 1 + min(dp[m] for m in suffix_start[k])
    return dp[n]


def pl_word_naive(s):
    """Oracle: PL by trying every split, palindrome test by reversal."""
    n = len(s)
    dp = [0] * (n + 1)
    for k in range(1, n + 1):
        dp[k] = k  # all single letters
        for m in range(k):
            if is_palindrome(s[m:k]):
                dp[k] = min(dp[k], dp[m] + 1)
    return dp[n]


def pl_all_substrings(s):
    """PL(s[i:j]) for every 0 <= i < j <= n, as a dict {(i, j): value}.

    DP by increasing length: PL(s[i:j]) = 1 + min PL(s[k:j]) over
    palindromic prefixes s[i:k] of the substring.  Transitions are
    indexed by palindromic substrings, so the cost is
    O(n + sum over palindromes (i,k) of (n-k)).
    """
    n = len(s)
    pal_from = [[] for _ in range(n)]  # pal_from[i] = ends k, s[i:k] pal
    for i, j in palindromic_substrings(s):
        pal_from[i].append(j)
    pl = {}
    for length in range(1, n + 1):
        for i in range(n - length + 1):
            j = i + length
            best = length
            for k in pal_from[i]:
                if k > j:
                    continue
                cand = 1 if k == j else 1 + pl[(k, j)]
                if cand < best:
                    best = cand
                    if best == 1:
                        break
            pl[(i, j)] = best
    return pl


def prefix_profile(s):
    """[PL(s[:1]), PL(s[:2]), ..., PL(s)] in one DP pass."""
    n = len(s)
    d1, d2 = manacher_radii(s)
    suffix_start = [[] for _ in range(n + 1)]
    for i, r in enumerate(d1):
        for k in range(1, r + 1):
            suffix_start[i + k].append(i - k + 1)
    for i, r in enumerate(d2):
        for k in range(1, r + 1):
            suffix_start[i + k].append(i - k)
    dp = [0] * (n + 1)
    for k in range(1, n + 1):
        dp[k] = 1 + min(dp[m] for m in suffix_start[k])
    return dp[1:]


def psf(s):
    """(P, S, F) of a nonempty word s, exactly."""
    if not s:
        raise ValueError("empty word")
    pl = pl_all_substrings(s)
    n = len(s)
    P = max(pl[(0, k)] for k in range(1, n + 1))
    S = max(pl[(k, n)] for k in range(n))
    F = max(pl.values())
    return P, S, F


def extremal_factors(s):
    """Factors attaining F(s): list of (i, j, s[i:j])."""
    pl = pl_all_substrings(s)
    F = max(pl.values())
    return [(i, j, s[i:j]) for (i, j), v in sorted(pl.items()) if v == F]


# ----------------------------------------------------------------------
# PL table for all strings over a small alphabet, and trie census
# ----------------------------------------------------------------------

def _reverse_table(base, max_len):
    """rev[length][code] = code of the reversed string.

    Strings are encoded most-significant digit first in the given base;
    leading zeros are part of the string, so the length is kept apart.
    """
    rev = [[0]]
    for length in range(1, max_len + 1):
        prev = rev[length - 1]
        table = [0] * (base ** length)
        pow_hi = base ** (length - 1)
        for code in range(base ** length):
            hi, rest = divmod(code, pow_hi)
            table[code] = prev[rest] * base + hi
        rev.append(table)
    return rev


def pl_table(base, max_len):
    """pl[length][code] = PL of the length-digit base-`base` string.

    Built by increasing length: PL(u) = 1 + min PL(u[k:]) over
    palindromic prefixes u[:k] (k >= 1); the suffix u[k:] is the low
    (length-k) digits.  A prefix is a palindrome iff its code equals
    its reversal.
    """
    rev = _reverse_table(base, max_len)
    pl = [[0]]
    for length in range(1, max_len + 1):
        table = [0] * (base ** length)
        for code in range(base ** length):
            best = length
            # palindromic prefix of length k: top k digits
            for k in range(1, length + 1):
                shift = base ** (length - k)
                prefix = code // shift
                if rev[k][prefix] == prefix:
                    cand = 1 + pl[length - k][code % shift]
                    if cand < best:
                        best = cand
                        if best == 1:
                            break
            table[code] = best
        pl.append(table)
    return pl


def census(base, max_len, pl=None):
    """Exact census of all words of length 1..max_len over `base` letters.

    Walks the word trie depth-first.  Appending a letter creates exactly
    the suffixes of the new word as new factors, and one new prefix, so
    P and F update incrementally from the PL table:
        P_new = max(P_old, PL(word)),  F_new = max(F_old, max PL(suffix)).
    S is recorded too (max PL over suffixes of the full word).

    Returns a dict length -> Counter over (P, S, F).  For base 2 the
    complement symmetry is *not* folded in here: every word is counted,
    so totals are base**length (tests check this).
    """
    if pl is None:
        pl = pl_table(base, max_len)
    result = {length: Counter() for length in range(1, max_len + 1)}

    # stack entries: (code, length, P, F); code = whole word so far
    stack = [(d, 1, 1, 1) for d in range(base)]
    while stack:
        code, length, P, F = stack.pop()
        # S: max PL over suffixes = low digits of each length
        S = 1
        for k in range(1, length + 1):
            v = pl[k][code % (base ** k)]
            if v > S:
                S = v
        result[length][(P, S, F)] += 1
        if length == max_len:
            continue
        for d in range(base):
            new_code = code * base + d
            new_len = length + 1
            new_P = max(P, pl[new_len][new_code])
            new_F = F
            for k in range(1, new_len + 1):
                v = pl[k][new_code % (base ** k)]
                if v > new_F:
                    new_F = v
            stack.append((new_code, new_len, new_P, new_F))
    return result


def census_summary(counter):
    """Aggregate a (P, S, F) Counter into headline statistics."""
    total = sum(counter.values())
    max_p = max(p for p, s, f in counter)
    max_f = max(f for p, s, f in counter)
    max_gap = max(f - p for p, s, f in counter)          # F - P
    max_slack_used = max(f - (2 * p - 1) for p, s, f in counter)
    extremal = sum(c for (p, s, f), c in counter.items() if f == 2 * p - 1)
    f_eq_p = sum(c for (p, s, f), c in counter.items() if f == p)
    f_gt_max_ps = sum(c for (p, s, f), c in counter.items()
                      if f > max(p, s))
    return {
        "total": total,
        "max_p": max_p,
        "max_f": max_f,
        "max_f_minus_p": max_gap,
        "max_f_minus_2p_minus_1": max_slack_used,
        "extremal": extremal,
        "f_eq_p": f_eq_p,
        "f_gt_max_p_s": f_gt_max_ps,
    }


def shortest_extremal(base, max_len, pl=None):
    """Shortest word (per P) with F = 2P - 1, by increasing length.

    Returns dict P -> (length, word as digit string, count at that
    length).  Only lengths up to max_len are searched, so a missing P
    means "no extremal word of length <= max_len", nothing more.
    """
    if pl is None:
        pl = pl_table(base, max_len)
    found = {}
    # BFS by length over the trie, keeping (code, P, F)
    frontier = [(d, 1, 1) for d in range(base)]
    for length in range(1, max_len + 1):
        counts = Counter()
        examples = {}
        for code, P, F in frontier:
            if F == 2 * P - 1:
                counts[P] += 1
                examples.setdefault(P, code)
        for P, c in counts.items():
            if P not in found:
                word = format(examples[P], "0%db" % length) if base == 2 \
                    else _digits(examples[P], base, length)
                found[P] = (length, word, c)
        if length == max_len:
            break
        nxt = []
        for code, P, F in frontier:
            for d in range(base):
                new_code = code * base + d
                new_len = length + 1
                new_P = max(P, pl[new_len][new_code])
                new_F = F
                for k in range(1, new_len + 1):
                    v = pl[k][new_code % (base ** k)]
                    if v > new_F:
                        new_F = v
                nxt.append((new_code, new_P, new_F))
        frontier = nxt
    return found


def _digits(code, base, length):
    out = []
    for _ in range(length):
        code, d = divmod(code, base)
        out.append(str(d))
    return "".join(reversed(out))


# ----------------------------------------------------------------------
# Periodic words and heuristic extremal search
# ----------------------------------------------------------------------

def periodic_profile(pattern, max_len):
    """For prefixes of pattern^omega up to max_len: list of (length, P, F)
    at doubling-ish checkpoints.  F is computed exactly on each prefix
    (so it is F of that finite prefix, a lower bound for the infinite
    word's factor supremum)."""
    reps = max_len // len(pattern) + 1
    s = (pattern * reps)[:max_len]
    checkpoints = []
    length = len(pattern)
    while length <= max_len:
        P, S, F = psf(s[:length])
        checkpoints.append((length, P, F))
        length = length * 2 if length < 48 else length + 48
    if checkpoints[-1][0] != max_len:
        P, S, F = psf(s[:max_len])
        checkpoints.append((max_len, P, F))
    return checkpoints


def anneal_extremal(length, target_p, steps=20000, seed=1, restarts=1):
    """Simulated-annealing search for a binary word of given length with
    P >= target_p maximising F - 2P (extremal means F - 2P = -1).

    Returns (score, P, F, word) for the best word seen, where
    score = F - 2P - 3*max(0, target_p - P).
    """
    rng = random.Random(seed)
    best = None
    for _ in range(restarts):
        s = [rng.choice("01") for _ in range(length)]

        def score(word):
            P, S, F = psf(word)
            return F - 2 * P - 3 * max(0, target_p - P), P, F

        cur, P, F = score("".join(s))
        if best is None or cur > best[0]:
            best = (cur, P, F, "".join(s))
        for t in range(steps):
            i = rng.randrange(length)
            s[i] = "1" if s[i] == "0" else "0"
            sc, P, F = score("".join(s))
            temp = 0.05 * (1 - t / steps) + 0.001
            if sc >= cur or rng.random() < temp:
                cur = sc
                if sc > best[0]:
                    best = (sc, P, F, "".join(s))
            else:
                s[i] = "1" if s[i] == "0" else "0"
    return best


def random_word(length, base, rng):
    return "".join(str(rng.randrange(base)) for _ in range(length))


def extremal_construction(p):
    """Explicit binary extremal word with P = p, F = 2p - 1, for p >= 5.

    Found by scanning reversed-head + period-six-tail families; this is
    a reconstruction, not the paper's construction (only the abstract
    was read).  Two cases:

    - p even: u = prefix of (011010)^omega of length 6(p-1),
      w = reverse(u[:3(p-1)]) + u          (length 9(p-1)).
    - p odd:  u = prefix of (001101)^omega of length 6p-8,
      w = reverse(u)[:3p-2] + u           (length 9p-10).

    The head is a reversed chunk of the same period-six word, which
    keeps every prefix cheap (palindromic length <= p) while the tail
    u itself, as a factor, has palindromic length 2p-1.  Verified
    exactly for p = 5..24 in the benchmark; p = 2, 3, 4 extremal words
    are shorter and come from census / annealing instead.
    """
    if p < 5:
        raise ValueError("construction verified for p >= 5")
    if p % 2 == 0:
        k = p - 1
        u = ("011010" * k)[:6 * k]
        return u[:3 * k][::-1] + u
    u = ("001101" * (p + 2))[:6 * p - 8]
    return u[::-1][:3 * p - 2] + u
