"""Exact finite checks for ribbon immanants. Run with python -B verify.py.

Only the Python standard library is used. Tuples encode permutations on
0,...,n-1. Polynomial coefficients are stored in ascending degree.
A path letter H is an east step and V is a north step.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product


@cache
def group(n):
    return tuple(permutations(range(n)))


@cache
def length(w):
    return sum(x > y for j, y in enumerate(w) for x in w[:j])


def swap(w, i):
    return w[:i] + (w[i + 1], w[i]) + w[i + 2:]


def complement(w):
    return tuple(len(w) - 1 - j for j in w)


@cache
def upper(w):
    return tuple(sum(x >= j for x in w[:i + 1])
                 for i in range(len(w)) for j in range(len(w)))


@cache
def ranks(w):
    return tuple(sum(x <= i for x in w[:j + 1])
                 for i in range(len(w)) for j in range(len(w)))


@cache
def le(u, w):
    return all(a <= b for a, b in zip(upper(u), upper(w)))


def poly(terms):
    """Add triples (coefficient tuple, degree shift, multiplier)."""
    out = Counter()
    for p, shift, factor in terms:
        for k, a in enumerate(p):
            out[k + shift] += factor * a
    top = max((i for i in out if out[i]), default=-1)
    return tuple(out[i] for i in range(top + 1))


def descents(w):
    return [i for i in range(len(w) - 1) if w[i] > w[i + 1]]


def r_step(u, w, i):
    a, b = swap(u, i), swap(w, i)
    if u[i] > u[i + 1]:
        return r_poly(a, b)
    return poly([(r_poly(a, b), 1, 1), (r_poly(u, b), 1, 1),
                 (r_poly(u, b), 0, -1)])


@cache
def r_poly(u, w):
    if not le(u, w):
        return ()
    return (1,) if u == w else r_step(u, w, descents(w)[0])


def kl_step(u, w, i):
    a, b = swap(u, i), swap(w, i)
    c = int(u[i] > u[i + 1])
    terms = [(kl(a, b), 1 - c, 1), (kl(u, b), c, 1)]
    for z in group(len(w)):
        d = length(b) - length(z)
        if d <= 0 or not d % 2 or z[i] < z[i + 1]:
            continue
        if le(u, z) and le(z, b):
            p = kl(z, b)
            if d // 2 < len(p):
                terms.append((kl(u, z), (d + 1) // 2, -p[d // 2]))
    return poly(terms)


@cache
def kl(u, w):
    if not le(u, w):
        return ()
    if u == w:
        return (1,)
    p = kl_step(u, w, descents(w)[0])
    assert p[0] == 1 and min(p) >= 0
    assert 2 * (len(p) - 1) < length(w) - length(u)
    return p


@cache
def signed_inverse(v, w):
    p = kl(complement(w), complement(v))
    assert bool(p) == le(v, w)
    if not p:
        return 0
    d = length(w) - length(v)
    assert d >= 0
    return (-1) ** d * sum(p)


def check_permutations():
    pairs = recurrences = supported = 0
    for n in range(6):
        for u, w in product(group(n), repeat=2):
            pairs += 1
            assert le(u, w) == all(a >= b for a, b in zip(ranks(u), ranks(w)))
            assert le(u, w) == le(complement(w), complement(u))
            assert kl(u, w) == kl(complement(u)[::-1], complement(w)[::-1])
            if n > 4:
                continue
            recurrences += 1
            assert sum(signed_inverse(u, z) * sum(kl(z, w))
                       for z in group(n)) == int(u == w)
            for i in descents(w):
                assert r_poly(u, w) == r_step(u, w, i)
                assert kl(u, w) == kl_step(u, w, i)
            if not le(u, w):
                assert not kl(u, w) and not r_poly(u, w)
                continue
            supported += 1
            d = length(w) - length(u)
            if u == w:
                assert r_poly(u, w) == kl(u, w) == (1,)
            # q^d P(u,w)(q^-1) = sum_z R(u,z) P(z,w).
            lhs = poly([((a,), d - i, 1) for i, a in enumerate(kl(u, w))])
            rhs = poly((kl(z, w), i, a) for z in group(n)
                       for i, a in enumerate(r_poly(u, z)))
            assert lhs == rhs
    assert kl((0, 1, 2, 3), (2, 3, 0, 1)) == (1, 1)
    print(f"Bruhat ranks and simultaneous reversal through S5: {pairs} pairs")
    print(f"R, KL and signed inverse through S4: {recurrences} pairs, "
          f"{supported} supported")


def arrows(word):
    return [(t + 1, t) if step == "H" else (t, t + 1)
            for t, step in enumerate(word)]


def start_order(word):
    order = [0]
    for t, step in enumerate(word, 1):
        order.insert(0 if step == "H" else len(order), t)
    return order


def intervals(word):
    return [(a, b) for b in range(1, len(word) + 2) for a in range(b)]


@cache
def hom_ext(word, source, target):
    """Kernel and cokernel of the arrow differential, including zero rows."""
    a, b = source
    c, d = target
    common = range(max(a, c), min(b, d))
    matrix = [[int(i == t) - int(i == u) for i in common]
              for t, u in arrows(word) if a <= t < b and c <= u < d]
    rank = 0
    for j in range(len(common)):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        sign = matrix[rank][j]
        assert abs(sign) == 1
        for i in range(rank + 1, len(matrix)):
            scale = sign * matrix[i][j]
            matrix[i] = [x - scale * y for x, y in zip(matrix[i], matrix[rank])]
        rank += 1
    return len(common) - rank, len(matrix) - rank


def check_intervals():
    words = pairs = 0
    for size in range(1, 6):
        for letters in product("HV", repeat=size):
            word = "".join(letters)
            words += 1
            order = start_order(word)
            for source, target in product(intervals(word), repeat=2):
                pairs += 1
                h, e = hom_ext(word, source, target)
                assert h in (0, 1) and e in (0, 1)
                if e:
                    assert order.index(source[0]) < order.index(target[0])
                # A homomorphism on a nonempty intersection has one scalar.
                a, b = source
                c, d = target
                survives = max(a, c) < min(b, d) and all(
                    (c <= t < d) == (a <= u < b)
                    for t, u in arrows(word) if a <= t < b and c <= u < d)
                assert h == int(survives)
    assert (words, pairs) == (62, 18674)
    print(f"Interval Hom/Ext: {pairs} ordered pairs in {words} orientation words")


@cache
def partitions(size, cap=None):
    if not size:
        return ((),)
    cap = size if cap is None else min(size, cap)
    return tuple((i,) + tail for i in range(cap, 0, -1)
                 for tail in partitions(size - i, i))


@cache
def horizontal(shape, k):
    """All shapes obtained by adding a horizontal strip of size k."""
    return tuple(mu for mu in partitions(sum(shape) + k)
                 if len(mu) <= len(shape) + 1 and len(mu) >= len(shape)
                 and all(mu[i] >= x >= (mu + (0,))[i + 1]
                         for i, x in enumerate(shape)))


@cache
def complete_product(sizes):
    if not sizes:
        return {(): 1}
    out = Counter()
    for shape, coeff in complete_product(sizes[:-1]).items():
        for mu in horizontal(shape, sizes[-1]):
            out[mu] += coeff
    return dict(out)


def add(out, terms, scale):
    for key, value in terms.items():
        out[key] += scale * value


@cache
def ribbon_product(words):
    """Inclusion-exclusion on the required strict descents, then Pieri."""
    sizes = Counter({(): 1})
    for word in words:
        cuts = [i + 1 for i, step in enumerate(word) if step == "V"]
        new = Counter()
        for keep in product((False, True), repeat=len(cuts)):
            ends = [0] + [i for i, k in zip(cuts, keep) if k] + [len(word) + 1]
            blocks = tuple(b - a for a, b in zip(ends, ends[1:]))
            sign = (-1) ** (len(cuts) - sum(keep))
            for old, coeff in sizes.items():
                new[tuple(sorted(old + blocks))] += sign * coeff
        sizes = new
    schur = Counter()
    for shape, coeff in sizes.items():
        add(schur, complete_product(shape), coeff)
    assert all(x >= 0 for x in schur.values())
    return {p: a for p, a in schur.items() if a}


def check_tableaux():
    assert ribbon_product(()) == {(): 1}
    assert ribbon_product(("V",)) == {(1, 1): 1}
    assert ribbon_product(("H",)) == {(2,): 1}
    # Compare with literal row/column tests on a three-letter alphabet.
    for n in range(6):
        for letters in product("HV", repeat=n):
            word = "".join(letters)
            cells = [(0, 0)]
            for step in letters:
                r, c = cells[-1]
                cells.append((r - (step == "V"), c + (step == "H")))
            counts = Counter()
            for values in product(range(3), repeat=n + 1):
                if all((r != s or c >= d or x <= y)
                       and (c != d or r >= s or x < y)
                       for (r, c), x in zip(cells, values)
                       for (s, d), y in zip(cells, values)):
                    counts[tuple(values.count(i) for i in range(3))] += 1
            expansion = ribbon_product((word,))
            for i in range(n + 2):
                for j in range(n + 2 - i):
                    weight = i, j, n + 1 - i - j
                    kostka = complete_product(tuple(sorted(x for x in weight if x)))
                    assert counts[weight] == sum(a * kostka.get(p, 0)
                                                 for p, a in expansion.items())
    print("Literal three-letter tableaux: 63 ribbons of sizes 1 through 6")


def configurations():
    """Every compatible diagram pair in a 3 by 4 box within the stated bounds."""
    diagrams = [p for p in product(range(5), repeat=3) if p[0] >= p[1] >= p[2]]
    for outer, inner in product(diagrams, repeat=2):
        if any(a < b for a, b in zip(outer, inner)):
            continue
        cells = [(r, col - r) for r in range(3)
                 for col in range(inner[r], outer[r])]
        if not 1 <= len(cells) <= 10:
            continue
        first = min(t for r, t in cells)
        span = max(t for r, t in cells) - first
        for letters in product("HV", repeat=span):
            word = "".join(letters)
            copies = defaultdict(list)
            for r, t in cells:
                copies[r + word[:t - first].count("V")].append(t - first)
            if len(copies) > 5:
                continue
            groups = [copies[k] for k in sorted(copies)]
            if all(max(g) - min(g) + 1 == len(g) for g in groups):
                yield word, tuple(map(min, groups)), tuple(max(g) + 1 for g in groups)


def matchings(starts, ends):
    return {w: tuple(sorted((starts[j], ends[i]) for i, j in enumerate(w)
                           if starts[j] < ends[i]))
            for w in group(len(starts))
            if all(starts[j] <= ends[i] for i, j in enumerate(w))}


def immanant(v, products):
    out = Counter()
    for w, schur in products.items():
        add(out, schur, signed_inverse(v, w))
    return {p: a for p, a in out.items() if a}


def check_geometry(word, starts, ends, matches):
    n = len(starts)
    assert len(set(starts)) == len(set(ends)) == n
    assert len(matches) == len(set(matches.values()))
    dims = tuple(sum(a <= t < b for a, b in zip(starts, ends))
                 for t in range(len(word) + 1))
    tests = intervals(word)
    homs = {}
    dimensions = set()
    for w, summands in matches.items():
        assert all(sum(a <= t < b for a, b in summands) == d
                   for t, d in enumerate(dims))
        for t in range(1, len(dims)):
            rank = sum(a < t < b for a, b in summands)
            empty = any(starts[j] == ends[i] == t for i, j in enumerate(w))
            assert dims[t] - rank == starts.count(t) - empty
            assert dims[t - 1] - rank == ends.count(t) - empty
            defect = min(dims[t - 1], dims[t]) - rank
            assert 0 <= defect <= int(t in starts and t in ends)
        dimensions.add(length(w) + sum(hom_ext(word, a, b)[0]
                                       for a, b in product(summands, repeat=2)))
        homs[w] = tuple(sum(hom_ext(word, a, b)[0] for b in summands)
                        for a in tests)
    assert len(dimensions) == 1
    for u, w in product(matches, repeat=2):
        assert le(u, w) == all(a >= b for a, b in zip(homs[u], homs[w]))
    return dims


def adapted_type(word, summands):
    """Add intervals in start order, heads before tails within each block."""
    order = start_order(word)
    result = []
    for a, b in sorted(summands, key=lambda s: order.index(s[0])):
        pending = set(range(a, b))
        while pending:
            v = min(pending - {t for t, u in arrows(word) if u in pending})
            result.append(v)
            pending.remove(v)
    return tuple(result)


@cache
def flag_count(steps, summands):
    """Coordinate flags for a leftward path are shuffles of increasing words."""
    if not steps:
        return int(not summands)
    total = 0
    for i, (a, b) in enumerate(summands):
        if a == steps[0]:
            tail = ((a + 1, b),) if b > a + 1 else ()
            remaining = summands[:i] + tail + summands[i + 1:]
            total += flag_count(steps[1:], tuple(sorted(remaining)))
    return total


@cache
def orbit_targets(contents):
    """Maximal double-coset representatives and their Jacobi-Trudi immanants."""
    matches = matchings(contents, tuple(t + 1 for t in contents))
    classes = defaultdict(list)
    products = {}
    for w, summands in matches.items():
        classes[summands].append(w)
        products[w] = complete_product(tuple(sorted(b - a for a, b in summands)))
    reps = {}
    for summands, words in classes.items():
        z = max(words, key=length)
        assert all(le(x, z) for x in words)
        reps[z] = summands
    values = {z: immanant(z, products) for z in reps}
    for x in matches:
        recombined = Counter()
        for z, expansion in values.items():
            add(recombined, expansion, sum(kl(x, z)))
        assert recombined == Counter(products[x])
    return reps, values


@cache
def positive_labels(steps, contents):
    reps, _ = orbit_targets(contents)
    coeff = {}
    for x in sorted(reps, key=length, reverse=True):
        coeff[x] = flag_count(steps, reps[x]) - sum(
            a * sum(kl(x, z)) for z, a in coeff.items())
        assert coeff[x] >= 0
    return {z for z, value in coeff.items() if value}


def check_transfer(word, matches, contents, expansions):
    """Recover the predicted target from flag counts, then compare Schur data."""
    _, values = orbit_targets(contents)
    targets = set()
    # Smaller source labels can lie outside the open set.
    full = all_splittings(contents)
    incidence = defaultdict(list)
    for summands in full:
        flag = adapted_type(word, summands)
        for z in positive_labels(flag, contents):
            incidence[z].append(summands)
    # The least orbit has the smallest dimension, hence largest End.
    end_dimension = {s: sum(hom_ext(word, a, b)[0] for a, b in product(s, repeat=2))
                     for s in full}
    for z, choices in incidence.items():
        best = max(choices, key=end_dimension.get)
        assert sum(end_dimension[s] == end_dimension[best] for s in choices) == 1
        targets.add(best)
        for w, summands in matches.items():
            if best == summands:
                assert expansions[w] == values[z]
    assert len(targets) == len(values) and targets == set(full)
    assert set(matches.values()) <= targets and set(matches) == set(expansions)


@cache
def all_splittings(contents):
    """Independently split the dimension vector into intervals with multiplicity."""
    if not contents:
        return ((),)
    a = min(contents)
    answers = set()
    remaining = list(contents)
    for end in range(a, max(contents) + 1):
        if end not in remaining:
            break
        remaining.remove(end)
        for rest in all_splittings(tuple(remaining)):
            answers.add(tuple(sorted(((a, end + 1),) + rest)))
    return tuple(sorted(answers))


def check_shapes():
    seen = set()
    raw = gaps = feasible = infeasible = empty = transferred = simultaneous = 0
    for data in configurations():
        raw += 1
        if data in seen:
            continue
        seen.add(data)
        word, starts, ends = data
        matches = matchings(starts, ends)
        dims = check_geometry(word, starts, ends, matches)
        gaps += int(0 in dims)
        simultaneous += int(bool(set(starts) & set(ends)))
        contents = tuple(t for t in reversed(range(len(dims))) for _ in range(dims[t]))
        products = {w: ribbon_product(tuple(sorted(word[a:b - 1] for a, b in summands)))
                    for w, summands in matches.items()}
        expansions = {}
        for v in group(len(starts)):
            ans = immanant(v, products)
            if v not in matches:
                assert not any(le(v, w) for w in matches) and not ans
                infeasible += 1
            else:
                feasible += 1
                empty += int(len(matches[v]) < len(v))
                assert all(a > 0 and sum(p) == len(contents) for p, a in ans.items())
                expansions[v] = ans
        if len(contents) <= 5:
            check_transfer(word, matches, contents, expansions)
            transferred += len(matches)
    assert (raw, len(seen), feasible, empty, gaps) == (2684, 1493, 5391, 2114, 478)
    print(f"3 by 4 box, 1 to 10 cells, at most 5 copies: {raw} inputs, "
          f"{len(seen)} distinct after translation")
    print(f"With a content gap: {gaps}, with a simultaneous cut: {simultaneous}")
    print(f"Exact Schur expansions: {feasible} feasible ({empty} with empty intervals), "
          f"{infeasible} infeasible and zero")
    print(f"Transfer by flag counts for at most 5 cells: {transferred} matches")


def main():
    if not __debug__:
        raise SystemExit("Please run with Python assertions enabled.")
    check_permutations()
    check_intervals()
    check_tableaux()
    assert immanant((), {(): ribbon_product(())}) == {(): 1}
    check_shapes()
    # The square with steps H,V from Example 1.2, translated by one content.
    _, square = orbit_targets((2, 1, 1, 0))
    assert square[(2, 3, 0, 1)] == {(2, 2): 1}
    assert square[(0, 3, 2, 1)] == ribbon_product(("H", "V"))
    # This nested endpoint order does not come from compatible horizontal copies.
    invalid = {(0, 1): complete_product((1, 3)), (1, 0): complete_product((2, 2))}
    assert immanant((0, 1), invalid) == {(2, 2): -1}
    print("Empty determinant = 1. Invalid endpoint control = -s_(2,2).")
    print("PASS")


if __name__ == "__main__":
    main()
