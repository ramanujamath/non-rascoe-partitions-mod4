"""Supplementary check of Lemma 4.1 by exact vertical decomposition.

Congruences modulo four for non-Rascoe partitions -- Online Resource 1.

This program is independent of verify_original_certificate.py. It shares no
code with it and reconstructs the geometric configurations in a different way:

  * verify_original_certificate.py decides feasibility of each candidate
    label signature by Fourier--Motzkin elimination;
  * this program builds the arrangement of all label-defining lines in the
    (Y, Z) plane (x normalised to 1) and samples one exact rational point in
    every vertex, edge and open cell of its vertical decomposition.

Every label in the signature (10) of the manuscript is determined by the
signs of finitely many affine functions of (Y, Z). Within an open vertical
slab between consecutive critical abscissae no two non-vertical lines cross,
so the lines are totally ordered there; points on each line and between
consecutive lines represent every face meeting the slab. Faces on the
critical vertical lines are sampled in the same way. Hence the set of
signatures read off at the sample points is exactly the set of signatures
realised by positive rational triples. All arithmetic uses Fraction.

The program then evaluates both sides of identity (9) over every residue
class (x mod 20, y mod 200, z mod 20) with x^2 + 2yz = 1 (mod 40), every
realised signature compatible with the integral conditions (8), and both
bits g, reading the potentials from original_cone_stratified.json.

Run:  python3 verify_certificate_vertical.py
Requires only the Python standard library.
"""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json
import time

if not __debug__:
    raise SystemExit('Run without Python -O: this verifier uses assertions.')


# ---------------------------------------------------------------------------
# Triples are (x, y, z); all maps below are written out from Table 1 and
# Section 4 of the manuscript.

def jackson(t, branch):
    """Jackson's involution J on the given branch (Table 1)."""
    x, y, z = t
    if branch == 0:
        return (x - 2 * y, z + 2 * x - 2 * y, y)
    if branch == 1:
        return (2 * y - x, y, 2 * x - 2 * y + z)
    if branch == 2:
        return (3 * x - 2 * y + 2 * z, 2 * x - y + 2 * z, -2 * x + 2 * y - z)
    if branch == 3:
        return (-3 * x + 2 * y - 2 * z, -2 * x + 2 * y - z, 2 * x - y + 2 * z)
    return (x + 2 * z, z, -2 * x + y - 2 * z)


def swap(t):
    x, y, z = t
    return (x, z, y)


def a2(t):
    x, y, z = t
    return (x, Fraction(y) / 2, 2 * z)


def a5(t):
    x, y, z = t
    return (x, Fraction(y) / 5, 5 * z)


def ell(t):
    """The four boundary forms L0 < L1 < L2 < L3 of Section 4."""
    x, y, z = t
    return (x - 2 * y, 2 * x - 2 * y + z, 3 * x - 2 * y + 2 * z,
            4 * x - 2 * y + 4 * z)


def beta(t):
    """Refined branch: 5 + i if L_i(t) = 0, else the number of negative L_i."""
    values = ell(t)
    for i, v in enumerate(values):
        if v == 0:
            return 5 + i
    return sum(v < 0 for v in values)


def eta(t):
    return (beta(t), beta(a2(t)))


def signature(t):
    """The five refined labels (10): eta of t, Jt, St, A2 t, A5 t."""
    b = beta(t)
    return (eta(t), eta(jackson(t, b)), eta(swap(t)), eta(a2(t)), eta(a5(t)))


# ---------------------------------------------------------------------------
# Vertical decomposition of the line arrangement.

def affine(form):
    """Write a linear function of (x, y, z) at (1, Y, Z) as (c, a, b):
    value = c + a*Y + b*Z. The form is evaluated on basis vectors."""
    c = form((1, 0, 0))
    a = form((0, 1, 0))
    b = form((0, 0, 1))
    return (Fraction(c), Fraction(a), Fraction(b))


def linear_form(compose, index):
    """Linear map t -> L_index(compose(t)), as a callable on integer triples."""
    return lambda t: ell(compose(t))[index]


def branch_lines(branch):
    maps = [
        lambda t: t,
        a2,
        lambda t: jackson(t, branch),
        lambda t: a2(jackson(t, branch)),
        swap,
        lambda t: a2(swap(t)),
        lambda t: a2(a2(t)),
        a5,
        lambda t: a2(a5(t)),
    ]
    lines = {(Fraction(0), Fraction(1), Fraction(0)),   # Y = 0
             (Fraction(0), Fraction(0), Fraction(1))}   # Z = 0
    for m in maps:
        for i in range(4):
            c, a, b = affine(linear_form(m, i))
            if a == 0 and b == 0:
                continue
            # normalise so that equal lines coincide in the set
            lead = b if b != 0 else a
            lines.add((c / lead, a / lead, b / lead))
    return sorted(lines)


def samples_between(values, lower_open):
    """Exact sample points: every value, every midpoint, one beyond the
    largest, and one between lower_open and the smallest value."""
    vals = sorted(set(v for v in values if v > lower_open))
    out = list(vals)
    if vals:
        out.append((lower_open + vals[0]) / 2)
        out.extend((p + q) / 2 for p, q in zip(vals, vals[1:]))
        out.append(vals[-1] + 1)
    else:
        out.append(lower_open + 1)
    return out


def realised_signatures(branch):
    lines = branch_lines(branch)
    critical = []
    for i, (c1, a1, b1) in enumerate(lines):
        if b1 == 0:
            critical.append(-c1 / a1)
        for c2, a2_, b2 in lines[i + 1:]:
            det = a1 * b2 - a2_ * b1
            if det != 0:
                critical.append((-c1 * b2 + c2 * b1) / det)
    found = set()
    points = 0
    for Y in samples_between(critical, Fraction(0)):
        zs = [-(c + a * Y) / b for c, a, b in lines if b != 0]
        for Z in samples_between(zs, Fraction(0)):
            t = (Fraction(1), Y, Z)
            points += 1
            if beta(t) != branch:
                continue
            found.add(signature(t))
    return found, points


# ---------------------------------------------------------------------------
# The pointwise identity (9).

BIT_CHANGE_J = (1, 0, 0, 1, 1)          # Lemma 3.1
EQUALITY_LABELS_ALLOWED = (0, 1, 2, 3, 4, 5, 7)


def admissible(label, t):
    """Necessary integral conditions on a label of an integral triple."""
    first, second = label
    if first not in range(5) or second not in EQUALITY_LABELS_ALLOWED:
        return False
    x, y, z = t
    if second == 5 and (y - x) % 20:
        return False
    if second == 7 and (y - 3 * x - 4 * z) % 20:
        return False
    return True


def main():
    start = time.time()
    path = Path(__file__).with_name('original_cone_stratified.json')
    records = json.loads(path.read_text())
    table = set()
    for tag, label, residue, g in records:
        key = (tag, tuple(label), tuple(residue), g)
        assert key not in table, 'repeated record'
        assert tag in 'JSTV' and g in (0, 1)
        assert label[0] in range(5) and label[1] in EQUALITY_LABELS_ALLOWED
        assert all(r in range(20) for r in residue)
        table.add(key)
    assert len(table) == 5485, len(table)

    def f(tag, label, t, g):
        return int((tag, label, tuple(int(v) % 20 for v in t), g) in table)

    signatures = []
    total_points = 0
    for branch in range(5):
        found, points = realised_signatures(branch)
        total_points += points
        signatures.extend(sorted(found))
    with_equality = sum(any(v >= 5 for lab in s for v in lab)
                        for s in signatures)
    print(f'Vertical decomposition: {total_points} exact sample points, '
          f'{len(signatures)} signatures ({len(signatures) - with_equality} '
          f'without and {with_equality} with an equality label).', flush=True)
    assert len(signatures) == 263 and with_equality == 171

    checks = boundary_checks = 0
    for x, y, z in product(range(20), range(200), range(20)):
        if (x * x + 2 * y * z) % 40 != 1:
            continue
        t = (x, y, z)
        st = swap(t)
        for sig in signatures:
            lab_t, lab_j, lab_s, lab_2, lab_5 = sig
            branch = lab_t[0]
            jt = jackson(t, branch)
            if not (admissible(lab_t, t) and admissible(lab_j, jt)
                    and admissible(lab_s, st)):
                continue
            pre2 = (x, y // 2, 2 * z)     # A2 t, used only when 2 | y
            pre5 = (x, y // 5, 5 * z)     # A5 t, used only when 5 | y
            if y % 2 == 0 and not admissible(lab_2, pre2):
                continue
            if y % 5 == 0 and not admissible(lab_5, pre5):
                continue
            target = int(branch == 0 and y % 5 == 0 and z % 4 == 0)
            for g in (0, 1):
                total = f('J', lab_t, t, g)
                total ^= f('J', lab_j, jt, g ^ BIT_CHANGE_J[branch])
                total ^= f('S', lab_t, t, g) ^ f('S', lab_s, st, g ^ 1)
                if z % 2 == 0:
                    total ^= f('T', lab_t, t, g)
                if y % 2 == 0:
                    total ^= f('T', lab_2, pre2, g ^ 1)
                if z % 5 == 0:
                    total ^= f('V', lab_t, t, g)
                if y % 5 == 0:
                    total ^= f('V', lab_5, pre5, g)
                assert total == target, (t, sig, g)
                checks += 1
                if any(v >= 5 for lab in sig for v in lab):
                    boundary_checks += 1
    print(f'Verified {checks} pointwise identities; {boundary_checks} with an '
          f'equality label; {len(table)} certificate records; '
          f'{time.time() - start:.2f} seconds.')
    assert (checks, boundary_checks) == (1156160, 272960)


if __name__ == '__main__':
    main()
