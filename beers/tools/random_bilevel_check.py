#!/usr/bin/env python3
"""Small random bilevel instances, scored against an exact brute force.

The tool generates tiny bilevel instances from a seed, computes their exact
optimistic optimum, runs a `beers` binary on each instance under one or more
arms and scores every answer. It uses the Python standard library only; all
reference arithmetic is exact (`fractions.Fraction`).

Commands:

  run        generate a panel, run the solver on it and score it
             (exit status 1 on any wrong answer or crash)
  generate   write a panel's instances (.mps, .aux) and references (.ref)
  reference  print the exact reference of existing .mps/.aux instances

Examples:

  random_bilevel_check.py run --beers build/bin/beers --panel suite -j 6
  random_bilevel_check.py run --beers build/bin/beers --panel release -j 6 \\
      --results release-panel.tsv
  random_bilevel_check.py run --beers build/bin/beers --shapes ub,tall \\
      --seeds 1-200 --arms mip-lp,lp-lp
  random_bilevel_check.py generate --shapes coup --seeds 11061 --out /tmp/x
  random_bilevel_check.py reference /tmp/x/coup11061

The model, the reference and the scoring rules are described in
beers/docs/random_bilevel_check.md.
"""

import argparse
import collections
import concurrent.futures
import itertools
import math
import os
import random
import subprocess
import sys
import tempfile
from fractions import Fraction

# ---------------------------------------------------------------------------
# Instance generation
#
# An instance is a dict:
#   nx, ny        number of leader (x) and follower (y) columns
#   xcont         leader columns continuous (else integer)
#   xub           common upper bound of the leader columns (lower bound 0)
#   cx, cy        leader objective (minimized)
#   d             follower objective (maximized)
#   lrows         leader rows over x only: (coefficients, rhs), sense <=
#   frows         follower rows: (C, D, rhs, sense), C x + D y sense rhs
#   crows         coupling rows, leader rows with follower columns:
#                 (F, E, g), F x + E y <= g
#   ylb, yub      follower bounds (yub entries may be None = +inf)
#
# Each shape draws from its own random stream seeded from (shape, seed), so a
# given (shape, seed) always yields the same instance. The random calls of
# every shape are kept in a fixed order: changing that order changes every
# instance of the shape and invalidates recorded findings.
# ---------------------------------------------------------------------------


def _shape_bin(seed):
    """6 binary leaders, 5 followers, 4 follower <= rows, one budget row."""
    rnd = random.Random(seed)
    nx, ny, nr = 6, 5, 4
    inst = dict(nx=nx, ny=ny, xcont=False, xub=1)
    inst['cx'] = [rnd.randint(-5, 5) for _ in range(nx)]
    inst['cy'] = [rnd.randint(-6, 6) for _ in range(ny)]
    inst['d'] = [rnd.randint(0, 6) for _ in range(ny)]
    inst['lrows'] = [([1] * nx, rnd.choice([1, 1, 2, 3]))]
    frows = []
    for _ in range(nr):
        C = [0] * nx
        for _ in range(rnd.randint(0, 2)):
            C[rnd.randrange(nx)] = rnd.choice([-1, 1]) * rnd.randint(1, 6)
        D = [0] * ny
        for _ in range(rnd.randint(1, 3)):
            D[rnd.randrange(ny)] = rnd.randint(1, 5)
        if not any(D):
            D[rnd.randrange(ny)] = 1
        frows.append((C, D, rnd.randint(1, 9), 'L'))
    inst['frows'] = frows
    inst['yub'] = [rnd.choice([None, None, None, rnd.randint(1, 8)])
                   for _ in range(ny)]
    inst['ylb'] = [0] * ny
    inst['crows'] = []
    return inst


def _coupling_rows(rnd, nx, ny):
    crows = []
    for _ in range(rnd.randint(1, 2)):
        Fr = [0] * nx
        for _ in range(rnd.randint(0, 2)):
            Fr[rnd.randrange(nx)] = rnd.choice([-1, 1]) * rnd.randint(1, 4)
        E = [0] * ny
        for _ in range(rnd.randint(1, 2)):
            E[rnd.randrange(ny)] = rnd.choice([-1, 1]) * rnd.randint(1, 4)
        crows.append((Fr, E, rnd.randint(0, 10)))
    return crows


def _shape_mixed(seed, shape):
    """Shapes mix, lb, ub, tall, coup and cont.

    Every instance may have follower equality and >= rows, finite follower
    upper bounds, binary or {0,1,2} leaders, a degenerate follower (zero
    objective entries, duplicate rows, zero right-hand sides) and coupling
    rows. The shape raises one of these features:
      lb    nonzero follower lower bounds
      ub    most follower columns bounded above
      tall  more follower rows than follower columns
      coup  always coupling rows
      cont  continuous leaders (no brute force)
    """
    rnd = random.Random(seed * 7919 + sum(map(ord, shape)))
    xcont = (shape == 'cont')
    nx = rnd.randint(3, 6)
    ny = rnd.randint(3, 6)
    nr = rnd.randint(2, 4) if shape != 'tall' else rnd.randint(ny + 1, ny + 4)
    inst = dict(nx=nx, ny=ny, xcont=xcont)
    inst['xub'] = 1 if (xcont or rnd.random() < 0.6) else 2
    if xcont:
        inst['xub'] = rnd.choice([1, 3])
    inst['cx'] = [rnd.randint(-5, 5) for _ in range(nx)]
    inst['cy'] = [rnd.randint(-6, 6) for _ in range(ny)]
    degen = rnd.random() < 0.35
    inst['d'] = [rnd.choice([0, 0, 1, 2, 3]) if degen else rnd.randint(0, 6)
                 for _ in range(ny)]
    inst['lrows'] = [([1] * nx, rnd.choice([1, 2, 3, nx]))]
    frows = []
    for _ in range(nr):
        C = [0] * nx
        for _ in range(rnd.randint(0, 3)):
            C[rnd.randrange(nx)] = rnd.choice([-1, 1]) * rnd.randint(1, 6)
        D = [0] * ny
        for _ in range(rnd.randint(1, 3)):
            D[rnd.randrange(ny)] = rnd.choice([1, 1, 1, -1]) * rnd.randint(1, 5)
        if not any(D):
            D[rnd.randrange(ny)] = 1
        u = rnd.random()
        sense = 'E' if u < 0.25 else ('G' if u < 0.4 else 'L')
        rhs = rnd.randint(-2, 9) if sense != 'L' else rnd.randint(0, 9)
        if degen and rnd.random() < 0.3:
            rhs = 0
        frows.append((C, D, rhs, sense))
        if degen and rnd.random() < 0.25:
            frows.append((list(C), list(D), rhs, sense))  # duplicate row
    inst['frows'] = frows
    pub = 0.75 if shape in ('ub', 'tall') else 0.35
    inst['yub'] = [rnd.randint(1, 8) if rnd.random() < pub else None
                   for _ in range(ny)]
    inst['ylb'] = [0] * ny
    if shape == 'lb':
        for j in range(ny):
            if rnd.random() < 0.4:
                inst['ylb'][j] = rnd.choice([-3, -1, 1, 2])
                if inst['yub'][j] is not None and inst['yub'][j] < inst['ylb'][j]:
                    inst['yub'][j] = inst['ylb'][j] + rnd.randint(0, 4)
    inst['crows'] = []
    if shape in ('coup', 'cont') or rnd.random() < 0.3:
        inst['crows'] = _coupling_rows(rnd, nx, ny)
    return inst


def _random_frows(rnd, nx, ny, nr, peq, pg, xmult=None, maxd=3):
    frows = []
    for _ in range(nr):
        C = [0] * nx
        for _ in range(rnd.randint(0, 3)):
            v = rnd.randint(1, 6)
            if xmult:
                v = rnd.choice(xmult) * rnd.randint(1, 3)
            C[rnd.randrange(nx)] = rnd.choice([-1, 1]) * v
        D = [0] * ny
        for _ in range(rnd.randint(1, maxd)):
            D[rnd.randrange(ny)] = rnd.choice([1, 1, 1, -1]) * rnd.randint(1, 5)
        if not any(D):
            D[rnd.randrange(ny)] = 1
        u = rnd.random()
        sense = 'E' if u < peq else ('G' if u < peq + pg else 'L')
        rhs = rnd.randint(-2, 9) if sense != 'L' else rnd.randint(0, 9)
        frows.append((C, D, rhs, sense))
    return frows


def _shape_targeted(seed, shape):
    """Shapes feq, irow, fix, stat and big.

      feq   mostly follower equality rows (free follower duals), often a
            follower objective that is zero on most columns
      irow  follower rows whose follower part presolve removes (columns
            fixed or bounded at 0), leaving an all-integer leader row with
            coefficients sharing a factor and a right-hand side off that
            factor
      fix   follower columns fixed by equal bounds inside equations whose
            leader coefficient spans the follower range exactly
      stat  follower columns in many equality rows (several free duals on
            one stationarity row)
      big   up to 7 leaders and 8 followers, some follower columns fixed
    """
    rnd = random.Random(seed * 104729 + sum(map(ord, shape)) * 31)
    if shape == 'big':
        nx, ny = rnd.randint(5, 7), rnd.randint(5, 8)
    else:
        nx, ny = rnd.randint(3, 6), rnd.randint(3, 6)
    inst = dict(nx=nx, ny=ny, xcont=False)
    inst['xub'] = 1 if rnd.random() < 0.7 else 2
    inst['cx'] = [rnd.randint(-5, 5) for _ in range(nx)]
    inst['cy'] = [rnd.randint(-6, 6) for _ in range(ny)]
    degen = rnd.random() < 0.5
    inst['d'] = [rnd.choice([0, 0, 1, 2, 3]) if degen else rnd.randint(0, 6)
                 for _ in range(ny)]
    inst['lrows'] = [([1] * nx, rnd.choice([1, 2, 3, nx]))]
    inst['yub'] = [rnd.randint(1, 8) if rnd.random() < 0.6 else None
                   for _ in range(ny)]
    inst['ylb'] = [0] * ny
    inst['crows'] = []
    if rnd.random() < 0.4:
        inst['crows'] = _coupling_rows(rnd, nx, ny)
    ylb, yub = inst['ylb'], inst['yub']
    if shape == 'feq':
        inst['frows'] = _random_frows(rnd, nx, ny, rnd.randint(2, 5), 0.7, 0.1)
        if rnd.random() < 0.5:
            inst['d'] = [rnd.choice([0, 0, 0, 1]) for _ in range(ny)]
    elif shape == 'irow':
        frows = []
        for (C, D, rhs, s) in _random_frows(rnd, nx, ny, rnd.randint(2, 4),
                                            0.2, 0.15, xmult=[2, 3, 6]):
            if rnd.random() < 0.6 and any(C):
                rhs = rnd.choice([-1, 1, -3, 5, 7, 1, -5])
                if s == 'L' and rhs < 0 and rnd.random() < 0.5:
                    rhs = -rhs
                for j in range(ny):
                    if D[j] and rnd.random() < 0.7:
                        r = rnd.random()
                        if r < 0.4:
                            yub[j] = 0
                        elif r < 0.7:
                            v = rnd.randint(0, 3)
                            ylb[j] = v
                            yub[j] = v
            frows.append((C, D, rhs, s))
        inst['frows'] = frows
    elif shape == 'fix':
        frows = _random_frows(rnd, nx, ny, rnd.randint(1, 3), 0.3, 0.2)
        # Equations D y + C_b x_b = centre whose binary term spans the
        # follower range; the ranges come partly from implied bounds of
        # doubleton rows y_j + y_k <= t_j + lb_k with y_k often fixed.
        for _ in range(rnd.randint(1, 2)):
            D = [0] * ny
            js = rnd.sample(range(ny), rnd.randint(2, min(4, ny)))
            lo, hi = {}, {}
            for j in js:
                D[j] = rnd.choice([1, 1, 2, -1, 3])
                t = rnd.randint(1, 4)
                if rnd.random() < 0.5 and ny > len(js):
                    k = rnd.choice([q for q in range(ny) if q not in js])
                    if rnd.random() < 0.6:
                        v = rnd.randint(0, 2)
                        ylb[k] = v
                        yub[k] = v
                    Dd = [0] * ny
                    Dd[j] = 1
                    Dd[k] = 1
                    frows.append(([0] * nx, Dd, t + ylb[k], 'L'))
                    yub[j] = rnd.choice([None, t + rnd.randint(1, 3)])
                else:
                    yub[j] = t
                if yub[j] is not None and rnd.random() < 0.2:
                    ylb[j] = yub[j] = min(t, yub[j])
                    t = yub[j]
                lo[j], hi[j] = ylb[j], t
            m = sum(min(D[j] * lo[j], D[j] * hi[j]) for j in js)
            R = sum(abs(D[j]) * (hi[j] - lo[j]) for j in js)
            if R == 0:
                continue
            C = [0] * nx
            b = rnd.randrange(nx)
            C[b] = rnd.choice([-1, 1]) * R
            frows.append((C, D, m + R if C[b] > 0 else m, 'E'))
        inst['frows'] = frows
        inst['xub'] = 1
    elif shape == 'stat':
        inst['frows'] = _random_frows(rnd, nx, ny, rnd.randint(3, 6), 0.6, 0.1,
                                      maxd=ny)
        if rnd.random() < 0.5:
            inst['d'] = [rnd.choice([0, 0, 1]) for _ in range(ny)]
    else:  # big
        inst['frows'] = _random_frows(rnd, nx, ny, rnd.randint(3, 7), 0.4, 0.15)
        if rnd.random() < 0.3:
            for j in range(ny):
                if rnd.random() < 0.2:
                    v = rnd.randint(0, 2)
                    ylb[j] = v
                    yub[j] = v
    for j in range(ny):
        if yub[j] is not None and yub[j] < ylb[j]:
            yub[j] = ylb[j]
    return inst


SHAPES = {
    'bin': _shape_bin,
    'mix': lambda s: _shape_mixed(s, 'mix'),
    'lb': lambda s: _shape_mixed(s, 'lb'),
    'ub': lambda s: _shape_mixed(s, 'ub'),
    'tall': lambda s: _shape_mixed(s, 'tall'),
    'coup': lambda s: _shape_mixed(s, 'coup'),
    'cont': lambda s: _shape_mixed(s, 'cont'),
    'feq': lambda s: _shape_targeted(s, 'feq'),
    'irow': lambda s: _shape_targeted(s, 'irow'),
    'fix': lambda s: _shape_targeted(s, 'fix'),
    'stat': lambda s: _shape_targeted(s, 'stat'),
    'big': lambda s: _shape_targeted(s, 'big'),
}


def instance_name(shape, seed):
    return '%s%05d' % (shape, seed)


def parse_instance_name(name):
    """'ub02606' -> ('ub', 2606)."""
    shape = name.rstrip('0123456789')
    if shape not in SHAPES or shape == name:
        raise ValueError('not an instance name: %s' % name)
    return shape, int(name[len(shape):])


def write_instance(inst, name, outdir):
    """Write NAME.mps and NAME.aux (the BOBILib format) into outdir."""
    nx, ny = inst['nx'], inst['ny']
    xs = ['x%d' % i for i in range(nx)]
    ys = ['y%d' % j for j in range(ny)]
    fr = ['f%d' % r for r in range(len(inst['frows']))]
    cr = ['c%d' % r for r in range(len(inst['crows']))]
    ent = {v: [] for v in xs + ys}
    for i, v in enumerate(xs):
        if inst['cx'][i]:
            ent[v].append(('obj', inst['cx'][i]))
        ent[v].append(('ubud', inst['lrows'][0][0][i]))
    for j, v in enumerate(ys):
        if inst['cy'][j]:
            ent[v].append(('obj', inst['cy'][j]))
    for r, (C, D, _, _) in enumerate(inst['frows']):
        for i, c in enumerate(C):
            if c:
                ent[xs[i]].append((fr[r], c))
        for j, dv in enumerate(D):
            if dv:
                ent[ys[j]].append((fr[r], dv))
    for r, (Fr, E, _) in enumerate(inst['crows']):
        for i, c in enumerate(Fr):
            if c:
                ent[xs[i]].append((cr[r], c))
        for j, e in enumerate(E):
            if e:
                ent[ys[j]].append((cr[r], e))
    L = ['NAME ' + name, 'ROWS', ' N obj', ' L ubud']
    L += [' %s %s' % (s, fr[r]) for r, (_, _, _, s) in enumerate(inst['frows'])]
    L += [' L ' + c for c in cr]
    L.append('COLUMNS')
    if not inst['xcont']:
        L.append("    MARK0000 'MARKER' 'INTORG'")
    for v in xs:
        for rr, val in ent[v]:
            L.append('    %s %s %d' % (v, rr, val))
    if not inst['xcont']:
        L.append("    MARK0001 'MARKER' 'INTEND'")
    for v in ys:
        for rr, val in (ent[v] or [('obj', 0)]):
            L.append('    %s %s %d' % (v, rr, val))
    L.append('RHS')
    L.append('    rhs ubud %d' % inst['lrows'][0][1])
    for r, (_, _, rhs, _) in enumerate(inst['frows']):
        if rhs:
            L.append('    rhs %s %d' % (fr[r], rhs))
    for r, (_, _, g) in enumerate(inst['crows']):
        if g:
            L.append('    rhs %s %d' % (cr[r], g))
    L.append('BOUNDS')
    for v in xs:
        L.append(' UP bnd %s %d' % (v, inst['xub']))
    for j, v in enumerate(ys):
        lb, ub = inst['ylb'][j], inst['yub'][j]
        if lb != 0:
            L.append(' LO bnd %s %d' % (v, lb))
        if ub is not None:
            L.append(' UP bnd %s %d' % (v, ub))
    L.append('ENDATA')
    with open(os.path.join(outdir, name + '.mps'), 'w') as f:
        f.write('\n'.join(L) + '\n')
    # The .aux file states the follower objective in minimize convention.
    A = ['@NUMVARS', str(ny), '@NUMCONSTRS', str(len(fr)), '@VARSBEGIN']
    A += ['%s %d' % (v, -inst['d'][j]) for j, v in enumerate(ys)]
    A += ['@VARSEND', '@CONSTRSBEGIN'] + fr
    A += ['@CONSTRSEND', '@NAME', name, '@MPS', name + '.mps']
    with open(os.path.join(outdir, name + '.aux'), 'w') as f:
        f.write('\n'.join(A) + '\n')


# ---------------------------------------------------------------------------
# Reading an instance back
#
# The reference is computed from the written files, not from the generator's
# dict, so it describes exactly what the solver reads. The reader covers the
# fixed-format MPS subset the generator writes (no RANGES, no objective
# constant) plus FX, MI, PL and FR bounds.
# ---------------------------------------------------------------------------


class Model:
    def __init__(self):
        self.obj_row = None
        self.rows = []          # constraint row names in file order
        self.sense = {}         # row -> 'L' | 'G' | 'E'
        self.cols = []          # column names in file order
        self.coef = {}          # col -> {row: Fraction}
        self.cost = {}          # col -> Fraction (leader objective, minimized)
        self.rhs = {}           # row -> Fraction
        self.lb = {}            # col -> Fraction or None (-inf)
        self.ub = {}            # col -> Fraction or None (+inf)
        self.integer = set()
        self.follower_cols = []
        self.follower_obj = {}  # col -> Fraction, minimized as in .aux
        self.follower_rows = []


def read_instance(path):
    """Read PATH.mps and PATH.aux."""
    m = Model()
    section = None
    in_int = False
    with open(path + '.mps') as f:
        for line in f:
            p = line.split()
            if not p:
                continue
            if not line[0].isspace():
                section = p[0]
                continue
            if section == 'ROWS':
                if p[0] == 'N':
                    m.obj_row = p[1]
                else:
                    m.rows.append(p[1])
                    m.sense[p[1]] = p[0]
            elif section == 'COLUMNS':
                if len(p) >= 3 and p[1] == "'MARKER'":
                    in_int = p[2] == "'INTORG'"
                    continue
                col = p[0]
                if col not in m.coef:
                    m.cols.append(col)
                    m.coef[col] = {}
                    m.lb[col] = Fraction(0)
                    m.ub[col] = Fraction(1) if in_int else None
                    if in_int:
                        m.integer.add(col)
                for k in range(1, len(p) - 1, 2):
                    row, val = p[k], Fraction(p[k + 1])
                    if row == m.obj_row:
                        m.cost[col] = m.cost.get(col, Fraction(0)) + val
                    else:
                        m.coef[col][row] = val
            elif section == 'RHS':
                for k in range(1, len(p) - 1, 2):
                    if p[k] != m.obj_row:
                        m.rhs[p[k]] = Fraction(p[k + 1])
            elif section == 'BOUNDS':
                kind, col = p[0], p[2]
                val = Fraction(p[3]) if len(p) > 3 else None
                if kind == 'UP':
                    m.ub[col] = val
                elif kind == 'LO':
                    m.lb[col] = val
                elif kind == 'FX':
                    m.lb[col] = m.ub[col] = val
                elif kind == 'MI':
                    m.lb[col] = None
                elif kind == 'PL':
                    m.ub[col] = None
                elif kind == 'FR':
                    m.lb[col] = m.ub[col] = None
                else:
                    raise ValueError('unsupported bound type %s' % kind)
            elif section == 'RANGES':
                raise ValueError('RANGES are not supported')
    with open(path + '.aux') as f:
        tok = f.read().split()
    i, j = tok.index('@VARSBEGIN'), tok.index('@VARSEND')
    for k in range(i + 1, j, 2):
        m.follower_cols.append(tok[k])
        m.follower_obj[tok[k]] = Fraction(tok[k + 1])
    i, j = tok.index('@CONSTRSBEGIN'), tok.index('@CONSTRSEND')
    m.follower_rows = tok[i + 1:j]
    return m


# ---------------------------------------------------------------------------
# Exact linear programming
# ---------------------------------------------------------------------------


def simplex_max(c, A, b):
    """Maximize c.v subject to A v <= b, v >= 0, in exact arithmetic.

    Two-phase dense tableau simplex with Bland's rule (no cycling). Returns
    ('opt', value), ('infeasible',) or ('unbounded',).
    """
    m, n = len(A), len(c)
    art = [i for i in range(m) if b[i] < 0]
    ncol = n + m + len(art)  # structurals, slacks, artificials
    T, basis = [], []
    for i in range(m):
        sgn = -1 if b[i] < 0 else 1
        row = [Fraction(sgn * a) for a in A[i]] + [Fraction(0)] * (ncol - n)
        row[n + i] = Fraction(sgn)
        row.append(Fraction(sgn * b[i]))
        T.append(row)
        basis.append(n + i)
    for k, i in enumerate(art):
        T[i][n + m + k] = Fraction(1)
        basis[i] = n + m + k

    def pivot(r, col):
        pv = T[r][col]
        if pv != 1:
            T[r] = [v / pv for v in T[r]]
        prow = T[r]
        for i in range(m):
            f = T[i][col]
            if i != r and f != 0:
                T[i] = [a - f * p if p else a for a, p in zip(T[i], prow)]
        basis[r] = col

    def optimize(obj, ncand):
        """Bland's rule on columns < ncand; obj is dense over all columns."""
        while True:
            cb = [obj[basis[i]] for i in range(m)]
            enter = -1
            basic = set(basis)
            for j in range(ncand):
                if j in basic:
                    continue
                rc = obj[j] - sum(cb[i] * T[i][j] for i in range(m) if cb[i])
                if rc > 0:
                    enter = j
                    break
            if enter < 0:
                return 'opt'
            leave, best = -1, None
            for i in range(m):
                if T[i][enter] > 0:
                    ratio = T[i][-1] / T[i][enter]
                    if (best is None or ratio < best or
                            (ratio == best and basis[i] < basis[leave])):
                        leave, best = i, ratio
            if leave < 0:
                return 'unbounded'
            pivot(leave, enter)

    if art:
        obj1 = [Fraction(0)] * (n + m) + [Fraction(-1)] * len(art)
        optimize(obj1, ncol)
        if any(T[i][-1] > 0 for i in range(m) if basis[i] >= n + m):
            return ('infeasible',)
        # Drive the remaining (zero) artificials out where possible; a row
        # where that is impossible is redundant and keeps its artificial at 0.
        for i in range(m):
            if basis[i] >= n + m:
                for j in range(n + m):
                    if T[i][j] != 0:
                        pivot(i, j)
                        break
    obj2 = [Fraction(v) for v in c] + [Fraction(0)] * (ncol - n)
    if optimize(obj2, n + m) == 'unbounded':
        return ('unbounded',)
    val = sum(Fraction(c[basis[i]]) * T[i][-1] for i in range(m) if basis[i] < n)
    return ('opt', val)


def lp_max(cols, cost, rows, lb, ub):
    """Maximize cost.v over cols subject to rows and bounds, exactly.

    rows: list of (coefficient dict, sense 'L'|'G'|'E', rhs). Lower bounds
    must be finite; the columns are shifted to v - lb >= 0.
    """
    for v in cols:
        if lb[v] is None:
            raise ValueError('column %s has no finite lower bound' % v)
    A, b = [], []

    def add(coef, rhs):
        a = [coef.get(v, 0) for v in cols]
        A.append(a)
        b.append(rhs - sum(a[k] * lb[v] for k, v in enumerate(cols)))

    for coef, sense, rhs in rows:
        if sense in ('L', 'E'):
            add(coef, rhs)
        if sense in ('G', 'E'):
            add({v: -a for v, a in coef.items()}, -rhs)
    for v in cols:
        if ub[v] is not None:
            add({v: 1}, ub[v])
    c = [cost.get(v, 0) for v in cols]
    res = simplex_max(c, A, b)
    if res[0] != 'opt':
        return res
    return ('opt', res[1] + sum(c[k] * lb[v] for k, v in enumerate(cols)))


# ---------------------------------------------------------------------------
# Exact optimistic bilevel optimum
# ---------------------------------------------------------------------------


class Reference:
    """kind is 'optimal', 'infeasible', 'unbounded' or 'none'.

    'none' means no brute force applies (continuous leader columns). detail
    names the reason of an infeasible or unbounded result.
    """

    def __init__(self, kind, value=None, detail=''):
        self.kind, self.value, self.detail = kind, value, detail

    def text(self):
        if self.kind == 'optimal':
            return 'optimal %s' % self.value
        return (self.kind + ' ' + self.detail).strip()

    @staticmethod
    def parse(text):
        p = text.split()
        if p[0] == 'optimal':
            return Reference('optimal', Fraction(p[1]))
        return Reference(p[0], None, ' '.join(p[1:]))


def bilevel_reference(m):
    """Exact optimistic optimum of an instance with integer leader columns.

    Enumerate every integer leader point x in its box that satisfies the
    leader rows without follower columns. At each one solve the follower LP
    max d.y over the follower rows and bounds; then minimize the leader
    objective over the follower-optimal face (d.y >= phi) intersected with
    the coupling rows. The best point over all x is the optimistic optimum.

    A follower LP that is unbounded at one leader point is unbounded at every
    leader point where it is feasible (its recession cone does not depend on
    x), so then no leader point has an optimal follower response and the
    instance is infeasible. A leader LP unbounded on the follower-optimal
    face makes the instance unbounded.
    """
    fol = set(m.follower_cols)
    X = [v for v in m.cols if v not in fol]
    Y = m.follower_cols
    if any(v not in m.integer for v in X):
        return Reference('none', detail='continuous leader columns')
    for v in X:
        if m.lb[v] is None or m.ub[v] is None:
            return Reference('none', detail='unbounded integer leader column')
    frows = set(m.follower_rows)
    x_rows, coupling = [], []
    for r in m.rows:
        if r in frows:
            continue
        if any(r in m.coef[y] for y in Y):
            coupling.append(r)
        else:
            x_rows.append(r)

    def row_of(r, cols):
        return {v: m.coef[v][r] for v in cols if r in m.coef[v]}

    xpart = {r: row_of(r, X) for r in m.rows}
    ypart = {r: row_of(r, Y) for r in m.rows}
    fcost = {v: -m.follower_obj[v] for v in Y}        # follower maximizes
    lcost = {v: -m.cost.get(v, 0) for v in Y}         # leader part, maximized
    cache = {}
    best = None
    ranges = [range(int(m.lb[v]), int(m.ub[v]) + 1) for v in X]
    for xs in itertools.product(*ranges):
        x = dict(zip(X, xs))

        def residual(r):
            return m.rhs.get(r, 0) - sum(a * x[v] for v, a in xpart[r].items())

        def violated(r):
            act = m.rhs.get(r, 0) - residual(r)
            s = m.sense[r]
            return ((s in ('L', 'E') and act > m.rhs.get(r, 0)) or
                    (s in ('G', 'E') and act < m.rhs.get(r, 0)))

        if any(violated(r) for r in x_rows):
            continue
        key = tuple(residual(r) for r in m.follower_rows + coupling)
        if key not in cache:
            frow_list = [(ypart[r], m.sense[r], residual(r))
                         for r in m.follower_rows]
            res = lp_max(Y, fcost, frow_list, m.lb, m.ub)
            if res[0] != 'opt':
                cache[key] = res
            else:
                face = frow_list + [(fcost, 'G', res[1])]
                face += [(ypart[r], m.sense[r], residual(r)) for r in coupling]
                cache[key] = lp_max(Y, lcost, face, m.lb, m.ub)
                if cache[key][0] == 'infeasible':
                    cache[key] = ('coupling infeasible',)
                elif cache[key][0] == 'unbounded':
                    cache[key] = ('leader unbounded',)
        res = cache[key]
        if res[0] == 'unbounded':
            return Reference('infeasible', detail='follower-unbounded')
        if res[0] == 'leader unbounded':
            return Reference('unbounded', detail='leader-unbounded-on-face')
        if res[0] != 'opt':
            continue
        val = sum(m.cost.get(v, 0) * x[v] for v in X) - res[1]
        if best is None or val < best:
            best = val
    if best is None:
        return Reference('infeasible')
    return Reference('optimal', best)


# ---------------------------------------------------------------------------
# Running the solver and scoring
# ---------------------------------------------------------------------------

# Each arm: (beers arguments, relaxation). Under -r lp-lp the leader loses
# its integrality, so the brute force over integer leader points is not that
# arm's optimum: it is an exact upper bound on it (see the docs).
ARMS = {
    'mip-lp': (['-r', 'mip-lp'], 'mip-lp'),
    'mip-lp-literature': (['-r', 'mip-lp', '--preset', 'literature'], 'mip-lp'),
    'lp-lp': (['-r', 'lp-lp'], 'lp-lp'),
    'lp-lp-literature': (['-r', 'lp-lp', '--preset', 'literature'], 'lp-lp'),
}

# Statuses that decide the instance, and those that leave it undecided.
DECIDED = ('Optimal', 'Infeasible', 'Unbounded')
UNDECIDED = ('Unbounded relaxation', 'Time limit reached',
             'Memory limit reached', 'Solution limit reached')

# Panels. The suite panel (ctest) holds seeds 1-20 of every shape with an
# exact reference, plus the instances below: each ends in a wrong answer or
# a crash on beers-v0.5.2 through a defect fixed since. The docs list which
# instance shows which defect.
SUITE_SHAPES = ['bin', 'mix', 'lb', 'ub', 'tall', 'coup',
                'feq', 'irow', 'fix', 'stat', 'big']
SUITE_SEEDS = (1, 20)
SUITE_EXTRA = [
    'bin00063', 'bin00092',              # implied row-dual bounds after
                                         # the last pair is released
    'ub00330', 'tall02578',              # stale row-pair bound in probing
    'lb00822', 'ub02606', 'ub03019',     # simple probing, implied bounds
    'mix00600', 'mix00674',              # integral rounding of a
                                         # complementarity row
    'coup11061',                         # nested root probe pass
    'lb00739', 'lb03442', 'ub03099',     # dual fixed at its margined bound
    'coup01004',
    'lb01997', 'lb02104', 'mix10714',    # strong-duality root rows on a
    'ub02086', 'ub03936',                # row-wise presolved matrix
    'feq21487',                          # margined dual bound moved by a
                                         # doubleton equation
]
RELEASE_SEEDS = (1, 1700)


def panel_cells(name):
    """A panel as a list of (shape, first seed, last seed)."""
    if name == 'suite':
        out = [(s, SUITE_SEEDS[0], SUITE_SEEDS[1]) for s in SUITE_SHAPES]
        for inst in SUITE_EXTRA:
            shape, seed = parse_instance_name(inst)
            out.append((shape, seed, seed))
        return out
    if name == 'release':
        return [(s, RELEASE_SEEDS[0], RELEASE_SEEDS[1]) for s in SHAPES]
    raise ValueError('unknown panel %s' % name)


def parse_seeds(text):
    seeds = []
    for part in text.split(','):
        if '-' in part:
            a, b = part.split('-')
            seeds.extend(range(int(a), int(b) + 1))
        elif part:
            seeds.append(int(part))
    return seeds


def run_beers(beers, path, arm_args, time_limit, extra):
    """Run one solve; return (status, primal bound or None, exit code)."""
    cmd = [beers, '-i', path, '-t', str(time_limit), '-j', '1'] + arm_args + extra
    env = dict(os.environ)
    env['BEERS_ALLOW_MIP_LP'] = '1'
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           env=env, timeout=time_limit + 60,
                           universal_newlines=True, errors='replace')
    except subprocess.TimeoutExpired:
        return ('no status (hung)', None, None)
    status, bound = None, None
    for line in p.stdout.splitlines():
        s = line.strip()
        if status is None and s.startswith('Status '):
            status = s[len('Status '):].strip()
        elif bound is None and s.startswith('Primal bound '):
            try:
                bound = float(s[len('Primal bound '):].split()[0])
            except ValueError:
                bound = None
    if p.returncode < 0:
        return ('signal %d' % -p.returncode, bound, p.returncode)
    if status is None:
        return ('no status', bound, p.returncode)
    return (status, bound, p.returncode)


REL_EXACT = 1e-9


def gap_tolerance(ref):
    """The default MIP gap tolerances: 1e-4 relative, 1e-6 absolute."""
    return max(1e-6, 1e-4 * abs(ref))


def score(status, bound, ref, one_sided=False):
    """Classify one answer against a reference.

    Returns one of 'correct', 'drift', 'wrong', 'undecided', 'crash'. With
    one_sided the reference optimum is an upper bound on the arm's optimum
    (the arm solves a relaxation): an optimum at or below it and every
    infeasible or unbounded claim it does not refute count as correct.
    """
    if status in UNDECIDED:
        return 'undecided'
    if status not in DECIDED:
        return 'crash'
    if ref.kind == 'none':
        return 'unscored'
    if status == 'Optimal' and (bound is None or not math.isfinite(bound)):
        return 'wrong'
    if one_sided:
        if ref.kind == 'infeasible' and ref.detail == 'follower-unbounded':
            # The follower's recession cone does not depend on the leader,
            # so the relaxed instance is infeasible too.
            return 'correct' if status == 'Infeasible' else 'wrong'
        if ref.kind == 'infeasible':
            return 'correct'
        if ref.kind == 'unbounded':
            return 'correct' if status == 'Unbounded' else 'wrong'
        if status == 'Infeasible':
            return 'wrong'
        if status == 'Unbounded':
            return 'correct'
        r = float(ref.value)
        excess = bound - r
        if excess <= REL_EXACT * max(1.0, abs(r)):
            return 'correct'
        return 'drift' if excess <= gap_tolerance(r) else 'wrong'
    if ref.kind == 'infeasible':
        return 'correct' if status == 'Infeasible' else 'wrong'
    if ref.kind == 'unbounded':
        return 'correct' if status == 'Unbounded' else 'wrong'
    if status != 'Optimal' or bound is None:
        return 'wrong'
    r = float(ref.value)
    diff = abs(bound - r)
    if diff <= REL_EXACT * max(1.0, abs(r)):
        return 'correct'
    return 'drift' if diff <= gap_tolerance(r) else 'wrong'


def compare(a, b):
    """An answer against the presolve-off answer b (continuous leaders):
    'agrees', 'drift' (optima apart by more than 1e-9 relative, within the
    gap tolerance) or 'disagrees'."""
    if a[0] != b[0]:
        return 'disagrees'
    if a[0] != 'Optimal':
        return 'agrees'
    if a[1] is None or b[1] is None or not math.isfinite(a[1]) \
            or not math.isfinite(b[1]):
        return 'disagrees'
    diff = abs(a[1] - b[1])
    if diff <= REL_EXACT * max(1.0, abs(b[1])):
        return 'agrees'
    return 'drift' if diff <= gap_tolerance(b[1]) else 'disagrees'


def check_instance(job):
    """Generate, reference, run and score one instance (one worker task)."""
    shape, seed, arms, opts = job
    name = instance_name(shape, seed)
    write_instance(SHAPES[shape](seed), name, opts['dir'])
    path = os.path.join(opts['dir'], name)
    ref = bilevel_reference(read_instance(path))
    with open(path + '.ref', 'w') as f:
        f.write(ref.text() + '\n')
    cells = []
    for arm in arms:
        args, relax = ARMS[arm]
        res = run_beers(opts['beers'], path, args, opts['time_limit'],
                        opts['extra'])
        if ref.kind == 'none':
            # No brute force: compare with the same arm, presolve off.
            off = run_beers(opts['beers'], path, args + ['-p', 'off'],
                            opts['time_limit'], opts['extra'])
            if res[0] in UNDECIDED:
                cat = 'undecided'
            elif res[0] not in DECIDED:
                cat = 'crash'
            elif off[0] not in DECIDED:
                cat = 'unscored'
            else:
                cat = compare(res, off)
            refdesc = 'presolve-off %s %s' % (off[0], off[1])
        else:
            cat = score(res[0], res[1], ref, one_sided=(relax == 'lp-lp'))
            refdesc = ref.text()
            if relax == 'lp-lp':
                refdesc = 'integer leaders %s, a bound on lp-lp' % refdesc
        cells.append((name, arm, cat, res[0], res[1], res[2], refdesc))
    return cells


CATEGORIES = ['correct', 'drift', 'wrong', 'undecided', 'crash',
              'agrees', 'disagrees', 'unscored']


def cmd_run(a):
    jobs_spec = []
    if a.panel:
        jobs_spec = panel_cells(a.panel)
    if a.instances:
        for name in a.instances.split(','):
            shape, seed = parse_instance_name(name)
            jobs_spec.append((shape, seed, seed))
    if a.shapes:
        seeds = parse_seeds(a.seeds or '1-10')
        for s in a.shapes.split(','):
            jobs_spec += [(s, x, x) for x in seeds]
    arms = a.arms.split(',') if a.arms else list(ARMS)
    for arm in arms:
        if arm not in ARMS:
            sys.exit('unknown arm %s (known: %s)' % (arm, ', '.join(ARMS)))
    beers = os.path.abspath(a.beers)
    workdir = a.keep or tempfile.mkdtemp(prefix='random-bilevel-')
    os.makedirs(workdir, exist_ok=True)
    opts = dict(dir=workdir, beers=beers, time_limit=a.time_limit,
                extra=a.extra_args.split() if a.extra_args else [])
    jobs = []
    for shape, first, last in jobs_spec:
        if shape not in SHAPES:
            sys.exit('unknown shape %s (known: %s)' % (shape, ', '.join(SHAPES)))
        jobs += [(shape, s, arms, opts) for s in range(first, last + 1)]
    seen = set()
    jobs = [j for j in jobs if not ((j[0], j[1]) in seen or seen.add((j[0], j[1])))]
    print('random bilevel check: %d instances, arms %s, %s' %
          (len(jobs), ', '.join(arms), beers))
    cells = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for res in ex.map(check_instance, jobs, chunksize=1):
            cells.extend(res)
    if a.results:
        with open(a.results, 'w') as f:
            f.write('instance\tarm\tcategory\tstatus\tprimal_bound\texit\treference\n')
            for c in cells:
                f.write('\t'.join(str(v) for v in c) + '\n')
    report(cells, arms)
    if not a.keep:
        for fn in os.listdir(workdir):
            os.remove(os.path.join(workdir, fn))
        os.rmdir(workdir)
    bad = [c for c in cells if c[2] in ('wrong', 'crash')]
    return 1 if bad else 0


def report(cells, arms):
    counts = collections.defaultdict(collections.Counter)
    for c in cells:
        counts[c[1]][c[2]] += 1
    used = [k for k in CATEGORIES if any(counts[a][k] for a in arms)]
    print()
    print('%-20s %6s ' % ('arm', 'cells') + ' '.join('%9s' % k for k in used))
    for arm in arms:
        print('%-20s %6d ' % (arm, sum(counts[arm].values())) +
              ' '.join('%9d' % counts[arm][k] for k in used))
    print()
    print('Reference: exact brute force for integer leaders; under lp-lp it is')
    print('an upper bound on the arm\'s optimum (the leader is relaxed).')
    if any(counts[a]['agrees'] + counts[a]['disagrees'] for a in arms):
        print('Instances with continuous leaders have no brute force: they are')
        print('compared with the same arm run with presolve off (-p off), a')
        print('weaker reference (agrees / drift / disagrees).')
    listed = [c for c in cells if c[2] not in ('correct', 'agrees')]
    if listed:
        print()
        for c in sorted(listed, key=lambda c: (CATEGORIES.index(c[2]), c[0], c[1])):
            print('%-9s %-10s %-18s %s %s (exit %s); reference %s' %
                  (c[2], c[0], c[1], c[3], c[4], c[5], c[6]))


def cmd_generate(a):
    os.makedirs(a.out, exist_ok=True)
    for shape in a.shapes.split(','):
        for seed in parse_seeds(a.seeds):
            name = instance_name(shape, seed)
            write_instance(SHAPES[shape](seed), name, a.out)
            if not a.no_reference:
                ref = bilevel_reference(read_instance(os.path.join(a.out, name)))
                with open(os.path.join(a.out, name + '.ref'), 'w') as f:
                    f.write(ref.text() + '\n')
    return 0


def cmd_reference(a):
    for path in a.instances:
        if path.endswith('.mps') or path.endswith('.aux'):
            path = path[:-4]
        print('%s %s' % (os.path.basename(path),
                         bilevel_reference(read_instance(path)).text()))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd')
    r = sub.add_parser('run', help='generate, solve and score a panel')
    r.add_argument('--beers', required=True, help='path of the beers binary')
    r.add_argument('--panel', choices=['suite', 'release'])
    r.add_argument('--shapes', help='comma-separated shapes (%s)' % ','.join(SHAPES))
    r.add_argument('--seeds', help='seeds for --shapes, e.g. 1-200,350')
    r.add_argument('--instances', help='comma-separated instance names, '
                   'e.g. ub02606,coup11061')
    r.add_argument('--arms', help='comma-separated arms (%s); default all'
                   % ','.join(ARMS))
    r.add_argument('-j', '--jobs', type=int, default=1)
    r.add_argument('-t', '--time-limit', type=int, default=30)
    r.add_argument('--extra-args', help='arguments appended to every solve')
    r.add_argument('--keep', help='keep instances and references in this directory')
    r.add_argument('--results', help='write every cell to this TSV file')
    g = sub.add_parser('generate', help='write instances and references')
    g.add_argument('--shapes', required=True)
    g.add_argument('--seeds', required=True)
    g.add_argument('--out', required=True)
    g.add_argument('--no-reference', action='store_true')
    f = sub.add_parser('reference', help='exact reference of .mps/.aux files')
    f.add_argument('instances', nargs='+', help='paths without extension')
    a = ap.parse_args(argv)
    if a.cmd == 'run':
        if not a.panel and not a.shapes and not a.instances:
            ap.error('run needs --panel, --shapes or --instances')
        return cmd_run(a)
    if a.cmd == 'generate':
        return cmd_generate(a)
    if a.cmd == 'reference':
        return cmd_reference(a)
    ap.print_help()
    return 2


if __name__ == '__main__':
    sys.exit(main())
