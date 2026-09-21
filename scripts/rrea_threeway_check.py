import csv, sys, math, os
ROOT = os.environ.get('TW_ROOT', '/home/david/gpu_ab')
# Fails closed on malformed output and reports the STEP, not the row index.
# Differences are data -- this is a diagnostic report -- but a missing file, a
# changed schema, a short run, an unparsable cell or a misaligned step is a
# defect in the experiment and aborts.
EXPECT_STEPS = [str(s) for s in range(1, 11)]   # max_step=10, diag_interval=1
def load(tag):
    p = f'{ROOT}/tw_{tag}/rrea_reduced.csv'
    try: rows = list(csv.reader(open(p)))
    except OSError as e: sys.exit(f'FATAL missing output: {e}')
    if len(rows) < 2: sys.exit(f'FATAL {p} has no data rows')
    return rows[0], rows[1:]
REF, _ = load('pre_1')
if 'step' not in REF: sys.exit('FATAL no step column to align on')
SI = REF.index('step')
TAGS = ('pre_1','pre_2','cpu_1','cpu_2','gpu_1','gpu_2')
DATA = {}
for t in TAGS:
    h, r = load(t)
    if h != REF: sys.exit(f'FATAL {t} schema differs from pre_1')
    # A dict comprehension would let a duplicated step silently replace its
    # twin, and six runs that all stopped early would agree with each other
    # perfectly. Demand the exact requested step list, once each.
    DATA[t] = {}
    for row in r:
        if len(row) != len(REF):
            sys.exit(f'FATAL {t} step {row[SI]!r} has {len(row)} of {len(REF)} cells')
        if row[SI] in DATA[t]: sys.exit(f'FATAL {t} repeats step {row[SI]}')
        DATA[t][row[SI]] = row
STEPS = EXPECT_STEPS
for t in TAGS:
    if sorted(DATA[t], key=int) != STEPS:
        sys.exit(f'FATAL {t} covers steps {sorted(DATA[t], key=int)}, wanted {STEPS}')
# The one deliberately non-numeric column. Named rather than detected, so a
# column that becomes unparsable by accident still aborts.
TEXT = {'transport_table_class'}
NANOK = {'positron_max_weight'}   # deliberately NaN while the species is empty
for n in TEXT:
    if n not in REF: sys.exit(f'FATAL expected text column {n} is gone')
RES = {'em_charge_continuity_max_rel','em_charge_continuity_max_abs_e_per_cell',
       'em_charge_continuity_signed_accum_e','em_gauss_residual_rel',
       'em_energy_balance_residual_J'}
def compare(a, b, thr=1e-9):
    uneq, over = set(), set()
    for s in STEPS:
        x, y = DATA[a][s], DATA[b][s]
        for c, name in enumerate(REF):
            u, v = x[c], y[c]
            # Parse before comparing: an "identical strings" shortcut lets a
            # column that is garbage in BOTH arms through unexamined, which is
            # the one case where agreement proves nothing.
            if name in TEXT:
                # A differing text field is a failure, not a note in a report.
                if u != v: uneq.add(name); over.add(name)
                continue
            try: fu, fv = float(u), float(v)
            except ValueError: sys.exit(f'FATAL unparsable {name} step {s}: {u!r} {v!r}')
            # Matching NaNs are legal in exactly one column, the maximum weight
            # of an absent species. Anywhere else, two arms agreeing on NaN or
            # on infinity is a failure that used to read as agreement.
            if not (math.isfinite(fu) and math.isfinite(fv)):
                if name in NANOK and math.isnan(fu) and math.isnan(fv): continue
                sys.exit(f'FATAL non-finite {name} step {s}: {u} {v}')
            if u == v: continue
            uneq.add(name)
            if abs(fu - fv) > thr * max(abs(fu), abs(fv), 1e-300): over.add(name)
    return uneq, over
def secs(t):
    try: return int(open(f'{ROOT}/tw_{t}/ms.txt').read()) / 1000
    except OSError: return float('nan')
print(f'\n{len(REF)} columns, steps {STEPS[0]}-{STEPS[-1]},'
      ' sorting off and tiling off on all three arms')
print('times: ' + '  '.join(f'{t}={secs(t):.1f}s' for t in TAGS))
print(f"\n{'comparison':<26} {'unequal':>8} {'>1e-9':>7} {'outside residuals':>18}")
PAIRS = [('pre repeats','pre_1','pre_2'), ('cpu repeats','cpu_1','cpu_2'),
         ('gpu repeats','gpu_1','gpu_2'), ('pre vs cpu','pre_1','cpu_1'),
         ('cpu vs gpu','cpu_1','gpu_1'), ('pre vs gpu','pre_1','gpu_1')]
# Agreement within a tolerance is not transitive, so the six readable pairings
# are not the same as checking all fifteen.
seen = {frozenset((a, b)) for _, a, b in PAIRS}
for i, a in enumerate(TAGS):
    for b in TAGS[i + 1:]:
        if frozenset((a, b)) not in seen:
            PAIRS.append((f'{a} vs {b}', a, b))
            seen.add(frozenset((a, b)))
for lbl, a, b in PAIRS:
    u, o = compare(a, b)
    print(f'{lbl:<26} {len(u):>8} {len(o):>7} {len(u - RES):>18}')
print('\nWithin-arm repeats must be clean before any cross-arm row is read.')
# The point of a gate is to FAIL. Printing the differences and returning 0 made
# this a report that every caller passed.
verdict = 0
for lbl, a, b in PAIRS:
    _, o = compare(a, b)
    bad = sorted(o - RES)
    if bad:
        print(f'GATE FAILED {lbl}: non-monitor columns past 1e-9: {bad}')
        verdict = 1
for lbl, a, b in PAIRS[3:]:
    u, _ = compare(a, b)
    extra = sorted(u - RES)
    if extra:
        print(f'\n{lbl} moves outside the residual monitors ({len(extra)}):')
        for n in extra[:12]:
            c = REF.index(n)
            print(f'   {n:<44} {DATA[a][STEPS[-1]][c]}  vs  {DATA[b][STEPS[-1]][c]}')
        if len(extra) > 12: print(f'   ... and {len(extra) - 12} more')
print('\nGATE PASSED' if verdict == 0 else '\nGATE FAILED')
sys.exit(verdict)
