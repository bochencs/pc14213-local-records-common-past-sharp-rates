"""Reproduce small real instances. Residuals use the returned primal matrices."""
from history_sdp import Program
from math import sqrt

for e in (0., .04, .20, .60):
    model = Program([dict(A=2), dict(B=2)], [('A',e),('B',0.)], [(), (0,)])
    (val, mask, sign), res, count, n = model.delta()
    x = min(.5, e)
    ref = sqrt(x*(1-x))
    print(f"all masks AB e={e:.3f} n={n} max={val:.9f} known={ref:.9f} "
          f"res={res:.2g} inaccurate={count}")
    assert abs(val-ref)<1e-6 and res < 1e-6

def test(name, model, choose, lo, hi):
    val, res, status = model.optimize([choose(h) for h in model.histories])
    print(f"one event {name}: value={val:.9f} res={res:.2g} status={status}")
    assert lo-2e-6 < val < hi+2e-6 and res < 1e-6

# The tied A,B marker has zero original error. The C=1 event has signed
# discrepancy -1/4 in the paper. Its complement has discrepancy +1/4.
tied = [dict(A=2,B=2), dict(C=2)]
perfect = [(i, 0.) for i in 'ABC']
test("Z2 fails", Program(tied, perfect, [(2,), (0,1,2)]),
     lambda h:h[1][0] == 0, .25, 1.)
test("Z2 restored", Program(tied, perfect, [(0,2), (0,1,2)]),
     lambda h:h[1][0] == 0, 0., 0.)
# Two copies of family A. A different one is protected each time B acts.
alternating = [dict(A=2),dict(B=2),dict(B=2)]
copies = [('A',0.),('A',0.),('B',0.)]
test("rotating copies", Program(alternating, copies, [(2,), (0,), (1,)]),
     lambda h:h[1][0] == h[2][0], 0., 0.)
# At the first layer only the C copy is protected. The
# two-event extremal construction embeds with C deterministic.
abc = [dict(A=2),dict(B=2),dict(C=2)]
test("three times", Program(abc, [('A',.04),('B',0.),('C',0.)],
                             [(2,), (0,2), (0,1,2)]),
     lambda h:h[1][0] == 0, sqrt(.04*.96), sqrt(.04*.96))
test("complete isolation", Program(abc, [('A',.04),('B',0.),('C',0.)],
                                   [(0,1,2)]*3),
     lambda h:h[1][0] == 0, .04, sqrt(.04*.96))


# Two separate mean errors, both banks isolated throughout. Equation (20).
for p, q in [(.04, 0.), (.04, .01), (.04, .20), (.04, .40), (.12, .03),
             (.25, .02), (.25, .08), (.45, .10), (.50, .0), (.8, .8)]:
    a, b = max(1-2*p, 0), max(1-2*q, 0)
    c, d = sqrt(1-a*a), sqrt(1-b*b)
    ref = c/2 * (c*b+a*d if b >= c else 1.)
    model = Program([dict(A=2),dict(B=2)], [('A',p),('B',q)], [(0,1)]*2)
    (val, mask, sign), res, count, n = model.delta()
    print(f"all masks isolated p={p:.3f} q={q:.3f} n={n} max={val:.9f} "
          f"Eq20={ref:.9f} res={res:.2g} inaccurate={count}")
    assert abs(val-ref)<2e-6 and res<1e-6

# The earlier participant A returns at the final tie. Protect only A's
# old entry there. Select the two branches ending in simultaneous (0,0).
tied_again = [dict(A=2),dict(A=2,B=2)]
for e in (0., .04):
    model = Program(tied_again,[('A',e),('B',0.)],[(0,1), {0:1}])
    val, res, status = model.optimize([h[-1]==(0,0) for h in model.histories], -1, solver='SCS')
    lower = sqrt((1-e/2)*e/2)*(1-e)/2
    print(f"one event final tie with prefix e={e:.2f} value={val:.9f} "
          f"lower={lower:.9f} res={res:.2g} status={status}")
    assert lower-2e-6 <= val and res < 1e-6
    if e==0:
        assert abs(val)<2e-6
