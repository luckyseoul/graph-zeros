"""Compute the zeros plotted in Figures 1 and 2 and write the TikZ files in paper/figures (needs mpmath)."""
import mpmath as mp, sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(HERE, '..', 'paper', 'figures')
from verify import formula1, formula2
mp.mp.dps = 120

def roots(c):
    return mp.polyroots(list(reversed([mp.mpf(x) for x in c])), maxsteps=4000, extraprec=4000)

def coords(pts, style='zp'):
    return '\n'.join(f'\\node[{style}] at ({float(x.real):.4f},{float(x.imag):.4f}) {{}};' for x in pts)

for m in (10, 22, 50):
    H = 2**(m - 1)
    r = roots(formula2(m, 2, H))
    r = sorted(r, key=abs)
    near, far = r[:2], r[2:]
    open(os.path.join(OUT, f'comb{m}.tex'), 'w').write(coords(far) + '\n')
    print(f'comb m={m}: {len(far)} far zeros, near |z| = {mp.nstr(abs(near[0]), 3)}')

m, w, H = 42, 2, 2**41
r = sorted(roots(formula1(m, w, H)), key=abs)
near, rest = r[:2], r[2:]
inner = [x for x in rest if abs(abs(1 + 2*x) - 2) < 0.5]
outer = [x for x in rest if abs(abs(1 + 2*x) - 2) >= 0.5]
open(os.path.join(OUT, f'join-inner.tex'), 'w').write(coords(inner) + '\n')
open(os.path.join(OUT, f'join-outer.tex'), 'w').write(coords([x / 4 for x in outer], 'zo') + '\n')   # quarter magnification
print(f'join: inner {len(inner)}, outer {len(outer)}, real:',
      [mp.nstr(x.real, 9) for x in rest if abs(x.imag) < 1e-50])

# limiting outer curve z = Z(B(s)), |s| = 2, scaled by 1/4
a = mp.mpf(w - 1) / (2 * w)
def B(s):
    b = mp.mpf(1) / w - s
    d = mp.sqrt(b * b - 4 * a * a)
    q1, q2 = (-b + d) / (2 * a), (-b - d) / (2 * a)
    return q1 if abs(q1) > 1 else q2
pts = [(B(2 * mp.expj(2 * mp.pi * k / 360)) - 1) / w / 4 for k in range(361)]
open(os.path.join(OUT, f'outer-curve.tex'), 'w').write('\\draw[lim] ' + ' -- '.join(f'({float(z.real):.4f},{float(z.imag):.4f})' for z in pts) + ';\n')
