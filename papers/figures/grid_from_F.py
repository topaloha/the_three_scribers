"""The grid of space: the room of level 14 and its reflections up to word length 6, seen from the observer F (Poincare disk)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
s2, s7, s14 = np.sqrt(2), np.sqrt(7), np.sqrt(14)
F = 1j/s14; P7 = 0.25 + 1j/(4*s7); Q3 = 1/3 + 1j/(3*s14); RR = 0.5 + 1j/(2*s7)
def inv(c, r2): return lambda z: c + r2/(np.conj(z) - c)
R = [lambda z: -np.conj(z), inv(0, 1/14), inv(2/7, 1/98), inv(0.5, 1/28), lambda z: 1 - np.conj(z)]
def arcpts(c, r, z0, z1, k=160):
    a0, a1 = np.angle(z0 - c), np.angle(z1 - c); return c + r*np.exp(1j*np.linspace(a0, a1, k))
sides = [1j*np.geomspace(1/s14, 2e3, 160), arcpts(0, 1/s14, F, P7), arcpts(2/7, s2/14, P7, Q3), arcpts(0.5, s7/14, Q3, RR), 0.5 + 1j*np.geomspace(1/(2*s7), 2e3, 160)]
stype = ['1', '14', '2', '7', '1']
disk = lambda z: (z - F)/(z - np.conj(F))
def apply(word, z):
    for l in reversed(word): z = R[l](z)
    return z
p0 = 0.25 + 0.35j
seen = {np.round(disk(p0), 10)}; layer = [()]; words = [()]
for d in range(6):
    nxt = []
    for w in layer:
        for l in range(5):
            if w and w[-1] == l: continue
            w2 = w + (l,); key = np.round(disk(apply(w2, p0)), 10)
            if key not in seen: seen.add(key); nxt.append(w2)
    layer = nxt; words += nxt
segs = {k: [] for k in ('1', '14', '2', '7')}
for w in words:
    for sd, ty in zip(sides, stype):
        zz = disk(apply(w, sd)); segs[ty].append(np.column_stack([zz.real, zz.imag]))
fig, ax = plt.subplots(figsize=(9, 9.6), dpi=140)
ax.add_patch(plt.Circle((0, 0), 1, fill=False, color='0.3', lw=1))
room = disk(np.concatenate([sides[0][::-1], sides[1], sides[2], sides[3], sides[4]]))
ax.fill(room.real, room.imag, color='gold', alpha=0.35, zorder=0)
style = {'1': ('0.55', 0.7), '14': ('tab:red', 0.9), '2': ('k', 1.1), '7': ('tab:blue', 0.9)}
for ty, lst in segs.items():
    ax.add_collection(LineCollection(lst, colors=style[ty][0], linewidths=style[ty][1], zorder=2))
e1, e2 = disk(np.array([0.5 + 0j])), disk(np.array([-1/7 + 0j]))
ax.plot([e1.real[0], e2.real[0]], [e1.imag[0], e2.imag[0]], color='darkorange', lw=1.6, ls='--', zorder=3)
ax.plot([-1, 1], [0, 0], color='0.55', lw=0.7, zorder=1)
ax.plot(0, 0, 'o', color='k', ms=7, zorder=4); ax.plot(0.5, 0, 'x', color='tab:red', ms=9, mew=2, zorder=4)
T = dict(fontsize=9)
ax.text(0.02, -0.05, 'F: наблюдатель', **T)
ax.text(0.5, 0.03, 'z₀ = 3F (радиус ½)', color='tab:red', **T)
ax.text(1.02, 0, '∞ касп (UV)', va='center', **T); ax.text(-1.02, 0, '0 касп (UV)', ha='right', va='center', **T)
ax.text(e1.real[0]*1.03, e1.imag[0]*1.03, '1/2 (IR)', ha='left' if e1.real[0] > 0 else 'right', **T)
ax.text(e2.real[0]*1.03, e2.imag[0]*1.03, '−1/7 (IR)', ha='left' if e2.real[0] > 0 else 'right', **T)
ax.text(0.30, -0.42, 'комната', fontsize=10, color='darkgoldenrod')
from matplotlib.lines import Line2D
leg = [Line2D([0], [0], color=style[k][0], lw=2) for k in ('1', '14', '2', '7')] + [Line2D([0], [0], color='darkorange', lw=2, ls='--')]
ax.legend(leg, ['зеркала типа 1 (дороги к каспам)', 'тип 14 (стена a)', 'тип 2 (стена b, шаг)', 'тип 7 (стена c)', 'IR-дорога (под углом α к UV)'], loc='lower left', fontsize=8, framealpha=0.9)
ax.set_title('Сетка пространства: комната и её отражения (слова длины ≤ 6), вид из F', fontsize=11)
fig.text(0.5, 0.03, 'линия сетки = стена (зеркало одного из 4 типов);  узел = угол (K или Q(√−7));  конец = касп\n'
         'плиток на расстоянии n: 1, 5, 16, 48, 144, 432, 1296 = 16·3ⁿ⁻²  (рост 3, как у дерева тика T₄)', ha='center', fontsize=9)
ax.set_xlim(-1.08, 1.08); ax.set_ylim(-1.08, 1.08); ax.set_aspect('equal'); ax.axis('off')
fig.subplots_adjust(bottom=0.08, top=0.95); fig.savefig('papers/figures/grid_from_F.png'); print('tiles drawn:', len(words))
