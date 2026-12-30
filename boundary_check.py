"""Development comparison for 128-plane w011 masks on 128 x 128 tiles."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import maximum_filter, minimum_filter

import full_depth as f
from rim_check import rim, extra


def adjacent_pair(lost):
    """Cells with two consecutive losses directly ahead in any cardinal direction."""
    result = np.zeros_like(lost)
    for axis in (0, 1):
        x = np.moveaxis(lost, axis, 0)
        y = np.moveaxis(result, axis, 0)
        y[:-2] |= x[1:-1] & x[2:]
        y[2:] |= x[1:-1] & x[:-2]
    return result


def boundary(mask, start, end, *, refine=True):
    """Use only exterior votes, independent of CT, mesh and test location."""
    if end-start != 128 or mask.shape[1:] != (128, 128):
        raise ValueError('requires a 128-plane gap on a 128 x 128 tile')
    gate = rim(mask, start, end)

    def votes(slab):
        cells = slab.reshape(2, 8, 16, 8, 16, 8)
        return (cells > 0).sum((1, 3, 5)) > 256

    def expand(x):
        return x.repeat(8, axis=0).repeat(8, axis=1)

    def nearby(x, radius):
        return maximum_filter(x, 2*radius+1, mode='constant')

    left = votes(mask[start-16:start])
    right = votes(mask[end:end+16][::-1])
    cross = np.array([[0,1,0],[1,1,1],[0,1,0]], dtype=bool)
    flanks = [(left, right, gate, mask[:start][::-1]),
              (right, left, gate[::-1], mask[end:])]
    for (outer, near), far, side, exterior in flanks:
        stable = outer & near
        lost = outer & ~near
        opposite = far.all(0)
        contraction = int(outer.sum()) - int(near.sum())
        growth = int(far[1].sum()) - int(far[0].sum())
        if contraction >= 8 and growth >= 8:
            # Opposing changes. Extend the stable core and test an alternating rim.
            moving = nearby(far[1] & ~far[0], 4)
            side[:48] |= expand(stable & nearby(lost, 3) & moving)
            fringe = outer & maximum_filter(stable, footprint=cross, mode='constant')
            for depth in (0, 16):
                side[depth:depth+8] |= expand(fringe & moving)
            # Extend long straight runs only with corroborating exterior history.
            if refine and len(exterior) >= 20:
                history = exterior[16:20].reshape(4,16,8,16,8)
                prior = (history > 0).sum((0,2,4)) > 128
                if not (outer & ~prior).any():
                    for kernel in [(3,1),(1,3)]:
                        run = minimum_filter(fringe & moving, kernel)
                        edge = maximum_filter(~stable, kernel[::-1])
                        side[32:48] |= expand(run & edge)
        elif contraction > 0 and growth < 0:
            # Both ends narrow. Extend only the interior of the broader patch.
            if stable.sum() > opposite.sum():
                side[:40] |= expand(minimum_filter(stable, 3) & nearby(opposite, 3))
            # Withhold the third slab behind a two-cell retreat.
            # Also trim exposed tips that project beyond continuous support
            # along the perpendicular grid axis. Tile context matters here.
            risk = adjacent_pair(lost)
            for axis in (0,1):
                kernel = [1,1]
                kernel[axis] = 3
                exposed = ~minimum_filter(near, kernel)
                continuous = near.all(axis=1-axis, keepdims=True)
                risk |= nearby(lost, 1) & exposed & ~continuous
            uncertain = stable & risk & minimum_filter(opposite, 5)
            side[16:24] &= ~expand(uncertain)

            # For comparable flanks under strong bilateral contraction, move
            # the guard deeper on the narrower side. Keep ties symmetric.
            sizes = [int(near.sum()), int(far[1].sum())]
            if refine and min(contraction,-growth) >= 8 and max(sizes) <= 2*min(sizes):
                if stable.sum() < opposite.sum():
                    side[16:24] |= expand(stable & opposite & ~adjacent_pair(lost))
                    tips = np.zeros_like(stable)
                    for axis in (0,1):
                        kernel = [1,1]
                        kernel[axis] = 3
                        exposed = ~minimum_filter(near, kernel)
                        tips |= exposed & ~near.all(axis=1-axis, keepdims=True)
                    side[32:40] &= ~expand(stable & tips & minimum_filter(opposite, 5))
                else:
                    side[16:32] |= expand(stable & nearby(opposite, 4))
    return gate


def previous(mask, start, end):
    return boundary(mask, start, end, refine=False)


def evaluate():
    mesh = f.lab.mesh('324')
    groups = [(name,z,keys) for name,(z,keys) in f.groups.items()]
    groups.extend(('stress',z,keys) for z,keys in extra.items())
    for name,z,keys in groups:
        for center,y,x in keys:
            if name == 'stress':
                try:
                    f.lab.get(('324',0,z,y,x))
                except f.lab.HTTPError as e:
                    if e.code != 404:
                        raise
                    yield dict(group=name,z0=z,center=center,y=y,x=x,excluded='absent masked reference')
                    continue
            row = f.run(mesh,center,y,x,z,candidate=previous,comparison=boundary)
            yield dict(group=name,z0=z,**row)
    # Overlapping shifts are reported separately, never pooled with the main set.
    for delta in [16,8,24,32,40,48,56,64,72,80,88]:
        for center,y in [(398,30),(410,28)]:
            row = f.run(mesh,center,y,59,88,candidate=previous,comparison=boundary,
                        span=(20+delta,148+delta))
            yield dict(group=f'shift{delta}',z0=88,**row)


def summary(rows):
    for label, selected in [
        ('Primary', [r for r in rows if not r['group'].startswith('shift')]),
        ('Shift +16', [r for r in rows if r['group']=='shift16']),
        ('Other shifts', [r for r in rows if r['group'].startswith('shift') and r['group']!='shift16'])]:
        scored = [r for r in selected if 'excluded' not in r]
        print(f'{label} | {len(scored)}/{len(selected)} windows scored')
        for key in ['candidate','boundary']:
            name = '43132a8' if key=='candidate' else 'Revised'
            exact = sum(r[key]['exact'] for r in scored)
            positive = sum(r['positives'] for r in scored)
            fills = sum(r[key]['fill'] for r in scored)
            print(f'  {name} | {exact}/{positive} exact | {fills} surface fills')
        print('  Previously exact positives lost',sum(r['lost_exact'] for r in scored))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--json', action='store_true',help='Print all rows instead of a summary')
    args = parser.parse_args()
    rows = list(evaluate())
    if args.json:
        print(json.dumps(rows))
    else:
        summary(rows)
    if args.check and rows != json.loads(Path(__file__).with_name('boundary_expected.json').read_text()):
        raise SystemExit('Boundary replay mismatch')
