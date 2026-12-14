from search import (Path, ConvexHull, np, rotations, axes, expand, optimize, time, sys, unit)


def explore(size, name, seed, rounds, start=None):
    rng = np.random.default_rng(seed)
    group = rotations(name)
    parts = axes(group)
    options = [np.vstack([np.empty((0, 3))]+[part for bit, part in enumerate(parts) if code >> bit & 1])
               for code in range(2**len(parts))]
    fixed = [part for part in options if (size-len(part)) % len(group) == 0][0]
    count = (size-len(fixed))//len(group)
    spacing = np.sqrt(14.51/size)
    best = float('inf')
    started = time.time()
    prefix = Path(f'scratch/{size}-{name}-{seed}')
    pool = {}
    for turn in range(rounds):
        if not turn and start:
            trial = np.loadtxt(start)[:count]
        elif not pool or (not start and rng.random() < .14):
            trial = unit(rng.normal(size=(count, 3)))
        else:
            keys = sorted(pool)
            key = keys[min(len(keys)-1, int(rng.exponential(4)))]
            trial, defects, sites, degree = pool[key]
            trial = trial.copy()
            method = rng.random()
            if method < .38:
                idx = rng.choice(defects if rng.random()<.65 else np.arange(count))
                trial[idx] = sites[rng.integers(len(sites))]
            else:
                idx = rng.choice(defects)
                center = trial[idx]
                transformed = trial @ group.transpose(0, 2, 1)
                scores = transformed @ center
                closest = scores.argmax(axis=0)
                near = scores.max(axis=0) > 1-rng.uniform(.7, 7)*spacing**2
                if method < .69:
                    trial[near] += rng.normal(size=trial[near].shape)*spacing*rng.uniform(.21,.53)
                else:
                    local = transformed[closest[near], np.where(near)[0]]
                    axis = np.cross(center, local)
                    dist = np.linalg.norm(local-center, axis=1)/spacing
                    shift = axis*(rng.choice([-1,1])*rng.uniform(.55,1.3)*np.exp(-.23*dist**2))[:,None]
                    trial[near] += np.einsum('nij,ni->nj', group[closest[near]],shift)
        energy, trial = optimize(trial, group, fixed, 175, -.035)
        if len(pool)>=12 and energy>max(pool)+.05:
            continue
        if any(abs(energy-key)<.00001 for key in pool):
            continue
        energy, trial = optimize(trial, group, fixed, 240, -.009)
        energy, trial = optimize(trial, group, fixed, 140, .0001)
        if any(abs(energy-key)<.00001 for key in pool):
            continue
        full = expand(trial, group, fixed)
        hull = ConvexHull(full)
        degree = np.bincount(hull.simplices.ravel())[:count]
        defects = np.flatnonzero(degree!=6)
        if not len(defects):
            defects = np.arange(count)
        sites = hull.equations[np.argsort(hull.equations[:,3])[-len(group)*12:],:3].copy()
        pool[energy] = trial, defects, sites, degree
        if len(pool)>12:
            del pool[max(pool)]
        if energy < best-1e-8:
            best = energy
            np.savetxt(str(prefix)+'.txt', full, fmt='%.17e')
            print(turn, round(time.time()-started, 2), '%.10f'%energy, len(defects), flush=True)
        if not start and turn%180 == 179:
            pool.clear()


if __name__ == '__main__':
    explore(int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), *sys.argv[5:])
