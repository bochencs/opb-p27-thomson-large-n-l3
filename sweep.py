from search import np, time, sys, rotations, axes, expand, optimize, unit, ConvexHull


def sweep(size, seed, rounds, name='T', option=0):
    rng = np.random.default_rng(seed)
    group = rotations(name)
    sets = axes(group)
    fixed = [part for code in range(2**len(sets)) if (size-len(part := np.vstack([np.empty((0, 3))]+
                 [block for bit, block in enumerate(sets) if code >> bit & 1]))) % len(group) == 0][int(option)]
    count = (size-len(fixed))//len(group)
    spacing = np.sqrt(14.51/size)
    best = np.inf
    started = time.time()
    for turn in range(rounds):
        points = unit(rng.normal(size=(count, 3)))
        energy, points = optimize(points, group, fixed, 370, -.065)
        for step in range(36):
            if step:
                trial = points.copy()
                center = trial[rng.integers(count)]
                near = ((trial @ group.transpose(0, 2, 1) @ center).max(axis=0) > 1-rng.uniform(1, 6)*spacing**2)
                if rng.random()<.55:
                    trial[near] += rng.normal(size=trial[near].shape)*spacing*rng.uniform(.25,.55)
                else:
                    hull=ConvexHull(expand(points,group,fixed))
                    idx=rng.integers(count)
                    trial[idx]=hull.equations[np.argmax(hull.equations[:,3]),:3]
                value, trial = optimize(trial, group, fixed, 185, -.085)
                if value>energy+rng.exponential(.38):
                    continue
                energy, points = value, trial
            if energy<best+.05:
                energy, points = optimize(points, group, fixed, 350, -.008)
                energy, points = optimize(points, group, fixed, 290, 2e-5)
                if energy<best-1e-7:
                    best=energy
                    np.savetxt(f'scratch/{size}-{name}-{seed}.txt',expand(points,group,fixed),fmt='%.17e')
                    print(turn, step, round(time.time()-started,2), '%.10f'%best,flush=True)
            if step==8 and energy>best+size*.002:
                break
        if turn%20==19:
            print('round',turn+1,round(time.time()-started,2),flush=True)


if __name__=='__main__':
    sweep(*map(int,sys.argv[1:4]), *sys.argv[4:])
