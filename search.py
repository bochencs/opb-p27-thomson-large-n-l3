import ctypes as ct
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull, cKDTree
from scipy.spatial.transform import Rotation

kernel = ct.CDLL('scratch/lib.dylib').relax
array = np.ctypeslib.ndpointer(np.float64, flags='C_CONTIGUOUS')
kernel.argtypes = [array, ct.c_int, array, ct.c_int, array, ct.c_int, ct.c_int, ct.c_double]
kernel.restype = ct.c_double


def unit(points):
    return points / np.linalg.norm(points, axis=-1, keepdims=True)


def rotations(name):
    if name.startswith('S'):
        order = int(name[1:])
        angles = np.arange(order) * (2*np.pi/order)
        mats = Rotation.from_euler('z', angles[:, None]).as_matrix().copy()
        mats[1::2, 2, 2] = -1
        return np.ascontiguousarray(mats)
    mats = Rotation.create_group(name).as_matrix()
    first = np.argmax(mats.trace(axis1=1, axis2=2))
    mats[[0, first]] = mats[[first, 0]]
    return np.ascontiguousarray(mats)


def expand(points, group, fixed):
    return np.vstack(((points @ group.transpose(0, 2, 1)).reshape(-1, 3), fixed))


def optimize(points, group, fixed, steps=350, tol=1e-5):
    points = np.ascontiguousarray(points.copy())
    energy = kernel(points, len(points), group, len(group), fixed, len(fixed), steps, tol)
    return energy, points


def axes(group):
    if len(group) == 1:
        return []
    if np.linalg.det(group).min() < 0:
        return [np.array([[0., 0., 1.], [0., 0., -1.]])] if len(group)>2 else []
    vectors = Rotation.from_matrix(group[1:]).as_rotvec()
    poles = unit(np.vstack((vectors, -vectors)))
    poles = np.unique(poles.round(10), axis=0)
    parts = []
    while len(poles):
        mask = cKDTree(group @ poles[0]).query(poles)[0] < 1e-7
        parts.append(np.ascontiguousarray(unit(poles[mask])))
        poles = poles[~mask]
    return parts


def holes(full):
    hull = ConvexHull(full)
    return hull.equations[:, :3].copy(), hull.equations[:, 3]


def run(size, name, seed, rounds):
    rng = np.random.default_rng(seed)
    group = rotations(name)
    sets = axes(group)
    options = [np.vstack([np.empty((0, 3))]+[part for bit, part in enumerate(sets) if code >> bit & 1])
               for code in range(2**len(sets))]
    fixed = [part for part in options if (size-len(part)) % len(group) == 0][0]
    count = (size-len(fixed))//len(group)
    best = float('inf')
    started = time.time()
    prefix = Path(f'scratch/{size}-{name}-{seed}')
    for turn in range(rounds):
        if turn % 100 == 0:
            trial = unit(rng.normal(size=(count, 3)))
            current = float('inf')
        else:
            trial = points.copy()
            spacing = np.sqrt(14.51/size)
            if rng.random() < .6:
                idx = rng.integers(count)
                sites, offsets = holes(expand(trial, group, fixed))
                trial[idx] = sites[rng.choice(np.argpartition(offsets, -len(group)*4)[-len(group)*4:])]
            else:
                center = trial[rng.integers(count)]
                transformed = trial @ group.transpose(0, 2, 1)
                nearby = ((transformed @ center).max(axis=0) > 1-rng.uniform(1, 8)*spacing**2)
                trial[nearby] += rng.normal(size=trial[nearby].shape)*spacing*.45
        energy, trial = optimize(trial, group, fixed, 450, 3e-5)
        if energy < best:
            best = energy
            np.savetxt(str(prefix)+'.txt', expand(trial, group, fixed), fmt='%.17e')
            print(turn, round(time.time()-started, 2), '%.10f'%energy, flush=True)
        if energy < current + rng.exponential(.05*len(group)):
            current, points = energy, trial


if __name__ == '__main__':
    run(int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
