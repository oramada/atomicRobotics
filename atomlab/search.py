"""Data-independent work schedule and arm-specific variation decisions for a future worker.
This file contains no simulator and does not start training.
"""
from dataclasses import dataclass
from .io import need

@dataclass(frozen=True)
class Candidate:
    index:int
    score:float
    energy:float
    mass_bin:int
    diameter_bin:int

def choose_parent(archive,arm,slot,rng):
    need(arm in ("E","P","H","N0") and len(archive)>0 and 0<=slot<36,"parent contract")
    if arm=="N0":return archive[rng.integers(len(archive))]
    if slot<9:
        bins={}
        for c in archive:bins.setdefault((c.mass_bin,c.diameter_bin),[]).append(c)
        group=list(bins.values())[rng.integers(len(bins))]
        return group[rng.integers(len(group))]
    choices=[archive[i] for i in rng.integers(len(archive),size=3)]
    return min(choices,key=lambda c:(-c.score,c.energy,c.index))

def mutation(arm,rng,paired_origin=False):
    need(arm in ("E","P","H","N0"),"unknown arm")
    if arm in ("P","H"):
        if arm=="H" and rng.random()<.2:
            return str(rng.choice(["add_master","remove_master","change_shares"]))
        return str(rng.choice(["alter_master","utilization","placement_stream","pose_offsets"]))
    last="isotropic" if paired_origin or arm=="N0" else "paired_update"
    return str(rng.choice(["basis","occupancy","response","scale","support",last]))

def promote(feasible,arm,leaders,random_count,rng):
    need(arm in ("E","P","H","N0") and leaders>=0 and random_count>=0,"invalid promotion request")
    pool=list(feasible)
    if arm=="N0":
        rng.shuffle(pool)
        return pool[:leaders+random_count]
    pool.sort(key=lambda c:(-c.score,c.energy,c.index))
    tail=pool[leaders:]
    rng.shuffle(tail)
    return pool[:leaders]+tail[:random_count]

def schedule():
    for generation in range(1,33):
        yield dict(generation=generation,fresh=48 if generation==1 else 12,
                   parents=0 if generation==1 else 36,beta=4+28*(generation-1)/31,
                   stages=[dict(slots=48,episodes=32,rank_per_group=4),
                           dict(slots=12,leaders=9,random=3,episodes=128,rank_per_group=16),
                           dict(slots=4,leaders=3,random=1,episodes=512,rank_per_group=32)])
