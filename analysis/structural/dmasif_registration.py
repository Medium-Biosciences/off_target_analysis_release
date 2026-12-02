"""Exploratory whole-epitope surface registration; no model training.

One proper rigid transform, unique correspondences, and a fixed full-query
denominator. This is our post-processing metric, not a published dMaSIF score.
"""
from dataclasses import dataclass, asdict
import time
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.optimize import linear_sum_assignment


@dataclass(frozen=True)
class Settings:
    spacing: float = 1.5
    match_distance: float = 2.0
    normal_degrees: float = 60.0
    target_anchors: int = 24
    query_anchors: int = 12
    anchor_spacing: float = 6.0
    yaw_starts: int = 8
    refine_starts: int = 16
    iterations: int = 30
    ransac_trials: int = 1024
    seed: int = 42


def unit(x):
    x = np.asarray(x, float)
    return x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)


def uniform_indices(xyz, spacing=1.5):
    """Deterministic farthest-point cover: spacing-separated, no point cap.

    Rigid-transform invariant apart from floating-point ties. Each input sample
    lies within spacing of a selected sample. This approximates uniform surface
    sampling, not measured solvent-accessible area.
    """
    xyz = np.asarray(xyz, float)
    if not len(xyz):
        return np.empty(0, int)
    first = int(np.argmax(np.sum((xyz - xyz.mean(0))**2, axis=1)))
    chosen, d2 = [], np.full(len(xyz), np.inf)
    while True:
        chosen.append(first)
        d2 = np.minimum(d2, np.sum((xyz - xyz[first])**2, axis=1))
        first = int(d2.argmax())
        if d2[first] < spacing**2 or len(chosen) == len(xyz):
            break
    return np.asarray(chosen, int)


def rigid_fit(source, target, weights=None):
    """Return R, t with source @ R.T + t = target; reflections forbidden."""
    w = np.ones(len(source)) if weights is None else np.asarray(weights)
    w = w / w.sum()
    a, b = w @ source, w @ target
    u, _, vt = np.linalg.svd(((source-a)*w[:, None]).T @ (target-b))
    corr = np.eye(3); corr[-1, -1] = np.linalg.det(vt.T @ u.T)
    r = vt.T @ corr @ u.T
    return r, b-a @ r.T


def normal_rotation(a, b):
    a, b = unit(np.asarray([a,b]))
    v, c = np.cross(a,b), float(a @ b)
    s = np.linalg.norm(v)
    if s < 1e-9:
        if c > 0:
            return np.eye(3)
        v = np.cross(a, np.eye(3)[np.argmin(np.abs(a))]); v /= np.linalg.norm(v)
        return 2*np.outer(v,v)-np.eye(3)
    k = np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
    return np.eye(3)+k+k@k*((1-c)/s**2)


def correspondence(q, qn, qf, t, tn, tf, tree, r, tr, cfg, exact=True):
    moved, normals = q @ r.T + tr, qn @ r.T
    # All geometrically admissible edges; no nearest-neighbor truncation.
    neighbors = tree.query_ball_point(moved, cfg.match_distance)
    lengths = np.fromiter(map(len,neighbors), int, count=len(q))
    qi = np.repeat(np.arange(len(q)),lengths)
    tj = np.asarray([j for ns in neighbors for j in ns], int)
    if not len(qi):
        return dict(score=0., coverage=0., matched=0, rms=None, cosine=None,
                    qi=[], tj=[], distances=[], normal_cosines=[], cosines=[])
    nc = np.sum(normals[qi]*tn[tj],axis=1)
    cos = np.clip(np.sum(qf[qi]*tf[tj],axis=1),-1,1)
    keep = (nc >= np.cos(np.deg2rad(cfg.normal_degrees))) & (cos > 0)
    qi,tj,nc,cos = qi[keep],tj[keep],nc[keep],cos[keep]
    if exact and len(qi):
        targets, col = np.unique(tj,return_inverse=True)
        benefit = np.zeros((len(q),len(targets)+len(q)))
        benefit[qi,col] = cos
        row, cc = linear_sum_assignment(benefit,maximize=True)
        good = (cc<len(targets)) & (benefit[row,cc]>0)
        qi,tj = row[good],targets[cc[good]]
    elif len(qi):
        # Cheap unique greedy assignment used only for screening starting poses.
        uq,ut,selected = set(),set(),[]
        for e in np.argsort(-cos,kind='stable'):
            if qi[e] not in uq and tj[e] not in ut:
                selected.append(e); uq.add(qi[e]); ut.add(tj[e])
        qi,tj = qi[selected],tj[selected]
    distances = np.linalg.norm(moved[qi]-t[tj],axis=1)
    cos = np.clip(np.sum(qf[qi]*tf[tj],axis=1),-1,1)
    nc = np.sum(normals[qi]*tn[tj],axis=1)
    n = len(qi)
    return dict(score=float(cos.sum()/len(q)), coverage=n/len(q), matched=n,
                rms=float(np.sqrt(np.mean(distances**2))) if n else None,
                cosine=float(cos.mean()) if n else None, qi=qi.tolist(),
                tj=tj.tolist(), distances=distances.tolist(),
                normal_cosines=nc.tolist(), cosines=cos.tolist())


def rank(m):
    return (m['score'],m['matched'],-(m['rms'] if m['rms'] is not None else np.inf))


def register(q, qn, qf, t, tn, tf, cfg=Settings()):
    """Descriptor-seeded multistart search. No known-site information enters."""
    start = time.perf_counter()
    q,t = np.asarray(q,float),np.asarray(t,float)
    qn,tn = unit(qn),unit(tn)
    qf,tf = np.asarray(qf,float),np.asarray(tf,float)
    if min(len(q),len(t)) < 3:
        return dict(status='too_few_surface_samples',settings=asdict(cfg))
    dots = np.clip(qf @ tf.T,-1,1)
    bestq, bestt = dots.argmax(0),dots.argmax(1)
    anchors, centers = [],[]
    for j in np.argsort(-dots.max(0),kind='stable'):
        if not centers or np.min(np.linalg.norm(t[centers]-t[j],axis=1)) >= cfg.anchor_spacing:
            anchors.append((int(bestq[j]),int(j))); centers.append(j)
        if len(centers) >= cfg.target_anchors:
            break
    # Spread query centers too, so the maximum-cosine point cannot monopolize seeds.
    spread = uniform_indices(q,cfg.anchor_spacing)
    for i in spread[:cfg.query_anchors]:
        pair = (int(i),int(bestt[i]))
        if pair not in anchors:
            anchors.append(pair)
    poses=[]
    for i,j in anchors:
        base = normal_rotation(qn[i],tn[j])
        for angle in np.linspace(0,2*np.pi,cfg.yaw_starts,endpoint=False):
            r = Rotation.from_rotvec(tn[j]*angle).as_matrix() @ base
            poses.append((r,t[j]-q[i]@r.T))
    # Additional descriptor triples; edge lengths reject physically inconsistent pairs.
    rng = np.random.default_rng(cfg.seed)
    k = min(8,len(t)); top = np.argsort(-dots,axis=1,kind='stable')[:,:k]
    accepted=0
    for _ in range(cfg.ransac_trials):
        ii = rng.choice(len(q),3,replace=False); jj = top[ii,rng.integers(k,size=3)]
        if len(set(jj))<3:
            continue
        aa,bb = q[ii],t[jj]
        da=np.linalg.norm(aa[:,None]-aa[None,:],axis=2)
        db=np.linalg.norm(bb[:,None]-bb[None,:],axis=2)
        if np.max(np.abs(da-db))>2. or np.linalg.norm(np.cross(aa[1]-aa[0],aa[2]-aa[0]))<4:
            continue
        poses.append(rigid_fit(aa,bb)); accepted+=1
    tree = cKDTree(t)
    scored=[]
    for r,tr in poses:
        m=correspondence(q,qn,qf,t,tn,tf,tree,r,tr,cfg,False)
        scored.append((m,r,tr))
    scored.sort(key=lambda z:rank(z[0]),reverse=True)
    selected=[]
    probes = q[np.linspace(0,len(q)-1,min(12,len(q)),dtype=int)]
    for m,r,tr in scored:
        moved=probes@r.T+tr
        if any(np.sqrt(np.mean(np.sum((moved-(probes@rr.T+tt))**2,axis=1)))<1. for _,rr,tt in selected):
            continue
        selected.append((m,r,tr))
        if len(selected)>=cfg.refine_starts:
            break
    best=None; finals=[]
    for _,r,tr in selected:
        local=None
        # Exact one-to-one assignment and least-squares update; retain best iterate,
        # because least-squares refinement need not improve the coverage objective.
        for _ in range(cfg.iterations):
            m=correspondence(q,qn,qf,t,tn,tf,tree,r,tr,cfg,True)
            if local is None or rank(m)>rank(local[0]):
                local=(m,r.copy(),tr.copy())
            if m['matched']<3:
                break
            ii,jj=np.asarray(m['qi']),np.asarray(m['tj'])
            nr,nt=rigid_fit(q[ii],t[jj],np.maximum(m['cosines'],0))
            delta=np.max(np.linalg.norm((q@nr.T+nt)-(q@r.T+tr),axis=1))
            r,tr=nr,nt
            if delta<1e-5:
                break
        finals.append(local)
        if best is None or rank(local[0])>rank(best[0]):
            best=local
    m,r,tr=best
    assert np.allclose(r@r.T,np.eye(3),atol=1e-8) and np.linalg.det(r)>.999999
    assert len(set(m['qi']))==len(set(m['tj']))==m['matched']
    near=[x for x in finals if x[0]['score']>=m['score']-.01]
    alternative_sites=sum(np.linalg.norm(tr+q.mean(0)@r.T-(tt+q.mean(0)@rr.T))>4 for _,rr,tt in near)
    return dict(status='ok' if m['matched'] else 'no_match',**m,
                rotation=r.tolist(),translation=tr.tolist(),settings=asdict(cfg),
                query_samples=len(q),target_samples=len(t),initial_poses=len(poses),
                ransac_accepted=accepted,refined_poses=len(selected),
                alternative_site_solutions=int(alternative_sites),
                runtime_seconds=time.perf_counter()-start)
