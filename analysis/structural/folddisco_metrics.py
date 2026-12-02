"""Auditable residue mappings and like-for-like RMSDs for FoldDisco calibration."""
from __future__ import annotations

import hashlib
import math
import re
from collections import defaultdict
import numpy as np

NOISE_LEVELS = (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0)
PINNED_REVISION = "3e193e37633ab88e91d14dcb44ac029dd0d12cae"
# Upstream prints RMSD to 4 decimals and calculates coordinates in float32.
RMSD_TOLERANCE = 0.001


def stable_seed(*parts):
    return int.from_bytes(hashlib.sha256("|".join(map(str, parts)).encode()).digest()[:8], "little")


def approx_cb(ca, n, c):
    """Pinned upstream coordinate::approx_cb, preserving float32 operations."""
    ca, n, c = (np.asarray(x, dtype=np.float32) for x in (ca, n, c))
    norm = lambda x: x / np.sqrt(np.sum(x * x, dtype=np.float32))
    v1, v2 = norm(c-ca), norm(n-ca)
    b1 = v2 + v1 * np.float32(1/3)
    u1, u2 = norm(b1), norm(np.cross(v1, b1))
    v4 = (u1 * np.float32(-0.5) - u2 * (np.sqrt(np.float32(3))/np.float32(2)))
    v4 = v4 * (np.sqrt(np.float32(8))/np.float32(3)) + v1 * np.float32(-1/3)
    return ca + v4 * np.float32(1.5336)


def residue_coordinates(atoms):
    """Keys include chain and insertion code; no silent merging of residues."""
    grouped = defaultdict(dict)
    for atom in atoms:
        key = (atom["chain"], int(atom["resi"]), atom.get("icode", ""))
        if atom["name"] in grouped[key]:
            raise ValueError(f"Duplicate atom after conformer selection: {key} {atom['name']}")
        grouped[key][atom["name"]] = np.asarray([atom[k] for k in ("x", "y", "z")], dtype=np.float32)
    result = {}
    for key, coords in grouped.items():
        if "CA" not in coords:
            continue
        if "CB" not in coords and {"N", "C"} <= coords.keys():
            coords["CB"] = approx_cb(coords["CA"], coords["N"], coords["C"])
        result[key] = coords
    return result


def fit_rmsd(left, right):
    """Return least-squares RMSD and degeneracy; small matches are retained."""
    a, b = np.asarray(left, float), np.asarray(right, float)
    if a.shape != b.shape or a.ndim != 2 or len(a) == 0 or a.shape[1] != 3:
        return None, True
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        return None, True
    a, b = a-a.mean(0), b-b.mean(0)
    u, _, vt = np.linalg.svd(a.T @ b)
    correction = np.eye(3)
    correction[-1, -1] = 1 if np.linalg.det(u @ vt) >= 0 else -1
    delta = a @ (u @ correction @ vt) - b
    rmsd = float(np.sqrt(np.mean(np.sum(delta*delta, axis=1))))
    degenerate = bool(min(np.linalg.matrix_rank(a, tol=1e-6), np.linalg.matrix_rank(b, tol=1e-6)) < 2)
    return rmsd, degenerate


def pair_rmsd(query, target, pairs, atoms=("CA", "CB")):
    a, b = [], []
    for q, t in pairs:
        if q not in query or t not in target or any(n not in query[q] or n not in target[t] for n in atoms):
            return None, True
        for name in atoms:
            a.append(query[q][name]); b.append(target[t][name])
    return fit_rmsd(a, b)


def parse_token(token):
    # Inputs are normalized to chain A/integer residues; native ids are stored
    # separately. Accept upstream chain-separator output as well.
    if "_" in token:
        chain, number = token.rsplit("_", 1)
    else:
        match = re.fullmatch(r"([A-Za-z]+)(-?\d+)", token)
        if not match:
            raise ValueError(f"Invalid residue token: {token!r}")
        chain, number = match.groups()
    return chain, int(number), ""


def parse_correspondence(row, expected_tokens, strict=True):
    qtokens = row.get("query_residues", "").split(",")
    ttokens = row.get("matching_residues", "").split(",")
    if qtokens != expected_tokens or len(qtokens) != len(ttokens):
        raise ValueError("Returned query order/count differs from the submitted query")
    pairs = [(parse_token(q), parse_token(t)) for q, t in zip(qtokens, ttokens) if t != "_"]
    if len({q for q, _ in pairs}) != len(pairs) or (strict and len({t for _, t in pairs}) != len(pairs)):
        raise ValueError("Non-bijective residue correspondence")
    if int(row["node_count"]) != len(pairs):
        raise ValueError("Per-match node count disagrees with explicit correspondences")
    return pairs


def choose_match(rows, tokens):
    candidates = []
    for row in rows:
        pairs = parse_correspondence(row, tokens)
        value = float(row["rmsd"])
        if not math.isfinite(value) or value < 0:
            raise ValueError("Invalid FoldDisco RMSD")
        candidates.append((len(pairs), value, row["matching_residues"], row, pairs))
    if not candidates:
        return None, []
    winner = min(candidates, key=lambda x: (-x[0], x[1], x[2]))
    return winner[3], winner[4]


def noise_atoms(atoms, numbers, query_id, replicate, level, seed=17):
    """One shared Gaussian displacement per residue, paired across noise levels."""
    numbers = list(numbers)
    rng = np.random.default_rng(stable_seed(seed, query_id, replicate))
    offsets = rng.normal(size=(len(numbers), 3))
    offsets *= float(level) / np.sqrt(np.mean(np.sum(offsets*offsets, axis=1)))
    shifts = dict(zip(numbers, offsets))
    output = []
    for atom in atoms:
        if atom["resi"] not in shifts:
            continue
        shifted = dict(atom)
        for axis, name in enumerate(("x", "y", "z")):
            shifted[name] = float(atom[name]) + float(shifts[atom["resi"]][axis])
        output.append(shifted)
    return output


def hierarchical_mean(rows, field):
    """Equal weight per protein and noise level, then its patches/replicates."""
    cells = defaultdict(list)
    for row in rows:
        value = row.get(field)
        if value is not None and math.isfinite(float(value)):
            cells[(row["accession"], float(row["noise"]))].append(float(value))
    proteins = defaultdict(list)
    for (accession, _), values in cells.items():
        proteins[accession].append(float(np.mean(values)))
    return float(np.mean([np.mean(v) for v in proteins.values()])) if proteins else None


def summarize(rows):
    rmsd_rows = [dict(r, squared_error=r["error"]**2, absolute_error=abs(r["error"]))
                 for r in rows if r.get("error") is not None]
    mse = hierarchical_mean(rmsd_rows, "squared_error")
    noise_scored = sorted({float(r["noise"]) for r in rmsd_rows})
    result = {"n_queries": len(rows), "n_scored": len(rmsd_rows),
              "accuracy_rankable": noise_scored == list(NOISE_LEVELS),
              "mse": mse, "rmse": math.sqrt(mse) if mse is not None else None,
              "mae": hierarchical_mean(rmsd_rows, "absolute_error"),
              "bias": hierarchical_mean(rows, "error")}
    for field in ("correct_recall", "precision", "matched_fraction", "matched_count", "found", "runtime_seconds"):
        result[field] = hierarchical_mean(rows, field)
    return result


def rank_metrics(metrics, objective):
    error = metrics.get("mse") if metrics.get("accuracy_rankable") else None
    recall, precision = metrics.get("correct_recall"), metrics.get("precision")
    error = float("inf") if error is None else error
    recall = 0 if recall is None else recall
    precision = 0 if precision is None else precision
    return (error, -recall, -precision) if objective == "rmsd" else (-recall, -precision, error)


def bootstrap(rows, replicates=1000, seed=17):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["accession"]].append(row)
    names = sorted(grouped)
    rng = np.random.default_rng(seed)
    # Aggregation is hierarchical, so resampling its per-protein sufficient
    # statistics is exactly equivalent to rebuilding the query rows each time.
    per_protein = [summarize(grouped[name]) for name in names]
    draws = rng.integers(0, len(names), size=(replicates, len(names)))
    output = {}
    for key in ("mse", "bias", "correct_recall", "precision", "found", "matched_fraction", "matched_count", "runtime_seconds"):
        values = np.array([m[key] if m[key] is not None else np.nan for m in per_protein])
        if np.isnan(values).all():
            continue
        estimates = np.nanmean(values[draws], axis=1)
        if key == "mse":
            estimates = np.sqrt(estimates); key = "rmse"
        output[key] = np.nanquantile(estimates, [0.025, 0.975]).tolist()
    return output
