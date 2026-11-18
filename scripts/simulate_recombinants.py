import numpy as np
import os
import re
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import time
import hashlib
import argparse
import logging

# Encoding shared with hmm_recombination.py (A/C/G/T only: roots must be free of gaps and Ns)
MAPPING = {"A": 0, "C": 1, "G": 2, "T": 3}
BASES = np.array(["A", "C", "G", "T"])

# ==============================================================
# 1. Command-line argument parser
# ==============================================================

def get_args():
    parser = argparse.ArgumentParser(description="Simulate recombinant and non-recombinant query sequences with known ground truth "
                                                 "for benchmarking HMM recombination detection.")
    parser.add_argument("-i", "--root", required=True, help="Input FASTA file with one or more root sequences (A/C/G/T only). Each record is simulated independently with the full parameter grid.")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory; one subdirectory is created per root sequence.")
    parser.add_argument("-s", "--seed", type=int, default=1, help="Master random seed. Per-group seeds are derived from it, the root ID, div_p and the group number. Default: 1.")
    parser.add_argument("-k", "--n-parents", type=int, default=5, help="Number of parents per panel (K). Default: 5.")
    parser.add_argument("-dp", "--div-p", type=float, nargs='+', default=[0.005, 0.01, 0.02, 0.05, 0.10, 0.20],
                        help="Target pairwise p-distance(s) between panel parents. Default: 0.005 0.01 0.02 0.05 0.10 0.20.")
    parser.add_argument("-dq", "--div-q", type=float, nargs='+', default=[0, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20],
                        help="Target p-distance(s) of each query from its unmutated mosaic (or parent, for controls). "
                             "Default: 0 0.005 0.01 0.02 0.05 0.10 0.20.")
    parser.add_argument("-g", "--groups-per-div-p", type=int, default=100, help="Number of independent groups (panel + queries) per div_p level. Default: 100.")
    parser.add_argument("-b", "--breakpoints", type=int, nargs='+', default=[0, 1, 2, 3],
                        help="Number(s) of breakpoints B per query. B = 0 produces non-recombinant controls. Default: 0 1 2 3.")
    parser.add_argument("-qc", "--queries-per-cell", type=int, nargs='+', default=[2, 1, 1, 1],
                        help="Number of queries per group and div_q level for each value in --breakpoints (same order and length). Default: 2 1 1 1.")
    parser.add_argument("-ms", "--min-segment-length", type=int, default=300, help="Minimum length (bp) of every segment, including the first and last. Default: 300.")
    parser.add_argument("-pm", "--panel-mode", choices=["disjoint", "independent"], default="disjoint",
                        help="How parents are mutated from the root (default: disjoint):\n"
                             " disjoint    = each parent is mutated at its own, non-overlapping set of sites, so every pair\n"
                             "               of parents is exactly div_p apart \n"
                             " independent = each parent is mutated at an independently drawn set of sites; branch lengths\n"
                             "               are calibrated so the *expected* pairwise distance equals div_p")
    parser.add_argument("-ka", "--kappa", type=float, default=1.0, help="Transition/transversion rate ratio used for all substitutions (1.0 = all three alternative bases equally likely). Default: 1.0.")
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable verbose output.")

    args = parser.parse_args()

    # 1. Panel size
    if args.n_parents < 2:
        parser.error("--n-parents must be at least 2.")

    # 2. --breakpoints and --queries-per-cell are paired lists
    if len(args.breakpoints) != len(args.queries_per_cell):
        parser.error("--breakpoints and --queries-per-cell must have the same number of values.")
    if len(set(args.breakpoints)) != len(args.breakpoints):
        parser.error("--breakpoints must not contain duplicate values.")
    if any(b < 0 for b in args.breakpoints):
        parser.error("--breakpoints values must be >= 0.")
    if any(n < 0 for n in args.queries_per_cell) or sum(args.queries_per_cell) == 0:
        parser.error("--queries-per-cell values must be >= 0, and at least one must be > 0.")

    # 3. Divergence levels: duplicates would produce duplicate sequence IDs
    if len(set(args.div_p)) != len(args.div_p) or len(set(args.div_q)) != len(args.div_q):
        parser.error("--div-p and --div-q must not contain duplicate values.")
    if any(not (0 < d < 0.75) for d in args.div_p):
        parser.error("--div-p values must be > 0 and < 0.75 (0.75 is the p-distance between unrelated random sequences).")
    if any(not (0 <= d < 0.75) for d in args.div_q):
        parser.error("--div-q values must be >= 0 and < 0.75.")

    # 4. Remaining numeric arguments
    if args.groups_per_div_p < 1:
        parser.error("--groups-per-div-p must be at least 1.")
    if args.min_segment_length < 1:
        parser.error("--min-segment-length must be at least 1.")
    if args.kappa <= 0:
        parser.error("--kappa must be > 0.")

    # 5. Independent mode: calibration has a solution only if (1 + q) * div_p <= 1 (q depends on kappa, see calibrate_branch_length)
    if args.panel_mode == "independent":
        q = same_base_probability(args.kappa)
        too_high = [d for d in args.div_p if (1 + q) * d > 1]
        if too_high:
            parser.error(f"--div-p values {too_high} cannot be reached with independent branches and kappa = {args.kappa}.")

    return args


# ==============================================================
# 2. Root sequence loading and ID handling
# ==============================================================

def sanitize_id(seq_id):
    """Replace characters that are unsafe in sequence IDs and file names (e.g. '.', '|') by '-'."""
    return re.sub(r"[^A-Za-z0-9_-]", "-", seq_id)


def format_level(value):
    """Format a divergence level for IDs, e.g. 0.05 -> '0.05', 0.1 -> '0.1', 0 -> '0'."""
    return f"{value:g}"


def load_roots(fasta_path, min_length, logger):
    """
    Load root sequences from a FASTA file and encode them as integer arrays.

    Every root must consist of A/C/G/T only (case-insensitive) and be at least min_length bp long.
    Sequence IDs are sanitized for use in output IDs and file names; sanitized IDs must be unique.
    Returns a dictionary mapping sanitized root ID -> np.ndarray of encoded bases (0-3).
    """
    roots = {}
    for record in SeqIO.parse(fasta_path, "fasta"):
        seq = str(record.seq).upper()

        # Stop (rather than silently fix) on anything but A/C/G/T, naming the record and position
        invalid = re.search(r"[^ACGT]", seq)
        if invalid:
            raise ValueError(f"Root sequence '{record.id}' contains the character '{invalid.group()}' at position {invalid.start() + 1} (1-based). "
                             "Root sequences must contain A/C/G/T only (no gaps, N or ambiguity codes).")
        if len(seq) < min_length:
            raise ValueError(f"Root sequence '{record.id}' is {len(seq)} bp long, but at least {min_length} bp are required "
                             "for the largest number of breakpoints and --min-segment-length.")

        root_id = sanitize_id(record.id)
        if root_id in roots:
            raise ValueError(f"Root ID '{record.id}' is not unique after sanitizing to '{root_id}'.")
        if root_id != record.id:
            logger.info(f"[INFO] Root ID '{record.id}' renamed to '{root_id}' for use in IDs and file names.")

        roots[root_id] = np.array([MAPPING[base] for base in seq], dtype=np.int8)

    if not roots:
        raise ValueError(f"No sequences found in {fasta_path}.")
    return roots


def decode_sequence(int_seq):
    """Convert an encoded sequence (0-3) back to a string of A/C/G/T."""
    return "".join(BASES[int_seq])


def derive_group_seed(master_seed, root_id, div_p, group_index):
    """
    Derive a reproducible 64-bit seed for one group from the master seed, root ID, div_p level and group number.

    Uses SHA-256 rather than Python's hash(), which is randomized between runs. Because the seed depends on
    the root ID (not its position in the FASTA) and on the div_p value (not its position in --div-p), adding
    or reordering roots or div_p levels never changes the data generated for existing groups.
    """
    key = f"{master_seed}|{root_id}|{format_level(div_p)}|{group_index}"
    return int(hashlib.sha256(key.encode()).hexdigest()[:16], 16)


# ==============================================================
# 3. Substitutions and parent panel simulation
# ==============================================================

def same_base_probability(kappa):
    """
    Probability that two independent substitutions at the same site produce the same new base.

    With transition/transversion ratio kappa, a substitution is a transition with probability kappa/(kappa+2)
    and each of the two transversions has probability 1/(kappa+2), so q = (kappa^2 + 2) / (kappa + 2)^2.
    For kappa = 1 this is 1/3.
    """
    return (kappa ** 2 + 2) / (kappa + 2) ** 2


def n_sites(div, length):
    """Number of sites to mutate for a target p-distance: div * length, rounded half up (not Python's round-half-to-even)."""
    return int(np.floor(div * length + 0.5 + 1e-9))   # Small tolerance so e.g. 0.005 * 7500 = 37.4999... still rounds to 38


def mutate_sites(seq, sites, rng, kappa):
    """
    Return a copy of seq with a substitution at each position in sites (every substitution changes the base).

    With the encoding A=0, C=1, G=2, T=3, adding 2 (mod 4) gives the transition partner (A<->G, C<->T), and
    adding 1 or 3 gives the two transversions. Offsets are drawn with probabilities 1 : kappa : 1.
    """
    new_seq = seq.copy()
    offset_probs = np.array([1.0, kappa, 1.0]) / (kappa + 2)
    offsets = rng.choice([1, 2, 3], size=len(sites), p=offset_probs)
    new_seq[sites] = (seq[sites] + offsets) % 4
    return new_seq


def mutate_exact(seq, div, rng, kappa):
    """
    Mutate exactly n_sites(div, L) distinct, randomly chosen positions of seq.

    Because sites are drawn without replacement and every substitution changes the base, the p-distance
    between input and output is exactly n / L (no multiple hits or back-mutations).
    Returns the mutated sequence and the number of substituted sites.
    """
    n_sub = n_sites(div, len(seq))
    sites = rng.choice(len(seq), size=n_sub, replace=False)
    return mutate_sites(seq, sites, rng, kappa), n_sub


def calibrate_branch_length(div_p, kappa, panel_mode):
    """
    Branch length b (root -> parent, as a p-distance) that gives a pairwise parent distance of div_p.

    disjoint:    branches never mutate the same site, so the pairwise distance is exactly 2b -> b = div_p / 2.
    independent: two branches hit the same site with probability b^2, and those sites still differ with
                 probability 1 - q (q = same_base_probability). The expected pairwise distance is then
                 2b(1 - b) + b^2 (1 - q) = 2b - (1 + q) b^2. Setting this equal to div_p and solving gives
                 b = (1 - sqrt(1 - (1 + q) div_p)) / (1 + q).
    """
    if panel_mode == "disjoint":
        return div_p / 2
    q = same_base_probability(kappa)
    return (1 - np.sqrt(1 - (1 + q) * div_p)) / (1 + q)


def simulate_panel(root, n_parents, div_p, panel_mode, kappa, rng):
    """
    Evolve n_parents parents from the root along a star tree.

    Each parent receives exactly m = n_sites(b, L) substitutions, where b is the calibrated branch length.
    In disjoint mode, the K * m mutated sites are drawn at once without replacement and split into K sets,
    so no two parents share a mutated site. In independent mode, each parent's m sites are drawn separately.

    Returns:
    -------
    parents : np.ndarray
        (K x L) array of encoded parent sequences.
    b : float
        Calibrated branch length (target p-distance root -> parent).
    m : int
        Number of substitutions per branch.
    """
    L = len(root)
    b = calibrate_branch_length(div_p, kappa, panel_mode)
    m = n_sites(b, L)
    if m < 1:
        raise ValueError(f"div_p = {div_p} gives 0 substitutions per branch for a root of {L} bp; use a larger div_p or a longer root.")

    if panel_mode == "disjoint":
        # shuffle=True (NumPy's default, stated explicitly because the split depends on it): the sites come back in random
        # order, not sorted, so each consecutive block of m is itself a uniformly random set spread over the whole sequence.
        # Sorted output would give P1 the leftmost sites, P2 the next ones, and so on.
        site_sets = rng.choice(L, size=n_parents * m, replace=False, shuffle=True).reshape(n_parents, m)
    else:
        site_sets = [rng.choice(L, size=m, replace=False) for _ in range(n_parents)]

    parents = np.array([mutate_sites(root, site_sets[k], rng, kappa) for k in range(n_parents)])
    return parents, b, m


def pairwise_differences(seqs):
    """Return a (K x K) matrix with the number of differing sites between every pair of sequences."""
    K = len(seqs)
    D = np.zeros((K, K), dtype=int)
    for i in range(K):
        for j in range(i + 1, K):
            D[i, j] = D[j, i] = int(np.sum(seqs[i] != seqs[j]))
    return D


# ==============================================================
# 4. Recombinant and control construction
# ==============================================================

def sample_segment_boundaries(L, n_breakpoints, min_segment_length, rng):
    """
    Draw breakpoint positions uniformly over all configurations in which every segment is >= min_segment_length.

    Each segment length is min_segment_length plus an "extra" length >= 0, and the extras sum to
    free = L - (B + 1) * min_segment_length. Choosing B distinct "bars" among free + B slots and subtracting
    each bar's rank maps one-to-one onto all such configurations (stars and bars), so every valid
    configuration is equally likely.

    Returns segment boundaries [0, s_1, ..., s_B, L]: segment k spans [boundaries[k], boundaries[k+1]) (0-based, end exclusive).
    """
    if n_breakpoints == 0:
        return [0, L]
    free = L - (n_breakpoints + 1) * min_segment_length
    bars = np.sort(rng.choice(free + n_breakpoints, size=n_breakpoints, replace=False))
    extras = bars - np.arange(n_breakpoints)                                      # Non-decreasing values in [0, free]
    starts = extras + np.arange(1, n_breakpoints + 1) * min_segment_length        # Start of segments 1..B
    return [0] + [int(s) for s in starts] + [L]


def sample_segment_parents(n_segments, n_parents, rng):
    """
    Draw the parent (panel index) of each segment uniformly from the panel.

    Adjacent segments always get different parents; a parent may reappear later (e.g. A-B-A).
    The first segment's parent is drawn from all K parents, every following one from the K - 1 parents
    that differ from the previous segment's.
    """
    path = [int(rng.integers(n_parents))]
    for _ in range(n_segments - 1):
        options = [k for k in range(n_parents) if k != path[-1]]
        path.append(int(rng.choice(options)))
    return path


def build_mosaic(parents, boundaries, path):
    """Assemble the (unmutated) mosaic: segment k is copied from parent path[k]."""
    mosaic = np.empty(parents.shape[1], dtype=parents.dtype)
    for k, p in enumerate(path):
        mosaic[boundaries[k]:boundaries[k + 1]] = parents[p, boundaries[k]:boundaries[k + 1]]
    return mosaic


# ==============================================================
# 5. Ground truth annotation
# ==============================================================

def annotate_segments(query_id, query, parents, parent_ids, boundaries, path):
    """
    Build one truth row per segment (columns mirror the segment table of hmm_recombination.py).

    Like hmm_recombination.py, segment_end is written INCLUSIVE (the last position of the segment), so a segment
    covers positions segment_start ... segment_end. Internally, boundaries are end-exclusive (Python slicing).

    Besides the segment coordinates and parent, each row records:
    - n_diff_left_neighbour / n_diff_right_neighbour: sites within the segment where its parent differs from the
      parent of the previous / next segment (empty for the first / last segment).
    - nearest_other_parent_id / _dist: the panel parent (other than the true one) closest to the true parent within
      the segment, i.e. the strongest decoy.
    - query_dist_to_parent: realized p-distance between the query and its true parent within the segment.

    Which parents are withheld is decided per HMM run (via --parent-ids), not here: the scoring step marks a segment
    as withheld when its parent_id is missing from that run's panel (expected label: 'orphan').
    """
    rows = []
    n_parents = parents.shape[0]
    for k, p in enumerate(path):
        start, end = boundaries[k], boundaries[k + 1]
        true_seg = parents[p, start:end]

        # Sites distinguishing this segment's parent from its neighbours' parents (within this segment)
        n_diff_left = int(np.sum(true_seg != parents[path[k - 1], start:end])) if k > 0 else None
        n_diff_right = int(np.sum(true_seg != parents[path[k + 1], start:end])) if k < len(path) - 1 else None

        # Closest other panel parent within the segment (the strongest decoy)
        other_dists = {o: float(np.mean(true_seg != parents[o, start:end])) for o in range(n_parents) if o != p}
        nearest = min(other_dists, key=other_dists.get)

        rows.append({
            "query_id": query_id,
            "segment_start": start,
            "segment_end": end - 1,                         # Inclusive, as in hmm_recombination.py
            "parent_id": parent_ids[p],
            "segment_index": k,
            "segment_length": end - start,
            "parent_label": f"P{p + 1}",
            "n_diff_left_neighbour": n_diff_left,
            "n_diff_right_neighbour": n_diff_right,
            "nearest_other_parent_id": parent_ids[nearest],
            "nearest_other_parent_dist": other_dists[nearest],
            "query_dist_to_parent": float(np.mean(query[start:end] != true_seg)),
        })
    return rows


def annotate_breakpoints(query_id, parents, parent_ids, boundaries, path):
    """
    Build one truth row per breakpoint (columns mirror the breakpoint table of hmm_recombination.py).

    breakpoint_position uses the same convention as hmm_recombination.py: 0-based and between bases, so a switch
    between positions s-1 and s is at s - 0.5.

    The identifiable interval contains every breakpoint position that explains the two parents equally well:
    it is bounded by the nearest sites, within the two flanking segments, where the two adjacent parents differ.
    identifiable_left = (last differing site left of the breakpoint) + 0.5 and identifiable_right = (first differing
    site right of the breakpoint) - 0.5, in the same half-integer convention as ambiguity_left/ambiguity_right.
    If a flanking segment contains no differing site at all, the bound falls back to that segment's outer edge
    (and n_informative_left / n_informative_right is 0).
    """
    rows = []
    for k in range(len(path) - 1):
        left_start, bp_site, right_end = boundaries[k], boundaries[k + 1], boundaries[k + 2]
        from_p, to_p = path[k], path[k + 1]
        differs = parents[from_p] != parents[to_p]

        left_sites = np.flatnonzero(differs[left_start:bp_site]) + left_start       # Differing sites in the left segment
        right_sites = np.flatnonzero(differs[bp_site:right_end]) + bp_site          # Differing sites in the right segment
        identifiable_left = left_sites[-1] + 0.5 if len(left_sites) else left_start - 0.5
        identifiable_right = right_sites[0] - 0.5 if len(right_sites) else right_end - 0.5

        rows.append({
            "query_id": query_id,
            "breakpoint_position": bp_site - 0.5,
            "from_parent_id": parent_ids[from_p],
            "to_parent_id": parent_ids[to_p],
            "breakpoint_index": k,
            "identifiable_left": float(identifiable_left),
            "identifiable_right": float(identifiable_right),
            "n_informative_left": len(left_sites),
            "n_informative_right": len(right_sites),
        })
    return rows


# ==============================================================
# 6. Self-checks
# ==============================================================

def check_group(group_id, root, parents, m, panel_mode, queries, segment_rows, parent_index, min_segment_length):
    """
    Verify that a group's sequences and truth tables are consistent.

    Checks:
    - every parent differs from the root at exactly m sites;
    - disjoint mode: every pair of parents differs at exactly 2m sites;
    - every query's truth segments are contiguous, cover the whole sequence, are >= min_segment_length (segment_end
      is inclusive),
      and adjacent segments have different parents;
    - rebuilding each query's mosaic from its truth segment rows (not from internal variables) and comparing it
      with the query gives exactly the recorded number of substitutions.
    """
    L = len(root)
    for k, parent in enumerate(parents):
        if np.sum(parent != root) != m:
            raise RuntimeError(f"[{group_id}] Parent P{k + 1} does not differ from the root at exactly {m} sites.")

    if panel_mode == "disjoint":
        D = pairwise_differences(parents)
        off_diagonal = D[~np.eye(len(parents), dtype=bool)]
        if np.any(off_diagonal != 2 * m):
            raise RuntimeError(f"[{group_id}] Disjoint panel: not every pair of parents differs at exactly {2 * m} sites.")

    segs_by_query = {}
    for row in segment_rows:
        segs_by_query.setdefault(row["query_id"], []).append(row)

    for q in queries:
        segs = sorted(segs_by_query[q["query_id"]], key=lambda r: r["segment_start"])
        if segs[0]["segment_start"] != 0 or segs[-1]["segment_end"] != L - 1:
            raise RuntimeError(f"[{q['query_id']}] Truth segments do not cover the whole sequence.")
        for a, b in zip(segs[:-1], segs[1:]):
            if a["segment_end"] + 1 != b["segment_start"]:
                raise RuntimeError(f"[{q['query_id']}] Truth segments are not contiguous.")
            if a["parent_id"] == b["parent_id"]:
                raise RuntimeError(f"[{q['query_id']}] Adjacent segments have the same parent.")
        if any(s["segment_end"] - s["segment_start"] + 1 < min_segment_length for s in segs):
            raise RuntimeError(f"[{q['query_id']}] A segment is shorter than {min_segment_length} bp.")

        rebuilt = np.empty(L, dtype=parents.dtype)
        for s in segs:
            rebuilt[s["segment_start"]:s["segment_end"] + 1] = parents[parent_index[s["parent_id"]], s["segment_start"]:s["segment_end"] + 1]
        if np.sum(rebuilt != q["seq"]) != q["n_substitutions"]:
            raise RuntimeError(f"[{q['query_id']}] Query does not match its truth segments plus {q['n_substitutions']} substitutions.")


# ==============================================================
# 7. Output writing
# ==============================================================

def write_fasta(path, records):
    """Write (sequence ID, encoded sequence) pairs to a FASTA file."""
    seq_records = [SeqRecord(Seq(decode_sequence(seq)), id=seq_id, description="") for seq_id, seq in records]
    SeqIO.write(seq_records, path, "fasta")


def write_parameters(path, args, root_id, root_length):
    """Write the parameters of this run (one row per parameter) so every output folder documents how it was made."""
    params = {key: " ".join(str(v) for v in value) if isinstance(value, list) else value for key, value in vars(args).items()}
    params.update({"root_id": root_id, "root_length": root_length, "script": os.path.basename(__file__)})
    pd.DataFrame(list(params.items()), columns=["parameter", "value"]).to_csv(path, index=False)


# Fixed column orders, so the schema is stable even when a table is empty
GROUP_COLS = ["root_id", "group_id", "group_index", "div_p", "group_seed", "panel_mode", "kappa", "n_parents",
              "branch_length", "n_substitutions_per_branch", "pairwise_mean", "pairwise_min", "pairwise_max",
              "parent_ids", "parents_fasta", "queries_fasta", "n_queries"]
PANEL_COLS = ["root_id", "group_id", "div_p", "parent_a", "parent_b", "n_differing_sites", "distance"]
SEGMENT_COLS = ["query_id", "segment_start", "segment_end", "parent_id", "segment_index", "segment_length", "parent_label",
                "n_diff_left_neighbour", "n_diff_right_neighbour", "nearest_other_parent_id",
                "nearest_other_parent_dist", "query_dist_to_parent", "group_id", "root_id"]
BREAKPOINT_COLS = ["query_id", "breakpoint_position", "from_parent_id", "to_parent_id", "breakpoint_index",
                   "identifiable_left", "identifiable_right", "n_informative_left", "n_informative_right",
                   "group_id", "root_id"]
METADATA_COLS = ["Accession", "Genotype"]


def query_cols(n_parents):
    """Column order of queries.csv; includes one realized-distance column per panel slot (dist_to_P1 ... dist_to_PK)."""
    return (["root_id", "group_id", "query_id", "query_type", "div_p", "div_q", "n_breakpoints", "replicate",
             "n_substitutions", "realized_div_q", "parent_path_id", "parent_path_labels", "shortest_segment_length"] + [f"dist_to_P{k + 1}" for k in range(n_parents)])


# ==============================================================
# 8. Group simulation
# ==============================================================

def simulate_group(root_id, root, div_p, group_index, args, group_dir, logger):
    """
    Simulate one group: a star panel of K parents at div_p plus all queries for this panel.

    Queries cover every div_q level and every B in --breakpoints, with --queries-per-cell queries each.
    The panel is drawn first, so changing the query settings never changes a group's panel.
    Segment parents are drawn uniformly from the whole panel; withholding parents for the orphan experiment
    happens only when running the HMM (--parent-ids), so the simulated data do not depend on it.

    Writes the group's parents and queries FASTA files and returns a dictionary with all table rows.
    """
    L = len(root)
    K = args.n_parents
    width = max(3, len(str(args.groups_per_div_p)))
    group_id = f"{root_id}_dp{format_level(div_p)}_g{group_index:0{width}d}"
    group_seed = derive_group_seed(args.seed, root_id, div_p, group_index)
    rng = np.random.default_rng(group_seed)

    # --- Parent panel ---
    parents, b, m = simulate_panel(root, K, div_p, args.panel_mode, args.kappa, rng)
    parent_ids = [f"{group_id}_P{k + 1}" for k in range(K)]
    parent_index = {pid: k for k, pid in enumerate(parent_ids)}

    D = pairwise_differences(parents)
    panel_rows = [{"root_id": root_id, "group_id": group_id, "div_p": div_p,
                   "parent_a": parent_ids[i], "parent_b": parent_ids[j],
                   "n_differing_sites": int(D[i, j]), "distance": D[i, j] / L}
                  for i in range(K) for j in range(i + 1, K)]
    pair_dists = np.array([row["distance"] for row in panel_rows])

    # --- Queries ---
    queries, query_rows, segment_rows, breakpoint_rows, metadata_rows = [], [], [], [], []
    for div_q in args.div_q:
        for n_bp, n_reps in zip(args.breakpoints, args.queries_per_cell):
            for r in range(n_reps):
                query_id = f"{group_id}_dq{format_level(div_q)}_B{n_bp}_r{r + 1}"
                boundaries = sample_segment_boundaries(L, n_bp, args.min_segment_length, rng)
                path = sample_segment_parents(n_bp + 1, K, rng)
                mosaic = build_mosaic(parents, boundaries, path)
                query, n_sub = mutate_exact(mosaic, div_q, rng, args.kappa)

                query_type = "control" if n_bp == 0 else "recombinant"
                path_labels = "-".join(f"P{p + 1}" for p in path)
                queries.append({"query_id": query_id, "seq": query, "n_substitutions": n_sub})

                row = {
                    "root_id": root_id, "group_id": group_id, "query_id": query_id, "query_type": query_type,
                    "div_p": div_p, "div_q": div_q, "n_breakpoints": n_bp, "replicate": r + 1,
                    "n_substitutions": n_sub, "realized_div_q": n_sub / L,
                    "parent_path_id": ";".join(parent_ids[p] for p in path),       # Same name and format as parent_path_id in hmm_recombination.py
                    "parent_path_labels": path_labels,
                    "shortest_segment_length": int(np.min(np.diff(boundaries))),
                }
                row.update({f"dist_to_P{k + 1}": float(np.mean(query != parents[k])) for k in range(K)})
                query_rows.append(row)

                for seg in annotate_segments(query_id, query, parents, parent_ids, boundaries, path):
                    seg.update({"group_id": group_id, "root_id": root_id})
                    segment_rows.append(seg)
                for bp in annotate_breakpoints(query_id, parents, parent_ids, boundaries, path):
                    bp.update({"group_id": group_id, "root_id": root_id})
                    breakpoint_rows.append(bp)
                metadata_rows.append({"Accession": query_id, "Genotype": f"{query_type}:{path_labels}"})

    metadata_rows = [{"Accession": pid, "Genotype": f"P{k + 1}"} for k, pid in enumerate(parent_ids)] + metadata_rows

    # --- Self-checks, then write FASTA files ---
    check_group(group_id, root, parents, m, args.panel_mode, queries, segment_rows, parent_index, args.min_segment_length)

    parents_fasta = os.path.join("groups", f"{group_id}_parents.fasta")     # Relative to the root's output directory
    queries_fasta = os.path.join("groups", f"{group_id}_queries.fasta")
    write_fasta(os.path.join(group_dir, os.path.basename(parents_fasta)), list(zip(parent_ids, parents)))
    write_fasta(os.path.join(group_dir, os.path.basename(queries_fasta)), [(q["query_id"], q["seq"]) for q in queries])

    group_row = {
        "root_id": root_id, "group_id": group_id, "group_index": group_index, "div_p": div_p,
        "group_seed": group_seed, "panel_mode": args.panel_mode, "kappa": args.kappa, "n_parents": K,
        "branch_length": b, "n_substitutions_per_branch": m,
        "pairwise_mean": float(pair_dists.mean()), "pairwise_min": float(pair_dists.min()), "pairwise_max": float(pair_dists.max()),
        "parent_ids": " ".join(parent_ids),                                    # Space-separated, ready for --parent-ids
        "parents_fasta": parents_fasta, "queries_fasta": queries_fasta, "n_queries": len(queries),
    }
    logger.debug(f"    {group_id}: {len(queries)} queries, pairwise distance {pair_dists.mean():.5f} (mean)")

    return {"group_row": group_row, "panel_rows": panel_rows, "query_rows": query_rows,
            "segment_rows": segment_rows, "breakpoint_rows": breakpoint_rows, "metadata_rows": metadata_rows}


# ==============================================================
# 9. Main pipeline
# ==============================================================

def main():
    """Simulate the benchmark data set for every root sequence."""
    args = get_args()

    # Logging logic
    log_level = logging.DEBUG if args.verbose else logging.INFO
    logging.basicConfig(level=log_level, format="%(message)s")  # Remove the levelname from the format for cleaner output
    logger = logging.getLogger(__name__)

    # Only B values that actually produce queries determine the minimum root length
    max_bp = max(b for b, n in zip(args.breakpoints, args.queries_per_cell) if n > 0)
    min_length = (max_bp + 1) * args.min_segment_length
    roots = load_roots(args.root, min_length, logger)
    logger.info(f"[INFO] Loaded {len(roots)} root sequence(s) from {args.root}: {', '.join(roots)}")

    # Report parameter values
    n_per_group = len(args.div_q) * sum(args.queries_per_cell)
    n_groups = len(args.div_p) * args.groups_per_div_p
    logger.info(f"Simulating benchmark data with the following parameters:")
    logger.info(f"    K = {args.n_parents} parents, panel mode = {args.panel_mode}, kappa = {args.kappa}")
    logger.info(f"    div_p = {' '.join(format_level(d) for d in args.div_p)}")
    logger.info(f"    div_q = {' '.join(format_level(d) for d in args.div_q)}")
    logger.info(f"    B = {' '.join(map(str, args.breakpoints))} with {' '.join(map(str, args.queries_per_cell))} queries per cell")
    logger.info(f"    minimum segment length = {args.min_segment_length} bp")
    logger.info(f"    {n_groups} groups x {n_per_group} queries = {n_groups * n_per_group} queries per root")

    for root_id, root in roots.items():
        start_time = time.time()
        L = len(root)
        root_dir = os.path.join(args.outdir, root_id)
        group_dir = os.path.join(root_dir, "groups")
        os.makedirs(group_dir, exist_ok=True)

        # Disjoint panels need K * m distinct sites; check for the largest div_p before generating anything
        if args.panel_mode == "disjoint":
            m_max = n_sites(max(args.div_p) / 2, L)
            if args.n_parents * m_max > L:
                raise ValueError(f"Root '{root_id}' ({L} bp) is too short for a disjoint panel of {args.n_parents} parents "
                                 f"at div_p = {max(args.div_p)} ({args.n_parents * m_max} distinct sites needed).")

        logger.info(f"[INFO] Root '{root_id}' ({L} bp): simulating {n_groups} groups ...")
        tables = {"group_row": [], "panel_rows": [], "query_rows": [], "segment_rows": [], "breakpoint_rows": [], "metadata_rows": []}
        for div_p in args.div_p:
            for group_index in range(1, args.groups_per_div_p + 1):
                result = simulate_group(root_id, root, div_p, group_index, args, group_dir, logger)
                tables["group_row"].append(result["group_row"])
                for key in ["panel_rows", "query_rows", "segment_rows", "breakpoint_rows", "metadata_rows"]:
                    tables[key].extend(result[key])
            logger.info(f"    div_p = {format_level(div_p)}: {args.groups_per_div_p} groups written")

        # Always write every table with its full header, even when empty
        # Count columns that can be empty (e.g. no left neighbour for the first segment) use pandas' nullable
        # integer type, so they are written as 25 rather than 25.0
        groups_df = pd.DataFrame(tables["group_row"], columns=GROUP_COLS)
        queries_df = pd.DataFrame(tables["query_rows"], columns=query_cols(args.n_parents))
        segments_df = pd.DataFrame(tables["segment_rows"], columns=SEGMENT_COLS)
        segments_df[["n_diff_left_neighbour", "n_diff_right_neighbour"]] = segments_df[["n_diff_left_neighbour", "n_diff_right_neighbour"]].astype("Int64")
        groups_df.to_csv(os.path.join(root_dir, "groups.csv"), index=False)
        queries_df.to_csv(os.path.join(root_dir, "queries.csv"), index=False)
        segments_df.to_csv(os.path.join(root_dir, "truth_segments.csv"), index=False)
        pd.DataFrame(tables["panel_rows"], columns=PANEL_COLS).to_csv(os.path.join(root_dir, "panel_distances.csv"), index=False)
        pd.DataFrame(tables["breakpoint_rows"], columns=BREAKPOINT_COLS).to_csv(os.path.join(root_dir, "truth_breakpoints.csv"), index=False)
        pd.DataFrame(tables["metadata_rows"], columns=METADATA_COLS).to_csv(os.path.join(root_dir, "metadata.csv"), index=False)
        write_parameters(os.path.join(root_dir, "simulation_parameters.csv"), args, root_id, L)

        # Summary: realized vs target divergence
        logger.info(f"[INFO] Root '{root_id}': realized vs target divergence")
        for div_p, sub in groups_df.groupby("div_p"):
            logger.info(f"    div_p = {format_level(div_p):<6} pairwise mean = {sub['pairwise_mean'].mean():.5f} "
                        f"(range {sub['pairwise_min'].min():.5f} - {sub['pairwise_max'].max():.5f})")
        for div_q, sub in queries_df.groupby("div_q"):
            logger.info(f"    div_q = {format_level(div_q):<6} realized = {sub['realized_div_q'].mean():.5f}")
        logger.info(f"[INFO] Root '{root_id}': {len(queries_df)} queries in {len(groups_df)} groups written to {root_dir} "
                    f"({time.time() - start_time:.1f} s).")


# ==============================================================
# Entry point
# ==============================================================

if __name__ == "__main__":
    main()