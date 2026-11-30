#!/usr/bin/env python3
"""
Mutate test sequences to a target p-distance, for Nextclade benchmarking.

Each input record is mutated to one or more target divergence levels, so the mutated
copies are no longer identical to anything in the reference tree.

Two special rules:
- Positions that are not A/C/G/T (N, gaps, ambiguity codes) are never mutated and are
  excluded from the divergence denominator, so the realized p-distance is computed over
  resolved sites only (the same sites Nextclade counts).
- If a substitution would create a stop codon, the site is drawn again until it does not.

The reading frame is taken from the FASTA description, as 0-based, end-exclusive
coordinates of the coding region within the record:

    >KX675261_WG region=WG cds=741..7314

Codons are read from cds_start, so whole genomes keep their UTRs and are still checked in
the right frame. Records without a cds= token are mutated without any stop-codon check.
"""

import argparse
import hashlib
import logging
import os
import re

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Encoding: A/C/G/T are 0-3, everything else (N, gaps, ambiguity codes) is UNKNOWN.
MAPPING = {"A": 0, "C": 1, "G": 2, "T": 3}
BASES = np.array(["A", "C", "G", "T"])
UNKNOWN = -1

# TAA, TAG and TGA in the A=0, C=1, G=2, T=3 encoding.
STOP_CODONS = {(3, 0, 0), (3, 0, 2), (3, 2, 0)}

# Matches 'cds=<start>..<end>' anywhere in the FASTA description.
CDS_PATTERN = re.compile(r"\bcds=(\d+)\.\.(\d+)\b")


# ==============================================================
# 1. Command-line argument parser
# ==============================================================

def get_args(argv=None):
    """Parse arguments from `argv`, or from sys.argv when called from the command line."""
    parser = argparse.ArgumentParser(
        description="Mutate sequences to target p-distances, ignoring N/gap positions and avoiding new stop codons.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Input FASTA file with the sequences to mutate (e.g. <accession>_WG, _VP1, _3D). "
                             "The reading frame is read from each record's 'cds=<start>..<end>' description token.")
    parser.add_argument("-o", "--output", required=True,
                        help="Output FASTA file, e.g. test_out/mutated_VP1.fasta.")
    parser.add_argument("-l", "--log-dir", default="logs",
                        help="Directory for the CSV log; the file is named after the output file.")
    parser.add_argument("-d", "--div", type=float, nargs="+", default=[0.01, 0.02, 0.05],
                        help="Target p-distance(s), computed over resolved (A/C/G/T) sites only.")
    parser.add_argument("-r", "--replicates", type=int, default=1,
                        help="Independent mutated copies per sequence and divergence level.")
    parser.add_argument("-s", "--seed", type=int, default=1,
                        help="Master random seed. Per-sequence seeds are derived from it, the sequence ID, the "
                             "divergence level and the replicate number.")
    parser.add_argument("-ka", "--kappa", type=float, default=1.0,
                        help="Transition/transversion rate ratio (1.0 = all three alternative bases equally likely).")
    parser.add_argument("--no-stop-check", action="store_true",
                        help="Ignore all cds= annotations and never reject a substitution that creates a stop codon. "
                             "Records without a cds= token are treated this way regardless.")
    parser.add_argument("--cds", metavar="START..END",
                        help="Fallback coding region (0-based, end-exclusive) for records whose description "
                             "carries no cds= token. Clipped to each record and to whole codons. A per-record "
                             "cds= token always wins. Use this only when every record shares one frame.")
    parser.add_argument("--require-cds", action="store_true",
                        help="Fail instead of warning when a record ends up without a coding region. Use this in "
                             "a pipeline so a missing annotation cannot pass unnoticed.")
    parser.add_argument("--include-original", action="store_true",
                        help="Also write the unmutated input sequences to the output FASTA.")
    parser.add_argument("-v", "--verbose", action="count", default=0,
                        help="-v reports the parameters and the realized divergence per level; -vv adds one line "
                             "per mutated sequence. Without it, only warnings and one summary line are printed.")

    args = parser.parse_args(argv)

    if len(set(args.div)) != len(args.div):
        parser.error("--div must not contain duplicate values (duplicates would produce duplicate sequence IDs).")
    if any(not (0 <= d < 0.75) for d in args.div):
        parser.error("--div values must be >= 0 and < 0.75 (0.75 is the p-distance between unrelated sequences).")
    if args.replicates < 1:
        parser.error("--replicates must be at least 1.")
    if args.kappa <= 0:
        parser.error("--kappa must be > 0.")
    if args.cds is not None:
        match = re.fullmatch(r"(\d+)\.\.(\d+)", args.cds)
        if match is None or int(match.group(1)) >= int(match.group(2)):
            parser.error("--cds must look like START..END with START < END, e.g. 741..7314.")
        args.cds = (int(match.group(1)), int(match.group(2)))

    return args


# ==============================================================
# 2. Encoding, decoding and headers
# ==============================================================

def encode_sequence(seq_str):
    """
    Encode a sequence string as integers: A/C/G/T -> 0-3, everything else -> UNKNOWN (-1).

    int8 is used because it is the smallest type that can hold -1.
    """
    return np.array([MAPPING.get(base, UNKNOWN) for base in seq_str.upper()], dtype=np.int8)


def decode_sequence(int_seq, original_str):
    """
    Decode an encoded sequence back to a string, restoring the original character at every UNKNOWN position.

    Note: BASES[int_seq] alone is not enough, because NumPy wraps negative indices and BASES[-1] is "T",
    so every N would silently become a T. The masked positions are therefore overwritten afterwards.
    """
    chars = BASES[int_seq]                                   # UNKNOWN positions are wrong here ...
    unknown_mask = int_seq == UNKNOWN
    chars[unknown_mask] = np.array(list(original_str.upper()))[unknown_mask]   # ... and are fixed here
    return "".join(chars)


def header_annotation(record):
    """
    Return the part of the FASTA header that follows the sequence ID.

    Biopython puts the whole header line in record.description, including the ID, so passing it
    straight back to SeqRecord would write the ID twice.
    """
    if record.description.startswith(record.id):
        return record.description[len(record.id):].strip()
    return record.description


def parse_cds(record):
    """
    Read the coding region from the record's description as a (start, end) tuple.

    Coordinates are 0-based and end-exclusive, i.e. ready for Python slicing. Returns None when the
    record carries no cds= token, which switches the stop-codon check off for that record only.
    Partial-codon CDS lengths are not reported here; main() counts them and warns once.
    """
    match = CDS_PATTERN.search(record.description)
    if match is None:
        return None

    cds_start, cds_end = int(match.group(1)), int(match.group(2))
    if not (0 <= cds_start < cds_end <= len(record.seq)):
        raise ValueError(f"'{record.id}': cds={cds_start}..{cds_end} lies outside the sequence "
                         f"(length {len(record.seq)}). Coordinates must be 0-based and end-exclusive.")
    return cds_start, cds_end


def clamp_cds(cds, seq_length):
    """
    Clip a coding region to a sequence and to whole codons; None if nothing is left.

    Used for the --cds fallback, which is given once for the whole file and therefore has to be
    fitted to each record. The start is left alone, so the frame is the one the caller specified.
    """
    cds_start, cds_end = cds
    if cds_start >= seq_length:
        return None
    cds_end = cds_start + max(0, (min(cds_end, seq_length) - cds_start) // 3) * 3
    return (cds_start, cds_end) if cds_start < cds_end else None


def format_level(value):
    """Format a divergence level for IDs, e.g. 0.05 -> '0.05', 0.1 -> '0.1', 0 -> '0'."""
    return f"{value:g}"


def derive_seed(master_seed, seq_id, div, replicate):
    """
    Derive a reproducible 64-bit seed from the master seed, sequence ID, divergence level and replicate.

    SHA-256 is used rather than Python's hash(), which is randomized between runs. Because the seed depends
    on the sequence ID (not its position in the FASTA) and on the divergence value (not its position in
    --div), adding or reordering sequences or divergence levels never changes existing output.
    """
    key = f"{master_seed}|{seq_id}|{format_level(div)}|{replicate}"
    return int(hashlib.sha256(key.encode()).hexdigest()[:16], 16)


# ==============================================================
# 3. Stop codons
# ==============================================================

def is_stop(seq, site, cds):
    """
    Return True if the codon containing `site` is a complete, fully resolved stop codon.

    `cds` is a (start, end) tuple of 0-based, end-exclusive coordinates, or None when the record carries
    no CDS annotation. Codons are read from cds_start, so a site at position p belongs to the codon
    starting at cds_start + 3 * ((p - cds_start) // 3). Sites outside the CDS, incomplete trailing codons
    and codons containing an UNKNOWN position are never called a stop.
    """
    if cds is None:
        return False
    cds_start, cds_end = cds
    if not (cds_start <= site < cds_end):
        return False

    start = cds_start + ((site - cds_start) // 3) * 3
    if start + 3 > cds_end:                           # Incomplete codon at the end of the CDS
        return False
    codon = seq[start:start + 3]
    if UNKNOWN in codon:
        return False
    return tuple(codon.tolist()) in STOP_CODONS       # A NumPy array is unhashable, so convert to a tuple of ints


def codon_starts(cds):
    """Yield the start position of every complete codon in the CDS."""
    cds_start, cds_end = cds
    return range(cds_start, cds_end - 2, 3)           # -2 so only codons with three full positions are included


def count_stops(seq, cds):
    """Count complete, fully resolved stop codons inside the CDS; None when the record has no CDS."""
    if cds is None:
        return None
    return sum(1 for start in codon_starts(cds) if is_stop(seq, start, cds))


# ==============================================================
# 4. Substitutions
# ==============================================================

def mutate_site(seq, site, rng, offset_probs, cds):
    """
    Substitute the base at `site` in place; every substitution changes the base.

    With the encoding A=0, C=1, G=2, T=3, adding 2 (mod 4) gives the transition partner (A<->G, C<->T) and
    adding 1 or 3 gives the two transversions, so offsets are drawn with probabilities 1 : kappa : 1.

    If the substitution creates a stop codon, the site is drawn again (rejection sampling, which also
    renormalizes the kappa probabilities over the allowed bases). At most two of the three alternative
    bases at any site can produce a stop codon, so an allowed base always exists and the loop terminates.

    A codon that is already a stop in the input (e.g. the terminal stop of the polyprotein) is left to the
    draw: rejection is skipped there, because no substitution at that site can keep it a stop reliably.
    With cds=None nothing is ever rejected, so the first draw is always accepted.

    Returns the number of rejected draws.
    """
    original_base = int(seq[site])
    was_stop = is_stop(seq, site, cds)
    n_rejected = 0

    while True:
        offset = rng.choice([1, 2, 3], p=offset_probs)
        seq[site] = (original_base + offset) % 4
        if was_stop or not is_stop(seq, site, cds):
            return n_rejected
        n_rejected += 1


def n_sites(div, n_valid):
    """Number of sites to mutate for a target p-distance: div * n_valid, rounded half up."""
    return int(np.floor(div * n_valid + 0.5 + 1e-9))   # Small tolerance so e.g. 0.005 * 7500 = 37.4999... rounds to 38


def mutate_exact(seq, div, rng, kappa, cds):
    """
    Mutate exactly n_sites(div, n_valid) distinct positions, drawn only from resolved (A/C/G/T) sites.

    Because sites are drawn without replacement and every substitution changes the base, the realized
    p-distance over resolved sites is exactly n_sub / n_valid (no multiple hits or back-mutations).

    Returns the mutated sequence, the number of substituted sites and the number of rejected draws.
    """
    new_seq = seq.copy()
    valid_sites = np.flatnonzero(seq != UNKNOWN)
    n_sub = n_sites(div, len(valid_sites))
    sites = rng.choice(valid_sites, size=n_sub, replace=False)

    offset_probs = np.array([1.0, kappa, 1.0]) / (kappa + 2)
    n_rejected = sum(mutate_site(new_seq, int(site), rng, offset_probs, cds) for site in sites)

    return new_seq, n_sub, n_rejected


# ==============================================================
# 5. Self-checks
# ==============================================================

def check_mutant(seq_id, original, mutant, n_sub, cds):
    """
    Verify that a mutated sequence is consistent with what was requested.

    Checks:
    - exactly n_sub positions differ from the input;
    - no UNKNOWN position was touched, and no new UNKNOWN position appeared;
    - with a CDS annotation, the mutant contains no stop codon that was not already in the input.
    """
    n_diff = int(np.sum(mutant != original))
    if n_diff != n_sub:
        raise RuntimeError(f"[{seq_id}] Mutant differs from the input at {n_diff} sites, not the expected {n_sub}.")

    unknown_mask = original == UNKNOWN
    if not np.array_equal(mutant[unknown_mask], original[unknown_mask]) or np.any(mutant[~unknown_mask] == UNKNOWN):
        raise RuntimeError(f"[{seq_id}] Unresolved (N/gap) positions were not preserved exactly.")

    if cds is not None:
        cds_start, _ = cds
        new_stops = [start for start in codon_starts(cds)
                     if is_stop(mutant, start, cds) and not is_stop(original, start, cds)]
        if new_stops:
            raise RuntimeError(f"[{seq_id}] Mutant contains {len(new_stops)} new stop codon(s), first at "
                               f"position {new_stops[0]} (codon {(new_stops[0] - cds_start) // 3 + 1} of the CDS).")


# ==============================================================
# 6. Output writing
# ==============================================================

LOG_COLS = ["input_id", "mutant_id", "div", "replicate", "seed", "length", "n_valid_sites", "n_unresolved_sites",
            "n_substitutions", "realized_div", "n_rejected_draws", "cds_start", "cds_end",
            "n_stops_input", "n_stops_output"]

# Columns that are empty for records without a CDS; the nullable integer type writes them as 3 rather than 3.0
NULLABLE_INT_COLS = ["cds_start", "cds_end", "n_stops_input", "n_stops_output"]


def write_fasta(path, records):
    """Write (sequence ID, description, sequence string) triples to a FASTA file."""
    seq_records = [SeqRecord(Seq(seq), id=seq_id, description=description) for seq_id, description, seq in records]
    SeqIO.write(seq_records, path, "fasta")


# ==============================================================
# 7. Main pipeline
# ==============================================================

def main(argv=None):
    """Run the pipeline. `argv` lets the script be called as a function, e.g. main(["-i", ..., "-o", ...])."""
    args = get_args(argv)

    # Quiet by default: warnings plus one summary line. -v adds the parameters and the per-level
    # divergence, -vv one line per mutated sequence.
    logging.basicConfig(format="%(message)s")
    logger = logging.getLogger(__name__)
    logger.setLevel(logging.DEBUG if args.verbose >= 2 else logging.INFO)
    detail = logger.info if args.verbose else logger.debug

    fasta_path = args.output
    log_path = os.path.join(args.log_dir, f"{os.path.splitext(os.path.basename(fasta_path))[0]}_log.csv")
    os.makedirs(os.path.dirname(fasta_path) or ".", exist_ok=True)
    os.makedirs(args.log_dir, exist_ok=True)

    detail(f"[INFO] Mutating {args.input}")
    detail(f"    divergence levels = {' '.join(format_level(d) for d in args.div)}")
    detail(f"    replicates = {args.replicates}, kappa = {args.kappa}, seed = {args.seed}")
    detail(f"    stop-codon check = {'off (--no-stop-check)' if args.no_stop_check else 'on where cds= is given'}")

    output_records, log_rows = [], []
    without_cds, partial_codon = [], []     # Collected and reported once, not per record
    from_fallback = 0

    for record in SeqIO.parse(args.input, "fasta"):
        original_str = str(record.seq).upper()
        encoded = encode_sequence(original_str)
        n_valid = int(np.sum(encoded != UNKNOWN))
        if n_valid == 0:
            raise ValueError(f"Sequence '{record.id}' contains no A/C/G/T positions.")

        # The frame comes from the header, so each record is checked in its own reading frame;
        # --cds only fills in for records that carry no token of their own.
        cds = None if args.no_stop_check else parse_cds(record)
        if cds is None and args.cds is not None and not args.no_stop_check:
            cds = clamp_cds(args.cds, len(encoded))
            if cds is not None:
                from_fallback += 1
        if cds is None:
            if not args.no_stop_check:
                if args.require_cds:
                    raise ValueError(f"'{record.id}' has no coding region and --require-cds is set. Its header is: "
                                     f"{record.description!r}")
                without_cds.append(record.id)
        elif (cds[1] - cds[0]) % 3 != 0:
            partial_codon.append(record.id)
        annotation = header_annotation(record)
        n_stops_input = count_stops(encoded, cds)

        if args.include_original:
            output_records.append((record.id, annotation, original_str))

        for div in args.div:
            for replicate in range(1, args.replicates + 1):
                mutant_id = f"{record.id}_div{format_level(div)}"
                if args.replicates > 1:
                    mutant_id += f"_r{replicate}"

                seed = derive_seed(args.seed, record.id, div, replicate)
                rng = np.random.default_rng(seed)

                mutant, n_sub, n_rejected = mutate_exact(encoded, div, rng, args.kappa, cds)
                check_mutant(mutant_id, encoded, mutant, n_sub, cds)

                # The mutant has the same length as the input, so the cds= coordinates stay valid
                output_records.append((mutant_id, annotation, decode_sequence(mutant, original_str)))
                log_rows.append({
                    "input_id": record.id, "mutant_id": mutant_id, "div": div, "replicate": replicate,
                    "seed": seed, "length": len(encoded), "n_valid_sites": n_valid,
                    "n_unresolved_sites": len(encoded) - n_valid, "n_substitutions": n_sub,
                    "realized_div": n_sub / n_valid, "n_rejected_draws": n_rejected,
                    "cds_start": cds[0] if cds else None, "cds_end": cds[1] if cds else None,
                    "n_stops_input": n_stops_input, "n_stops_output": count_stops(mutant, cds),
                })
                logger.debug(f"    {mutant_id}: {n_sub} substitutions over {n_valid} resolved sites "
                             f"(realized {n_sub / n_valid:.5f}), {n_rejected} rejected draw(s)")

    if not log_rows:
        raise ValueError(f"No sequences found in {args.input}.")

    write_fasta(fasta_path, output_records)
    log_df = pd.DataFrame(log_rows, columns=LOG_COLS)
    log_df[NULLABLE_INT_COLS] = log_df[NULLABLE_INT_COLS].astype("Int64")
    log_df.to_csv(log_path, index=False)

    # One line per problem, not one per record; the IDs are in the log
    if without_cds:
        logger.warning(f"[WARN] {len(without_cds)} record(s) carry no cds= token and were mutated without a "
                       f"stop-codon check (first: {without_cds[0]}).")
    if from_fallback:
        logger.warning(f"[WARN] {from_fallback} record(s) had no cds= token and used the --cds fallback "
                       f"{args.cds[0]}..{args.cds[1]}.")
    if partial_codon:
        logger.warning(f"[WARN] {len(partial_codon)} record(s) have a CDS length that is not a multiple of 3 "
                       f"(first: {partial_codon[0]}); their trailing incomplete codon is never checked.")

    detail("[INFO] Realized vs target divergence")
    for div, sub in log_df.groupby("div"):
        detail(f"    div = {format_level(div):<6} realized = {sub['realized_div'].mean():.5f} "
               f"({sub['n_rejected_draws'].sum()} rejected draw(s) in {len(sub)} sequence(s))")
    logger.info(f"[INFO] {len(log_df)} mutated sequence(s) -> {fasta_path} (log: {log_path})")


if __name__ == "__main__":
    main()