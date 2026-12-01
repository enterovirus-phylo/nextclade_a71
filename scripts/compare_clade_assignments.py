"""
Benchmark clade assignment on sequence fragments: Nextclade vs the RIVM typing tool.

Each fragment is cut from a parent sequence whose whole-genome clade is known from two
independent sources, so every fragment call can be scored two ways:

  * agreement  - against the shared Nextstrain ground truth, after nomenclature mapping
  * self-consistency - against the SAME tool's own whole-genome call on the parent

Results are stratified by region (VP1 / 3D / random genome window) and fragment length,
because the aggregate hides the finding that matters: RIVM's subgenogroup assignment is
VP1-based, so it is structurally unable to call fragments from elsewhere in the genome,
while remaining accurate on the fragments it can call.
"""
import argparse
import json
import math
import sys
import pandas as pd
import numpy as np

# compared case-insensitively: nextclade emits lowercase "unassigned", RIVM "Could not assign"
UNASSIGNED_VALUES = {"", "na", "NaN", "nan", "none", "could not assign", "unassigned"}

# Per-row outcomes. Ordered worst-to-best for stacked plots.
OUTCOMES = ["unassigned", "wrong_clade", "exact"]

#%%

def norm(value):
    """Normalise a clade/type cell to a plain string, with all flavours of missing as "NA"."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "NA"
    text = str(value).strip()
    return "NA" if text.lower() in UNASSIGNED_VALUES else text


def check(called, truth):
    """Return a per-row outcome for a called clade vs the truth."""
    if pd.isna(truth) or truth == "NA" or truth == "nan":
        return "no_truth"
    if pd.isna(called) or called == "NA" or called == "nan":
        return "unassigned"
    if called == truth:
        return "exact"
    else:
        return "wrong_clade"

# --- Publication tables -----------------------------------------------------
# Both tables report only the number of correct calls (call == Nextstrain clade of the parent);
# wrong and unassigned are implied by n - correct.

# VP1-covering classes first: RIVM is only comparable there
CLASS_ORDER = ["VP1", "WG_overlap", "3D", "WG_outside"]
VP1_CLASSES = {"VP1", "WG_overlap"}
CLASS_LABELS = {
    "VP1": "Complete VP1",
    "3D": "Complete 3D",
    "WG_overlap": "Whole-genome fragment, overlaps VP1",
    "WG_outside": "Whole-genome fragment, outside VP1",
}


def length_range(lengths):
    """Format a set of fragment lengths as '891' or '816–891'."""
    lo, hi = int(lengths.min()), int(lengths.max())
    return str(lo) if lo == hi else f"{lo}–{hi}"


def fragment_class(row):
    if row["region"] == "WG":
        return "WG_overlap" if row["VP1_covered"] else "WG_outside"
    return row["region"]


def scored(meta):
    """Fragments with a ground truth, with boolean 'correct' columns for both tools."""
    meta = meta[meta["nextclade_outcome"] != "no_truth"].copy()
    meta["nextclade_ok"] = meta["nextclade_outcome"] == "exact"
    if "rivm_outcome" in meta:
        meta["rivm_ok"] = meta["rivm_outcome"] == "exact"
    return meta


def rivm_cell(group, c, fmt):
    """RIVM column value, '–' where VP1 is not covered; None when RIVM was not run."""
    if "rivm_ok" not in group:
        return None
    return fmt(group["rivm_ok"].sum()) if c in VP1_CLASSES else "–"


def class_table(meta, virus):
    """Table A: one row per fragment class, correct calls as 'n (%)'.
    RIVM is shown as '–' for classes without VP1, where it cannot be compared."""
    meta = scored(meta)
    meta["fragment_class"] = meta.apply(fragment_class, axis=1)

    rows = []
    for c in CLASS_ORDER:
        group = meta[meta["fragment_class"] == c]
        if group.empty:
            continue
        n = len(group)
        cell = lambda ok: f"{ok} ({100 * ok / n:.1f})"
        rows.append({
            "Virus": virus,
            "Fragment class": CLASS_LABELS[c],
            "Length (nt)": length_range(group["length"]),
            "n": n,
            "Nextclade correct, n (%)": cell(group["nextclade_ok"].sum()),
            "RIVM correct, n (%)": rivm_cell(group, c, cell),
        })
    return pd.DataFrame(rows).dropna(axis=1, how="all")


def length_table(meta, virus):
    """Table B: complete VP1 and 3D as one row each, then whole-genome fragments split
    by VP1 overlap and listed by length; cells as 'correct/n'.
    RIVM is shown as '–' where VP1 is not covered, since it cannot be compared there."""
    meta = scored(meta)
    meta["fragment_class"] = meta.apply(fragment_class, axis=1)

    rows = []
    for c in ["VP1", "3D", "WG_overlap", "WG_outside"]:
        group = meta[meta["fragment_class"] == c]
        if group.empty:
            continue
        # complete regions collapse to one row, whole-genome fragments get one row per length
        if c.startswith("WG"):
            subgroups = [(str(length), g) for length, g in group.groupby("length", sort=True, dropna=False)]
        else:
            subgroups = [(length_range(group["length"]), group)]
        for length_label, g in subgroups:
            n = len(g)
            rows.append({
                "Virus": virus,
                "Fragment class": CLASS_LABELS[c],
                "Length (nt)": length_label,
                "n": n,
                "Nextclade correct": f"{g['nextclade_ok'].sum()}/{n}",
                "RIVM correct": rivm_cell(g, c, lambda ok: f"{ok}/{n}"),
            })
    return pd.DataFrame(rows).dropna(axis=1, how="all")



#%%
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nextclade", required=True, help="nextclade TSV for the fragments")
    parser.add_argument("--rivm", required=False, help="RIVM typing tool CSV export")
    parser.add_argument("--wg-rivm", required=False, help="RIVM whole-genome typing CSV export")
    parser.add_argument("--nextstrain", required=True, help="Nextstrain metadata TSV for the parent whole genomes")
    parser.add_argument("--clade-map", required=False, help="JSON mapping each RIVM clade to the Nextstrain subclades it covers")
    parser.add_argument("--clade-aliases", help="JSON mapping Nextclade clade labels to the Nextstrain label")
    parser.add_argument("--virus", required=True, help="Expected virus/type name, e.g. EV-A71")
    parser.add_argument("--recombinant-clades", default="", help="Comma-separated clades that denote recombinant forms")
    parser.add_argument("--report", required=True, help="Output per-fragment TSV")
    parser.add_argument("--summary", required=True, help="Output summary TSV, by region and length")
    parser.add_argument("--table-class", help="Output publication table A (correct calls by fragment class) TSV")
    parser.add_argument("--table-length", help="Output publication table B (correct calls by fragment length) TSV")
    args = parser.parse_args()

    rivm_args = [args.rivm, args.wg_rivm, args.clade_map]
    if any(rivm_args) and not all(rivm_args):
        parser.error("--rivm, --wg-rivm and --clade-map must be given together")
    use_rivm = args.rivm is not None

    # read all files into memory
    nextclade = pd.read_csv(args.nextclade, sep="\t", keep_default_na=False, index_col=0)
    nextstrain = pd.read_csv(args.nextstrain, sep="\t", keep_default_na=False)

    # all params
    virus = args.virus
    recombinant_clades = [c for c in args.recombinant_clades.split(",") if c]

    # normalise missing values
    nextclade.clade = nextclade.clade.map(norm)
    nextstrain["nextstrain"] = nextstrain.clade_membership.map(norm)

    # normalize accession in nextclade meta
    nextclade["accession"] = nextclade["seqName"].str.split("_").str[0]
    nextclade["region"] = nextclade["seqName"].str.split("_").str[1]
    nextclade["divergence"] = nextclade["seqName"].str.extract(r"div([\d.]+)")

    # fragment length = aligned reference span - deletions + insertions (NaN if alignment failed)
    num = lambda col: pd.to_numeric(nextclade[col], errors="coerce")
    nextclade["length"] = (num("alignmentEnd") - num("alignmentStart") + 1
                           - num("totalDeletions") + num("totalInsertions")).astype("Int64")

    nextstrain = nextstrain.rename(columns={"name": "accession"})

    # keep only accession, clade and region columns
    nextstrain = nextstrain.drop(columns=["parent_name", "clade_membership"], errors="ignore")

    ## join all four datasets
    meta = nextclade[["accession", "divergence", "region", "alignmentStart", "alignmentEnd", "length", "clade"]].copy()
    meta = meta.rename(columns={"clade": "nextclade"})
    meta = pd.merge(meta, nextstrain, on="accession", how="left")

    if use_rivm:
        wg_rivm = pd.read_csv(args.wg_rivm, sep=",", keep_default_na=False)
        rivm = pd.read_csv(args.rivm, sep=",", keep_default_na=False)

        wg_rivm["rivm_WG"] = wg_rivm["VP1 subgenogroup"].map(norm)
        rivm["rivm_fragment"] = rivm["VP1 subgenogroup"].map(norm)
        rivm["type"] = rivm["type"].map(norm)

        rivm["accession"] = rivm["name"].str.split("_").str[0]
        rivm["region"] = rivm["name"].str.split("_").str[1]
        rivm["divergence"] = rivm["name"].str.extract(r"div([\d.]+)")

        wg_rivm = wg_rivm.rename(columns={"name": "accession"})[["accession", "rivm_WG"]]
        rivm = rivm[["accession", "region", "divergence", "rivm_fragment", "begin", "end", "type"]]

        meta = pd.merge(meta, wg_rivm, on="accession", how="left")
        meta = pd.merge(meta, rivm, on=["accession", "region", "divergence"], how="left")

        # RIVM names are coarser than Nextstrain's, so collapse the Nextstrain ground truth to
        # RIVM's resolution (e.g. C1.3 -> C1) rather than guessing a subclade from a RIVM call.
        # Clades not listed in the map are assumed to have the same name in both systems.
        with open(args.clade_map) as fh:
            clade_map = json.load(fh)
        ns2rivm = {sub: parent for parent, subs in clade_map.items() for sub in subs}
        meta["nextstrain_rivm_level"] = meta["nextstrain"].map(
            lambda x: ns2rivm.get(x, x) if pd.notna(x) else x)

    ## Split in two sets: one with partial or full VP1 fragments and one without
    vp1_start = int(meta.loc[meta["region"] == "VP1", "alignmentStart"].unique()[0])
    vp1_end = int(meta.loc[meta["region"] == "VP1", "alignmentEnd"].unique()[0])

    # convert class to integer for easier filtering
    meta["alignmentStart"] = meta["alignmentStart"].replace("", np.nan).astype(float)
    meta["alignmentEnd"] = meta["alignmentEnd"].replace("", np.nan).astype(float)
    meta["VP1_covered"] = (meta["alignmentStart"] <= vp1_end) & (meta["alignmentEnd"] >= vp1_start) & (
        (meta["alignmentEnd"] - meta["alignmentStart"]) >= 100)

    # Some Nextclade labels are deliberate renames of a Nextstrain clade (e.g. EV-D68 "A2/D" for
    # Nextstrain "A2"). Score them as the clade they stand for; the raw call stays in "nextclade".
    aliases = {}
    if args.clade_aliases:
        with open(args.clade_aliases) as fh:
            aliases = json.load(fh)
    meta["nextclade_ns_level"] = meta["nextclade"].map(lambda x: aliases.get(x, x) if pd.notna(x) else x)

    # --- Outcomes -----------------------------------------------------------
    # summarize how many fragments are correctly typed by RIVM, and by nextclade, both compared to Nextstrain
    meta["nextclade_outcome"] = meta.apply(lambda x: check(x["nextclade_ns_level"], x["nextstrain"]), axis=1)
    tools = ["nextclade"]
    if use_rivm:
        meta["rivm_outcome"] = meta.apply(lambda x: check(x["rivm_fragment"], x["nextstrain_rivm_level"]), axis=1)
        meta["rivm_self_outcome"] = meta.apply(lambda x: check(x["rivm_fragment"], x["rivm_WG"]), axis=1)
        tools += ["rivm", "rivm_self"]

    # count outcomes per region and length, one block of columns per tool (e.g. nextclade_exact)
    groups = meta.groupby(["region", "VP1_covered", "length"], dropna=False)
    summary = pd.concat(
        [groups[f"{t}_outcome"].value_counts().unstack(fill_value=0)
             .reindex(columns=OUTCOMES, fill_value=0).add_prefix(f"{t}_") for t in tools],
        axis=1,
    )

    meta.to_csv(args.report, sep="\t", index=False)
    summary.reset_index().to_csv(args.summary, sep="\t", index=False)

    # --- Publication tables -------------------------------------------------
    if args.table_class:
        class_table(meta, virus).to_csv(args.table_class, sep="\t", index=False)
    if args.table_length:
        length_table(meta, virus).to_csv(args.table_length, sep="\t", index=False)


if __name__ == "__main__":
    main()
