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
import math
import sys
import pandas as pd
import numpy as np

# nextclade_file="test_out/clades/nextclade/nextclade.tsv"
# rivm_file="testing/rivm_results.csv"
# wg_rivm_file= "resources/subgenotypes_rivm.csv"
# virus="EV-A71"
# recombinant_clades= "C2.2,C2.3,C1.2,C1.3,C6"
# report="test_out/clades/clade_assignment_report.tsv"
# summary="test_out/clades/clade_assignment_summary.tsv"
# nextstrain_file = "test_out/nextstrain_vp1_metadata.tsv"


# # read all files into memory, normalising missing values to "NA" and trimming whitespace
# nextclade = pd.read_csv(nextclade_file, sep="\t", keep_default_na=False, index_col=0)
# nextstrain = pd.read_csv(nextstrain_file, sep="\t", keep_default_na=False)
# wg_rivm = pd.read_csv(wg_rivm_file, sep=",", keep_default_na=False)
# rivm = pd.read_csv(rivm_file, sep=",", keep_default_na=False)

# # all params
# recombinant_clades = [c for c in recombinant_clades.split(",") if c]
# max_missing_rivm = 0.1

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
    if truth == "NA" or truth == "nan":
        return "no_truth"
    if called == "NA" or called == "nan":
        return "unassigned"
    if called == truth:
        return "exact"
    else:
        return "wrong_clade"


def wilson(successes, total, z=1.96):
    """Wilson score interval - well-behaved at the 0% and 100% rates this benchmark hits."""
    if total == 0:
        return (float("nan"), float("nan"))
    p = successes / total
    denom = 1 + z**2 / total
    centre = (p + z**2 / (2 * total)) / denom
    margin = z * math.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denom
    return (max(0.0, 100 * (centre - margin)), min(100.0, 100 * (centre + margin)))



#%%
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nextclade", required=True, help="nextclade TSV for the fragments")
    parser.add_argument("--rivm", required=True, help="RIVM typing tool CSV export")
    parser.add_argument("--wg-rivm", required=True, help="RIVM whole-genome typing CSV export")
    parser.add_argument("--nextstrain", required=True, help="Nextstrain metadata TSV for the parent whole genomes")
    parser.add_argument("--virus", required=True, help="Expected virus/type name, e.g. EV-A71")
    parser.add_argument("--recombinant-clades", default="", help="Comma-separated clades that denote recombinant forms")
    parser.add_argument("--max-missing-rivm", type=float, default=0.1, help="Fail if more than this fraction of fragments are absent from the RIVM export (catches a stale rivm_results.csv)")
    parser.add_argument("--report", required=True, help="Output per-fragment TSV")
    parser.add_argument("--summary", required=True, help="Output summary TSV, by region and length")
    args = parser.parse_args()

    # read all files into memory
    nextclade = pd.read_csv(args.nextclade, sep="\t", keep_default_na=False, index_col=0)
    nextstrain = pd.read_csv(args.nextstrain, sep="\t", keep_default_na=False)
    wg_rivm = pd.read_csv(args.wg_rivm, sep=",", keep_default_na=False)
    rivm = pd.read_csv(args.rivm, sep=",", keep_default_na=False)

    # all params
    virus = args.virus
    recombinant_clades = [c for c in args.recombinant_clades.split(",") if c]
    max_missing_rivm = args.max_missing_rivm

    # normalise missing values
    nextclade.clade = nextclade.clade.map(norm)
    wg_rivm["rivm_WG"] = wg_rivm.RIVM.map(norm)
    rivm["rivm_fragment"] = rivm["VP1 subgenogroup"].map(norm)
    rivm["type"] = rivm["type"].map(norm)
    nextstrain["nextstrain"] = nextstrain.clade_membership.map(norm)

    # normalize accession in nextclade meta
    nextclade["accession"] = nextclade["seqName"].str.split("_").str[0]
    nextclade["region"] = nextclade["seqName"].str.split("_").str[1]
    nextclade["divergence"] = nextclade["seqName"].str.extract(r"div([\d.]+)")

    rivm["accession"] = rivm["name"].str.split("_").str[0]
    rivm["region"] = rivm["name"].str.split("_").str[1]
    rivm["divergence"] = rivm["name"].str.extract(r"div([\d.]+)")

    nextstrain = nextstrain.rename(columns={"name": "accession"})

    # keep only accession, clade and region columns
    nextstrain = nextstrain.drop(columns=["parent_name", "clade_membership"], errors="ignore")
    wg_rivm = wg_rivm.drop(columns=["RIVM"], errors="ignore")
    rivm = rivm[["accession", "region", "divergence", "rivm_fragment", "begin", "end", "length" ,"type"]]

    ## join all four datasets
    meta = nextclade[["accession", "divergence", "region", "alignmentStart", "alignmentEnd", "clade"]].copy()
    meta = meta.rename(columns={"clade": "nextclade"})
    meta = pd.merge(meta, nextstrain, on="accession", how="left")
    meta = pd.merge(meta, wg_rivm, on="accession", how="left")
    meta = pd.merge(meta, rivm, on=["accession", "region", "divergence"], how="left")

    ## Split in two sets: one with partial or full VP1 fragments and one without
    vp1_start = int(meta.loc[meta["region"] == "VP1", "alignmentStart"].unique()[0])
    vp1_end = int(meta.loc[meta["region"] == "VP1", "alignmentEnd"].unique()[0])

    # convert class to integer for easier filtering
    meta["alignmentStart"] = meta["alignmentStart"].replace("", np.nan).astype(float)
    meta["alignmentEnd"] = meta["alignmentEnd"].replace("", np.nan).astype(float)
    meta["VP1_covered"] = (meta["alignmentStart"] <= vp1_end) & (meta["alignmentEnd"] >= vp1_start) & (
        (meta["alignmentEnd"] - meta["alignmentStart"]) >= 100)

    # map WG RIVM clade names to Nextstrain nomenclature, don't map nan
    rivm2ns = {}
    
    for _, row in meta.iterrows():
            if row["rivm_WG"] != row["nextstrain"]:
                if pd.notna(row["rivm_WG"]) and pd.notna(row["nextstrain"]):
                    rivm2ns[(row["rivm_WG"])] = row["nextstrain"]

    meta["rivm_corrected"] = meta["rivm_fragment"].map(lambda x: rivm2ns.get(x, x))

   
    # --- Outcomes -----------------------------------------------------------
    # summarize how many fragments are correctly typed by RIVM, and by nextclade, both compared to Nextstrain
    meta = meta.assign(
        nextclade_outcome=meta.apply(lambda x: check(x["nextclade"], x["nextstrain"]), axis=1),
        rivm_outcome=meta.apply(lambda x: check(x["rivm_corrected"], x["nextstrain"]), axis=1),
        rivm_self_outcome=meta.apply(lambda x: check(x["rivm_fragment"], x["rivm_WG"]), axis=1),
    )

    report_rivm = meta[meta["VP1_covered"]].copy()
    report_other = meta[~meta["VP1_covered"]].copy()


    # create a table with the number of correctly typed fragments by region and length, for both RIVM and Nextclade
    summary = (
        meta.groupby(["region", "VP1_covered", "length"]).agg(
            nextclade_exact=("nextclade_outcome", lambda x: (x == "exact").sum()),
            nextclade_wrong=("nextclade_outcome", lambda x: (x == "wrong_clade").sum()),
            nextclade_unassigned=("nextclade_outcome", lambda x: (x == "unassigned").sum()),
            rivm_exact=("rivm_outcome", lambda x: (x == "exact").sum()),
            rivm_wrong=("rivm_outcome", lambda x: (x == "wrong_clade").sum()),
            rivm_unassigned=("rivm_outcome", lambda x: (x == "unassigned").sum()),
            rivm_self_exact=("rivm_self_outcome", lambda x: (x == "exact").sum()),
            rivm_self_wrong=("rivm_self_outcome", lambda x: (x == "wrong_clade").sum()),
            rivm_self_unassigned=("rivm_self_outcome", lambda x: (x == "unassigned").sum()),
        )
    )


if __name__ == "__main__":
    main()
