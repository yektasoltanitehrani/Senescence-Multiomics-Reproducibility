
"""
Portable processed-data verification for the
fibroblast senescence cross-omic study.

This is not a complete raw-source preprocessing pipeline.
All calculations below are verification of existing results.
"""

from pathlib import Path
from hashlib import sha256
import argparse
import json
import math

import numpy as np
import pandas as pd


REPOSITORY = Path(__file__).resolve().parents[1]

parser = argparse.ArgumentParser(
    description="Verify principal senescence study results."
)

parser.add_argument(
    "--input-dir",
    type=Path,
    default=REPOSITORY / "local_inputs"
)

args = parser.parse_args()

input_dir = args.input_dir.resolve()

with (
    REPOSITORY / "metadata" / "portable_input_manifest.json"
).open(encoding="utf-8") as handle:

    input_manifest = json.load(handle)

with (
    REPOSITORY / "metadata" / "expected_results.json"
).open(encoding="utf-8") as handle:

    expected_results = json.load(handle)


def digest(path):

    h = sha256()

    with path.open("rb") as handle:

        for chunk in iter(
            lambda: handle.read(1024 * 1024),
            b""
        ):

            h.update(chunk)

    return h.hexdigest()


for filename, record in input_manifest.items():

    path = input_dir / filename

    assert path.is_file(), (
        f"Missing local input: {filename}"
    )

    assert digest(path) == record["sha256"], (
        f"Input SHA256 mismatch: {filename}"
    )


def load_gene_table(filename):

    frame = pd.read_csv(
        input_dir / filename,
        dtype={"gene_symbol": "string"}
    ).set_index("gene_symbol")

    assert frame.index.is_unique

    return frame


def true_mask(series):

    return (
        series.astype("string")
        .str.lower()
        .eq("true")
        .fillna(False)
    )


wi38 = load_gene_table(
    "WI38_discovery_effects_v1.csv"
)

imr90 = load_gene_table(
    "IMR90_validation_effects_v1.csv"
)

alternative = load_gene_table(
    "IMR90_alternative_proteomics_v1.csv"
)

membership = load_gene_table(
    "analysis_gene_membership_v1.csv"
)

pathways = pd.read_csv(
    input_dir /
    "reactome_pathway_gene_membership_v1.csv",
    dtype={"gene_symbol": "string"}
)

primary_genes = sorted(
    membership.index[
        true_mask(membership["in_primary"])
    ]
)

matched_genes = sorted(
    membership.index[
        true_mask(
            membership["in_alternative_proteomics"]
        )
    ]
)

assert len(primary_genes) == 2744
assert len(matched_genes) == 2649

assert set(matched_genes).issubset(primary_genes)

assert set(matched_genes) == set(alternative.index)

assert imr90.loc[
    matched_genes, "uniprot_id"
].equals(
    alternative.loc[matched_genes, "uniprot_id"]
)

effects = pd.DataFrame(
    index=pd.Index(
        primary_genes,
        name="gene_symbol"
    )
)

effects["wi38_rna"] = wi38.loc[
    primary_genes, "rna_log2fc"
]

effects["wi38_protein"] = wi38.loc[
    primary_genes, "protein_log2fc"
]

effects["imr90_rna"] = imr90.loc[
    primary_genes, "rna_log2fc"
]

effects["imr90_protein"] = imr90.loc[
    primary_genes, "protein_log2fc"
]

assert np.isfinite(
    effects.to_numpy(dtype=float)
).all()

threshold = math.log2(1.25)

discovery_large = (

    effects["wi38_rna"].abs().ge(threshold)

    & effects["wi38_protein"].abs().ge(threshold)
)

discovery_concordant = (

    discovery_large

    & (
        np.sign(effects["wi38_rna"])
        == np.sign(effects["wi38_protein"])
    )
)

discovery_discordant = (

    discovery_large

    & (
        np.sign(effects["wi38_rna"])
        != np.sign(effects["wi38_protein"])
    )
)

rna_retained = (

    np.sign(effects["wi38_rna"])
    == np.sign(effects["imr90_rna"])
)

standard_protein_retained = (

    np.sign(effects["wi38_protein"])
    == np.sign(effects["imr90_protein"])
)

standard_retained = (

    rna_retained

    & standard_protein_retained

    & effects["imr90_rna"].ne(0)

    & effects["imr90_protein"].ne(0)
)

standard_exact = (

    standard_retained

    & effects["imr90_rna"].abs().ge(threshold)

    & effects["imr90_protein"].abs().ge(threshold)
)

matched = effects.loc[matched_genes].copy()

matched["equal_cell_protein"] = alternative.loc[
    matched_genes, "protein_log2fc"
]

assert np.isfinite(
    matched.to_numpy(dtype=float)
).all()

matched_discordant = discovery_discordant.loc[
    matched_genes
]

alternative_retained = (

    rna_retained.loc[matched_genes]

    & (
        np.sign(matched["wi38_protein"])
        == np.sign(matched["equal_cell_protein"])
    )

    & matched["imr90_rna"].ne(0)

    & matched["equal_cell_protein"].ne(0)
)

both_protocols_retained = (

    matched_discordant

    & standard_retained.loc[matched_genes]

    & alternative_retained
)

alternative_exact = (

    matched_discordant

    & alternative_retained

    & matched["imr90_rna"].abs().ge(threshold)

    & matched["equal_cell_protein"].abs().ge(
        threshold
    )
)

rna_padj = imr90.loc[
    matched_genes, "rna_padj_published"
]

standard_padj = imr90.loc[
    matched_genes, "protein_padj_published"
]

alternative_padj = alternative.loc[
    matched_genes, "protein_padj_published"
]

alternative_evidence = (

    matched_discordant

    & alternative_retained

    & rna_padj.lt(0.05)

    & alternative_padj.lt(0.05)
)

all_protocols_evidence = (

    both_protocols_retained

    & rna_padj.lt(0.05)

    & standard_padj.lt(0.05)

    & alternative_padj.lt(0.05)
)

# Reproduce the previously fixed relative small-effect filter.

small_effect_eligible = (

    matched.abs().gt(
        matched.abs().quantile(0.20),
        axis="columns"
    ).all(axis=1)
)

subset18 = (

    both_protocols_retained

    & small_effect_eligible
)

# Verify the existing pathway centering results.

global_standard = matched["imr90_protein"].median()

global_equal = matched["equal_cell_protein"].median()

raw_reversals = 0
centered_reversals = 0

assert pathways["pathway_id"].nunique() == 6

for pathway_id, group in pathways.groupby("pathway_id"):

    members = sorted(
        set(group["gene_symbol"]) & set(matched.index)
    )

    assert len(members) > 0

    standard_median = matched.loc[
        members, "imr90_protein"
    ].median()

    equal_median = matched.loc[
        members, "equal_cell_protein"
    ].median()

    raw_reversals += int(
        standard_median * equal_median < 0
    )

    centered_reversals += int(
        (standard_median - global_standard)
        * (equal_median - global_equal) < 0
    )

metrics = {

    "primary_genes":
        len(effects),

    "initial_discordant_candidates":
        int(discovery_discordant.sum()),

    "exact_standard_discordant_retention":
        int((discovery_discordant & standard_exact).sum()),

    "exact_standard_concordant_retention":
        int((discovery_concordant & standard_exact).sum()),

    "standard_directional_retention":
        int(
            (discovery_discordant & standard_retained).sum()
        ),

    "alternative_available":
        int(matched_discordant.sum()),

    "alternative_directional_retention":
        int(
            (matched_discordant & alternative_retained).sum()
        ),

    "both_protocols_directional_retention":
        int(both_protocols_retained.sum()),

    "small_effect_20pct_subset":
        int(subset18.sum()),

    "alternative_exact_retention":
        int(alternative_exact.sum()),

    "alternative_published_evidence":
        int(alternative_evidence.sum()),

    "all_protocols_published_evidence":
        int(all_protocols_evidence.sum()),

    "raw_pathway_reversals":
        raw_reversals,

    "centered_pathway_reversals":
        centered_reversals
}

assert metrics == expected_results["metrics"], (
    "Principal numerical result mismatch."
)

assert sorted(
    matched.index[subset18]
) == expected_results["subset18"]

assert sorted(
    matched.index[alternative_exact]
) == ["ANPEP", "FKBP7", "TIMM10", "TLN2"]

assert sorted(
    matched.index[alternative_evidence]
) == ["FKBP7", "TLN2"]

print(json.dumps({

    "status": "PASS",

    "input_hashes_verified": len(input_manifest),

    "metrics_verified": len(metrics),

    "candidate_identity_checks": "PASS",

    "metrics": metrics,

    "source_workbook_preprocessing_reproduced": False,

    "fresh_environment_reproduction": False,

    "new_biological_analysis": False

}, indent=2))
