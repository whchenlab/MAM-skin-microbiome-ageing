"""Validate the controlled cohort and depth joins without printing any identifiers."""
import os
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(os.environ["MAM_CONTROLLED_DIR"])


def model(name):
    t = pd.read_table(root / "models" / (name + ".tsv"), index_col="sample_id")
    assert t.index.is_unique and not t.index.hasnans
    return t


samples = model("hbn_samples_700")
pairs = model("posthost_pairs").reads
pathways = model("hbn_pathway_meta_700")
assert len(samples) == 700 and samples.unified_code.value_counts().value_counts().to_dict() == {1:670, 2:15}
assert set(samples.index) == set(pairs.index) == set(pathways.index)
assert np.isfinite(pairs).all() and (pairs > 0).all()
np.testing.assert_allclose(pathways.log10_reads, np.log10(pairs.loc[pathways.index]), rtol=0, atol=1e-10)
for cohort, n in [("MAM", 593), ("SUN", 239)]:
    df = pd.read_table(root / "pairs" / (cohort + "_metadata.tsv"))
    assert df.subject.nunique() == df.sample_id.nunique() == len(df) == n
    assert df.age.between(22, 63).all()
    if cohort == "MAM":
        np.testing.assert_allclose(df.log10_reads, np.log10(pairs.loc[df.sample_id]), rtol=0, atol=1e-10)
        assert (df.log10_reads >= 7).sum() == 287
    print(cohort, n, "women in the shared age range")
print("PASS 700 libraries, 685 participants, all post-host depths linked")
