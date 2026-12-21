"""Compare adjusted hazard ratios across cohorts."""

from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "source_data/csv"


def survival():
    s = pd.read_csv(ROOT / "tables/TableS4.csv", float_precision="round_trip")
    s = s[(s.gene == "MAOB") & (s.endpoint == "OS")]
    res = []
    for model in ["All patients, stratified by IDH/1p19q + covariates", "IDHwt, + covariates"]:
        d = s[s.model == model].set_index("cohort").loc[["TCGA", "GLASS"]]
        assert d.index.is_unique and d.adjusted_for.nunique() == 1
        bound = norm.ppf(0.975)
        se = np.log(d.ci_high / d.ci_low) / (2 * bound)
        delta = np.log(d.hr_per_sd.GLASS / d.hr_per_sd.TCGA)
        sd = np.linalg.norm(se)
        res.append(
            dict(
                model=model,
                adjusted_for=d.adjusted_for.iloc[0],
                tcga_n=d.n.TCGA,
                glass_n=d.n.GLASS,
                tcga_events=d.events.TCGA,
                glass_events=d.events.GLASS,
                tcga_hr_per_sd=d.hr_per_sd.TCGA,
                glass_hr_per_sd=d.hr_per_sd.GLASS,
                tcga_se_log_hr=se.TCGA,
                glass_se_log_hr=se.GLASS,
                log_hr_difference=delta,
                standard_error=sd,
                hr_ratio_glass_over_tcga=np.exp(delta),
                ci_low=np.exp(delta - bound * sd),
                ci_high=np.exp(delta + bound * sd),
                z=delta / sd,
                p_two_sided=2 * norm.sf(abs(delta / sd)),
            )
        )
    t = pd.DataFrame(res)
    t["p_holm"] = np.minimum(1, np.maximum(2 * t.p_two_sided.min(), t.p_two_sided))
    t.to_csv(ROOT / "tables/TableS5.csv", index=False)
    t.to_csv(OUT / "FigureS6C.csv", index=False)


if __name__ == "__main__":
    survival()
